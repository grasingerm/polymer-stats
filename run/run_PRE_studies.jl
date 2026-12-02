# run_studies.jl
#
# Runs the studies defined in studies.jl. Each study gets its own directory:
#
#   <outroot>/<study>/manifest.csv    one row per case (parameters, method, file paths)
#   <outroot>/<study>/out/<id>.out    averages, same format as mcmc_clustering_eap_chain.jl
#   <outroot>/<study>/mcmc/<id>_rolling.csv, <id>_trajectory.csv
#   <outroot>/<study>/logs/<id>.log   stderr of each MCMC run
#
# Finished cases (non-empty .out) are skipped, so the driver can be stopped and
# restarted. Outputs are written to a temporary file and renamed when complete.
# Deterministic cases (transfer, brute) run in this process, batched where they
# share an interaction kernel; MCMC cases run as separate processes, --jobs at a time.
#
# Usage (from the repository root, next to mcmc_clustering_eap_chain.jl):
#   julia -t auto run_studies.jl --list
#   julia -t auto run_studies.jl --dry-run all
#   julia -t auto run_studies.jl grid_convergence hardcore_sensitivity
#   julia -t auto run_studies.jl --jobs 32 --methods mcmc fig3_electroelasticity
# then
#   julia scripts/aggregate_results.jl results/fig3_electroelasticity

using ArgParse
using LinearAlgebra
using Printf
using Dates

include(joinpath(@__DIR__, "..", "inc", "quadrature.jl"))
include(joinpath(@__DIR__, "studies.jl"))

s = ArgParseSettings(description = "Run the paper's simulation studies")
@add_arg_table! s begin
  "--outroot"
    help = "root directory for results"
    default = "results"
  "--jobs"
    help = "number of concurrent MCMC processes"
    arg_type = Int
    default = max(1, Sys.CPU_THREADS - 1)
  "--methods"
    help = "comma-separated subset of transfer,brute,mcmc"
    default = "transfer,brute,mcmc"
  "--dry-run"
    help = "write manifests and report what would run, without running"
    action = :store_true
  "--list"
    help = "list the studies and exit"
    action = :store_true
  "--us-per-step"
    help = "assumed MCMC cost per step at n = 100, microseconds (for --dry-run estimates)"
    arg_type = Float64
    default = 10.0
  "studies"
    help = "study names, or 'all'"
    nargs = '*'
end
pargs = parse_args(s)

if pargs["list"] || isempty(pargs["studies"])
  println("Studies (in recommended order):")
  for (name, desc) in STUDY_DESC
    @printf("  %-24s %s\n", name, desc)
  end
  exit(0)
end

names = pargs["studies"] == ["all"] ? STUDY_ORDER : pargs["studies"]
for nm in names
  haskey(STUDIES, nm) || error("unknown study '$nm'; use --list")
end
methods = Set(split(pargs["methods"], ","))
issubset(methods, Set(["transfer", "brute", "mcmc"])) || error("bad --methods")
BLAS.set_num_threads(Threads.nthreads())
const REPO = @__DIR__

# ----------------------------------------------------------------- helpers ----
const MANIFEST_COLS = [:tag, :method, :sampler, :scheme, :energy, :hc, :pairs, :E0, :K1, :K2,
                       :kT, :Fz, :Fx, :n, :b, :kappa, :run, :steps, :burnin, :ntheta, :nphi,
                       :second, :corr]

paths(dir, c) = (id = case_id(c),
                 out = joinpath(dir, "out", case_id(c) * ".out"),
                 prefix = joinpath(dir, "mcmc", case_id(c)),
                 log = joinpath(dir, "logs", case_id(c) * ".log"))

isdone(c, dir) = (f = paths(dir, c).out; isfile(f) && filesize(f) > 0)

function write_manifest(dir, cases)
  open(joinpath(dir, "manifest.csv"), "w") do io
    println(io, join(vcat(["id"], string.(MANIFEST_COLS), ["out", "prefix"]), ","))
    for c in cases
      P = paths(dir, c)
      vals = [string(getfield(c, k)) for k in MANIFEST_COLS]
      println(io, join(vcat([P.id], vals, [relpath(P.out, dir), relpath(P.prefix, dir)]), ","))
    end
  end
end

function atomic_write(f, path)
  tmp = path * ".tmp"
  open(f, tmp, "w")
  mv(tmp, path; force = true)
end

qparams(c) = QParams(E0 = c.E0, K1 = c.K1, K2 = c.K2, kT = c.kT, Fz = c.Fz, Fx = c.Fx, b = c.b,
                     kappa = c.kappa, n = c.n, energy = c.energy, hc = c.hc, pairs = c.pairs)

function mcmc_cmd(c, dir)
  P = paths(dir, c)
  flags = String["--chain-type", "dielectric", "--energy-type", c.energy,
    "-b", string(c.b), "--bend-mod", string(c.kappa), "--E0", string(c.E0),
    "--K1", string(c.K1), "--K2", string(c.K2), "--kT", string(c.kT),
    "--Fz", string(c.Fz), "--Fx", string(c.Fx), "-n", string(c.n),
    "--num-steps", string(c.steps), "--burn-in", string(c.burnin),
    "--burn-schedule", c.burnsched, "-v", "2", "--prefix", P.prefix,
    "--stepout", string(c.stepout), "--traj-stepout", string(c.trajstepout),
    "--cluster-prob", c.sampler == "SA" ? "0.5" : "0.0",
    "--move-scheme", c.scheme,
    "--hardcore", string(c.hc), "--hardcore-pairs", c.pairs]
  c.sampler == "US" && push!(flags, "--umbrella-sampling")
  jl = Base.julia_cmd()
  cmd = `$jl -t 1 -O3 --startup-file=no mcmc_clustering_eap_chain.jl $flags`
  proj = Base.active_project()
  return proj === nothing ? Cmd(cmd; dir = REPO) :
         addenv(Cmd(cmd; dir = REPO), "JULIA_PROJECT" => dirname(proj))
end

# --------------------------------------------------------- deterministic ----
function run_transfer_cases(cases, dir)
  groups = Dict{Any,Vector{Any}}()
  for c in cases
    k = (kernel_key(qparams(c)), c.ntheta, c.nphi, c.second, c.corr)
    push!(get!(groups, k, Any[]), c)
  end
  grids = Dict{Tuple{Int,Int},SphereGrid}()
  ng = length(groups); t0 = time()
  for (gi, (k, cs)) in enumerate(sort!(collect(groups), by = x -> string(x[1])))
    g = get!(() -> sphere_grid(k[2], k[3]), grids, (k[2], k[3]))
    ps = [qparams(c) for c in cs]
    local res
    try
      res = transfer_batch(ps, g; second = k[4], corr_length = k[5])
    catch err
      @warn "transfer batch failed" study = basename(dir) first_case = case_id(cs[1]) err
      continue
    end
    for (c, r, p) in zip(cs, res, ps)
      atomic_write(io -> write_results(io, r, p), paths(dir, c).out)
    end
    @printf("  transfer %d/%d batches (%d cases in this batch), %.0f s elapsed\n",
            gi, ng, length(cs), time() - t0)
    GC.gc()
  end
end

function run_brute_cases(cases, dir)
  for (i, c) in enumerate(cases)
    t0 = time()
    try
      r = run_brute(qparams(c), sphere_grid(c.ntheta, c.nphi); verbose = false)
      atomic_write(io -> write_results(io, r, qparams(c)), paths(dir, c).out)
      @printf("  brute %d/%d done in %.0f s: %s\n", i, length(cases), time() - t0, case_id(c))
    catch err
      @warn "brute case failed" case = case_id(c) err
    end
  end
end

# ------------------------------------------------------------------ mcmc ----
function run_mcmc_cases(cases, dir, jobs)
  nok = Threads.Atomic{Int}(0); nfail = Threads.Atomic{Int}(0)
  t0 = time(); N = length(cases)
  asyncmap(cases; ntasks = jobs) do c
    P = paths(dir, c)
    tmp = P.out * ".tmp"
    try
      run(pipeline(mcmc_cmd(c, dir); stdout = tmp, stderr = P.log))
      if filesize(tmp) > 0
        mv(tmp, P.out; force = true)
        Threads.atomic_add!(nok, 1)
      else
        Threads.atomic_add!(nfail, 1)
      end
    catch err
      Threads.atomic_add!(nfail, 1)
      @warn "MCMC case failed; see log" case = P.id log = P.log
    end
    k = nok[] + nfail[]
    if k % max(1, N ÷ 50) == 0 || k == N
      el = time() - t0
      @printf("  mcmc %d/%d done (%d failed), %.1f h elapsed, ~%.1f h remaining\n",
              k, N, nfail[], el/3600, el/3600*(N - k)/max(k, 1))
    end
    nothing
  end
  return nok[], nfail[]
end

# ------------------------------------------------------------------ main ----
println("[$(now())] studies: ", join(names, ", "), "; methods: ", join(sort(collect(methods)), ","))
for name in names
  dir = joinpath(pargs["outroot"], name)
  for sub in ("out", "mcmc", "logs"); mkpath(joinpath(dir, sub)); end
  all_cases = STUDIES[name]()
  seen = Set{String}(); cases = Any[]
  for c in all_cases
    id = case_id(c)
    id in seen && continue
    push!(seen, id); push!(cases, c)
  end
  write_manifest(dir, cases)
  todo = [c for c in cases if c.method in methods && !isdone(c, dir)]
  bymethod = Dict(m => [c for c in todo if c.method == m] for m in ("transfer", "brute", "mcmc"))
  nsteps = sum((c.steps + c.burnin*length(eval(Meta.parse(c.burnsched))))*c.n/100
               for c in bymethod["mcmc"]; init = 0.0)
  @printf("\n== %s: %d cases (%d done); to run: transfer %d, brute %d, mcmc %d (~%.0f core-hours at %.0f us/step)\n",
          name, length(cases), count(c -> isdone(c, dir), cases), length(bymethod["transfer"]),
          length(bymethod["brute"]), length(bymethod["mcmc"]),
          nsteps*pargs["us-per-step"]/3.6e9, pargs["us-per-step"])
  pargs["dry-run"] && continue
  isempty(bymethod["transfer"]) || run_transfer_cases(bymethod["transfer"], dir)
  isempty(bymethod["brute"]) || run_brute_cases(bymethod["brute"], dir)
  if !isempty(bymethod["mcmc"])
    ok, bad = run_mcmc_cases(bymethod["mcmc"], dir, pargs["jobs"])
    @printf("  mcmc finished: %d ok, %d failed\n", ok, bad)
  end
end
println("\n[$(now())] done")
