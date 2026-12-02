# quadrature_eap_chain.jl
#
# Command-line front end to inc/quadrature.jl for a single parameter set.
# Prints the same averages, in the same format, as mcmc_clustering_eap_chain.jl.
# (run_studies.jl calls inc/quadrature.jl directly and batches cases.)
#
#   --method transfer   Ising/noninteracting energy with an adjacent hard core, any n
#   --method brute      any energy and hard-core rule, n <= 4
#   --method auto       transfer when possible, otherwise brute
#
# Run --self-test first: it compares this code's energy and dipoles with
# EAPChain / U(chain) from inc/eap_chain.jl on random configurations.
#
# Example:
#   julia -t 8 quadrature_eap_chain.jl -n 100 -u Ising --hardcore 0.3 -e 2 -J 1 -K 0 -F 0.5

using ArgParse
using LinearAlgebra
using Printf

include(joinpath(@__DIR__, "inc", "quadrature.jl"))

s = ArgParseSettings(description =
  "Quadrature / transfer-matrix reference for dielectric polymer chains");
@add_arg_table! s begin
  "--E0", "-e"
    arg_type = Float64
    default = 0.0
  "--K1", "-J"
    arg_type = Float64
    default = 1.0
  "--K2", "-K"
    arg_type = Float64
    default = 0.0
  "--kT", "-k"
    arg_type = Float64
    default = 1.0
  "--Fz", "-F"
    arg_type = Float64
    default = 0.0
  "--Fx", "-G"
    arg_type = Float64
    default = 0.0
  "--mlen", "-b"
    arg_type = Float64
    default = 1.0
  "--bend-mod", "-a"
    arg_type = Float64
    default = 0.0
  "--bend-angle", "-g"
    arg_type = Float64
    default = 0.0
  "--num-monomers", "-n"
    arg_type = Int
    default = 100
  "--energy-type", "-u"
    help = "Ising|interacting|noninteracting"
    arg_type = String
    default = "Ising"
  "--method"
    help = "transfer|brute|auto"
    arg_type = String
    default = "auto"
  "--ntheta"
    arg_type = Int
    default = 48
  "--nphi"
    arg_type = Int
    default = 96
  "--hardcore"
    help = "minimum monomer midpoint separation, units of mlen (0 disables)"
    arg_type = Float64
    default = 0.0
  "--hardcore-pairs"
    help = "adjacent|all"
    arg_type = String
    default = "adjacent"
  "--second-moments"
    help = "also compute <rj2>, <pj2>, <U2> (transfer; brute always does)"
    action = :store_true
  "--corr-length"
    help = "report the orientational correlation length (transfer only)"
    action = :store_true
  "--allow-singular"
    help = "run interacting models without a hard core anyway"
    action = :store_true
  "--self-test"
    help = "compare energies/dipoles against EAPChain and exit"
    action = :store_true
end

pargs = parse_args(s);
BLAS.set_num_threads(Threads.nthreads())

P = QParams(E0 = pargs["E0"], K1 = pargs["K1"], K2 = pargs["K2"], kT = pargs["kT"],
            Fz = pargs["Fz"], Fx = pargs["Fx"], b = pargs["mlen"], kappa = pargs["bend-mod"],
            psi0 = pargs["bend-angle"], n = pargs["num-monomers"],
            energy = pargs["energy-type"], hc = pargs["hardcore"],
            pairs = pargs["hardcore-pairs"])

function self_test(p::QParams)
  d = Dict{String,Any}("num-monomers" => p.n, "chain-type" => "dielectric",
        "K1" => p.K1, "K2" => p.K2, "mu" => 0.0, "mlen" => p.b,
        "bend-mod" => p.κ, "bend-angle" => p.ψ0, "E0" => p.E0,
        "energy-type" => p.energy, "cutoff-radius" => 7.5, "kT" => p.kT,
        "Fz" => p.Fz, "Fx" => p.Fx)
  errU = 0.0; errμ = 0.0
  for trial in 1:25
    chain = EAPChain(d)
    Uref = U(chain)
    Umine, μmine = qconfig_energy(p, chain.n̂s)
    errU = max(errU, abs(Uref - Umine) / max(1.0, abs(Uref)))
    errμ = max(errμ, maximum(abs.(chain.μs .- μmine)))
  end
  @printf("self-test (%s, n=%d): max rel. energy error %.2e, max dipole error %.2e\n",
          p.energy, p.n, errU, errμ)
  ok = errU < 1e-10 && errμ < 1e-12
  println(ok ? "PASS" : "FAIL: conventions differ from inc/eap_chain.jl; do not use results")
  return ok
end

if pargs["self-test"]
  include(joinpath(@__DIR__, "inc", "eap_chain.jl"))
  exit(Base.invokelatest(self_test, P) ? 0 : 1)
end

if P.energy != "noninteracting" && P.hc == 0.0 && !pargs["allow-singular"]
  error("""point-dipole interactions without a short-range cutoff make the partition
           function divergent (both FA and FD). Pass --hardcore d (e.g. 0.3), or
           --allow-singular to run anyway (results will depend on the grid).""")
end

method = pargs["method"]
if method == "auto"
  method = (P.energy != "interacting" && !P.hc_all) ? "transfer" : "brute"
end

grid = sphere_grid(pargs["ntheta"], pargs["nphi"])
@printf(stderr, "method=%s, grid %d x %d, threads=%d\n", method, grid.nθ, grid.nϕ,
        Threads.nthreads())
t0 = time()
res = if method == "transfer"
  run_transfer(P, grid; second = pargs["second-moments"], corr_length = pargs["corr-length"])
elseif method == "brute"
  run_brute(P, grid)
else
  error("method must be transfer|brute|auto")
end
@printf(stderr, "elapsed %.1f s; deepest attractive energy %.3g kT; coincidences %d\n",
        time() - t0, res["Lambda"], res["nsing"])
write_results(stdout, res, P)
