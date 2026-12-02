# scripts/analyze_convergence.jl
#
# Tables I-II from the tables_convergence study. For each condition (tag) and
# sampler (SS, US, SA), over the observables of Eq. (4.4)
#   r1 r2 r3 p1 p2 p3 U r1^2 r2^2 r3^2 p1^2 p2^2 p3^2 U^2
# it reports
#   alpha_O  slope of log|<O>_K - O_ref| vs log K for the replica-averaged running mean
#   E_O      mean over replicas of |<O>_final - O_ref| / O*
# with two choices of reference O_ref:
#   "paper"  the final replica mean (the definition in the submitted manuscript)
#   "exact"  the transfer-matrix value (available now that the model is well posed)
# and, for the exact reference, the bias z-score |mean_final - exact| / SEM.
# A sampler that mixes well but is biased shows E_paper small, E_exact large, z >> 1.
#
# Scales: r* = b, p* = chi_par E0, U* = chi_par E0^2; squared observables use O*^2.
#
# Usage: julia scripts/analyze_convergence.jl results/tables_convergence
# Writes convergence_by_observable.csv and convergence_tables.csv in that directory.

using DelimitedFiles
using Printf
using Statistics

const OBS = [("r1", "r1", 1), ("r2", "r2", 1), ("r3", "r3", 1),
             ("p1", "p1", 2), ("p2", "p2", 2), ("p3", "p3", 2), ("U", "U", 3),
             ("r1sq", "rj2_1", 4), ("r2sq", "rj2_2", 4), ("r3sq", "rj2_3", 4),
             ("p1sq", "pj2_1", 5), ("p2sq", "pj2_2", 5), ("p3sq", "pj2_3", 5), ("Usq", "U2", 6)]

parsenum(s) = (x = tryparse(Float64, strip(s)); x === nothing ? NaN : x)

function parse_out(path)
  keys = Dict("<r>" => ["r1", "r2", "r3"], "<rj2>" => ["rj2_1", "rj2_2", "rj2_3"],
              "<p>" => ["p1", "p2", "p3"], "<pj2>" => ["pj2_1", "pj2_2", "pj2_3"],
              "<U>" => ["U"], "<U2>" => ["U2"])
  d = Dict{String,Float64}()
  for line in eachline(path)
    occursin("=", line) || continue
    k, v = strip.(split(line, "="; limit = 2))
    haskey(keys, k) || continue
    vals = startswith(v, "[") ? parsenum.(split(strip(v, ['[', ']']), ",")) : [parsenum(v)]
    for (nm, x) in zip(keys[k], vals); d[nm] = x; end
  end
  return d
end

function slope(K, err)
  m = (err .> 0) .& isfinite.(err)
  sum(m) < 3 && return NaN
  x = log.(K[m]); y = log.(err[m])
  return cov(x, y)/var(x)
end

function analyze(dir)
  lines = readlines(joinpath(dir, "manifest.csv"))
  hdr = split(lines[1], ",")
  rows = [Dict(zip(hdr, split(l, ","))) for l in lines[2:end]]
  byobs = open(joinpath(dir, "convergence_by_observable.csv"), "w")
  println(byobs, "tag,sampler,obs,nrep,ref_exact,mean_final,sem_final,alpha_paper,alpha_exact,E_paper,E_exact,z_exact")
  tab = open(joinpath(dir, "convergence_tables.csv"), "w")
  println(tab, "tag,sampler,nrep,min_alpha_paper,max_alpha_paper,min_E_paper,max_E_paper,min_alpha_exact,max_alpha_exact,min_E_exact,max_E_exact,max_z_exact")
  for tag in unique(r["tag"] for r in rows)
    ref = [r for r in rows if r["tag"] == tag && r["method"] == "transfer"]
    isempty(ref) && (@warn "no transfer reference for $tag"; continue)
    r0 = ref[argmax([parsenum(r["ntheta"]) for r in ref])]      # finest grid
    exact = parse_out(joinpath(dir, r0["out"]))
    E0 = parsenum(r0["E0"]); chi = max(parsenum(r0["K1"]), parsenum(r0["K2"])); b = parsenum(r0["b"])
    scale = [b, chi*E0, chi*E0^2, b^2, (chi*E0)^2, (chi*E0^2)^2]
    @printf("\n%s  (E0=%s, Fz=%s, Fx=%s, kT=%s)\n", tag, r0["E0"], r0["Fz"], r0["Fx"], r0["kT"])
    @printf("  %-4s %4s  %-25s  %-25s  %-25s  %-25s  %8s\n", "", "nrep", "alpha (paper ref)",
            "E (paper ref)", "alpha (exact ref)", "E (exact ref)", "max z")
    same_model(r) = all(r[k] == r0[k] for k in ("energy", "hc", "pairs", "E0", "K1", "K2",
                                                  "kT", "Fz", "Fx", "n", "b", "kappa"))
    for smp in ["SS", "US", "SA"]
      runs = [r for r in rows if r["tag"] == tag && r["method"] == "mcmc" &&
                                 r["sampler"] == smp && same_model(r)]
      files = [joinpath(dir, r["prefix"] * "_rolling.csv") for r in runs]
      files = filter(isfile, files)
      length(files) < 2 && continue
      data = [readdlm(f, ',', Float64; header = true) for f in files]
      cols = string.(vec(data[1][2]))
      L = minimum(size(d[1], 1) for d in data)
      L < 10 && continue
      K = data[1][1][1:L, 1]
      res = []
      for (col, ekey, si) in OBS
        j = findfirst(==(col), cols)
        j === nothing && continue
        A = hcat([d[1][1:L, j] for d in data]...)           # L x R running means
        Abar = vec(mean(A, dims = 2))
        fin = A[end, :]
        ref_p = Abar[end]; ref_e = get(exact, ekey, NaN)
        tail = K .<= K[end]/2
        a_p = slope(K[tail], abs.(Abar[tail] .- ref_p))
        a_e = slope(K, abs.(Abar .- ref_e))
        E_p = mean(abs.(fin .- ref_p))/scale[si]
        E_e = mean(abs.(fin .- ref_e))/scale[si]
        sem = std(fin)/sqrt(length(fin))
        z = abs(mean(fin) - ref_e)/sem
        push!(res, (a_p, a_e, E_p, E_e, z))
        println(byobs, join([tag, smp, col, length(fin), ref_e, mean(fin), sem, a_p, a_e, E_p, E_e, z], ","))
      end
      isempty(res) && continue
      f(i) = filter(isfinite, [x[i] for x in res])
      mm(v) = isempty(v) ? (NaN, NaN) : (minimum(v), maximum(v))
      ap = mm(f(1)); ae = mm(f(2)); Ep = mm(f(3)); Ee = mm(f(4)); zmax = mm(f(5))[2]
      @printf("  %-4s %4d  %+.3f .. %+.3f        %.4f .. %-12.4g  %+.3f .. %+.3f        %.4f .. %-12.4g  %8.1f\n",
              smp, length(files), ap..., Ep..., ae..., Ee..., zmax)
      println(tab, join([tag, smp, length(files), ap..., Ep..., ae..., Ee..., zmax], ","))
    end
  end
  close(byobs); close(tab)
end

isempty(ARGS) && (println("usage: julia scripts/analyze_convergence.jl results/tables_convergence"); exit(1))
foreach(analyze, ARGS)
