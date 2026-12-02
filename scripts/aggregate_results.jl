# scripts/aggregate_results.jl
#
# Tabulates a study directory written by run_studies.jl:
#
#   <study>/raw.csv       one row per case (every MCMC replica, every transfer/brute case)
#   <study>/summary.csv   one row per parameter set: replica mean and standard error
#                         (<col>_mean, <col>_sem, nruns); transfer/brute rows have nruns = 1
#
# Columns: the manifest parameters (tag, method, sampler, scheme, energy, hc, pairs,
# E0, K1, K2, kT, Fz, Fx, n, b, kappa, ...) followed by the averages
#   r1 r2 r3 rj2_1 rj2_2 rj2_3 r2 p1 p2 p3 pj2_1 pj2_2 pj2_3 p2 U U2 cos2 psi AR [xi] Lambda nsing
# and derived quantities
#   S        Hermans parameter, (3 cos2/n - 1)/2
#   lam1     r1/(n b)   stretch orthogonal to the field
#   lam3     r3/(n b)   stretch along the field
#   lam_rms  sqrt(<r^2>)/(n b)
#   chi      max(K1, K2)
#   Etilde   E0 sqrt(chi/kT)          (Fig. 4 abscissa)
#   pnorm    p3/(n chi E0)            (Fig. 4 ordinate)
#   psi_pi   <psi>/pi
#
# Usage: julia scripts/aggregate_results.jl results/<study> [results/<study2> ...]

using Printf
using Statistics

const OUTKEYS = Dict("<r>" => ["r1", "r2", "r3"], "<rj2>" => ["rj2_1", "rj2_2", "rj2_3"],
                     "<r2>" => ["r2"], "<p>" => ["p1", "p2", "p3"],
                     "<pj2>" => ["pj2_1", "pj2_2", "pj2_3"], "<p2>" => ["p2"],
                     "<U>" => ["U"], "<U2>" => ["U2"], "<cos2(θ)>" => ["cos2"], "<ψ>" => ["psi"],
                     "AR" => ["AR"], "<xi>" => ["xi"], "Lambda" => ["Lambda"], "nsing" => ["nsing"])
const OUTCOLS = ["r1", "r2", "r3", "rj2_1", "rj2_2", "rj2_3", "r2", "p1", "p2", "p3",
                 "pj2_1", "pj2_2", "pj2_3", "p2", "U", "U2", "cos2", "psi", "AR", "xi",
                 "Lambda", "nsing"]
const DERIVED = ["S", "lam1", "lam3", "lam_rms", "chi", "Etilde", "pnorm", "psi_pi"]
const NUMERIC_PARAMS = ["hc", "E0", "K1", "K2", "kT", "Fz", "Fx", "n", "b", "kappa", "run",
                        "steps", "burnin", "ntheta", "nphi"]

parsenum(s) = (x = tryparse(Float64, strip(s)); x === nothing ? NaN : x)

function parse_out(path)
  d = Dict{String,Float64}()
  for line in eachline(path)
    occursin("=", line) || continue
    k, v = strip.(split(line, "="; limit = 2))
    haskey(OUTKEYS, k) || continue
    vals = startswith(v, "[") ? parsenum.(split(strip(v, ['[', ']']), ",")) : [parsenum(v)]
    for (name, x) in zip(OUTKEYS[k], vals); d[name] = x; end
  end
  return d
end

function derived!(d, prm)
  n = prm["n"]; b = prm["b"]
  chi = max(prm["K1"], prm["K2"])
  d["S"] = 0.5*(3*get(d, "cos2", NaN)/n - 1)
  d["lam1"] = get(d, "r1", NaN)/(n*b)
  d["lam3"] = get(d, "r3", NaN)/(n*b)
  d["lam_rms"] = sqrt(max(get(d, "r2", NaN), 0.0))/(n*b)
  d["chi"] = chi
  d["Etilde"] = prm["E0"]*sqrt(chi/prm["kT"])
  d["pnorm"] = (chi > 0 && prm["E0"] > 0) ? get(d, "p3", NaN)/(n*chi*prm["E0"]) : NaN
  d["psi_pi"] = get(d, "psi", NaN)/π
end

fmt(x::Float64) = isnan(x) ? "NaN" : @sprintf("%.10g", x)
fmt(x) = string(x)

function aggregate(dir)
  lines = readlines(joinpath(dir, "manifest.csv"))
  header = split(lines[1], ",")
  rows = [Dict(zip(header, split(l, ","))) for l in lines[2:end]]
  pcols = [h for h in header if !(h in ("id", "out", "prefix"))]
  vcols = vcat(OUTCOLS, DERIVED)
  recs = []
  nmiss = 0
  for r in rows
    f = joinpath(dir, r["out"])
    if !(isfile(f) && filesize(f) > 0)
      nmiss += 1
      continue
    end
    prm = Dict(k => parsenum(r[k]) for k in NUMERIC_PARAMS)
    d = parse_out(f)
    derived!(d, prm)
    push!(recs, (r, d))
  end
  open(joinpath(dir, "raw.csv"), "w") do io
    println(io, join(vcat(["id"], pcols, vcols), ","))
    for (r, d) in recs
      println(io, join(vcat([r["id"]], [r[c] for c in pcols], [fmt(get(d, c, NaN)) for c in vcols]), ","))
    end
  end
  gcols = [c for c in pcols if c != "run"]
  groups = Dict{Vector{String},Vector{Any}}()
  order = Vector{Vector{String}}()
  for (r, d) in recs
    k = [r[c] for c in gcols]
    haskey(groups, k) || push!(order, k)
    push!(get!(groups, k, Any[]), d)
  end
  open(joinpath(dir, "summary.csv"), "w") do io
    println(io, join(vcat(gcols, ["nruns"], vec(permutedims(hcat(vcols .* "_mean", vcols .* "_sem")))), ","))
    for k in order
      ds = groups[k]
      cols = String[]
      for c in vcols
        x = [get(d, c, NaN) for d in ds]
        x = x[.!isnan.(x)]
        m = isempty(x) ? NaN : mean(x)
        se = length(x) > 1 ? std(x)/sqrt(length(x)) : NaN
        push!(cols, fmt(m), fmt(se))
      end
      println(io, join(vcat(k, [string(length(ds))], cols), ","))
    end
  end
  @printf("%s: %d cases tabulated, %d missing -> raw.csv, summary.csv (%d parameter sets)\n",
          dir, length(recs), nmiss, length(order))
end

isempty(ARGS) && (println("usage: julia scripts/aggregate_results.jl results/<study> ..."); exit(1))
foreach(aggregate, ARGS)
