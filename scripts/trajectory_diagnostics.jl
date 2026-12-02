# trajectory_diagnostics.jl
#
# Post-processes <prefix>_trajectory.csv files written by mcmc_clustering_eap_chain.jl
# (nearest-neighbor "Ising" runs) and reports, per file:
#
#   * dU = U_all_pairs - U_nearest_neighbor, the through-space dipole energy the
#     nearest-neighbor model neglects, in units of kT (mean, std, min, max)
#   * minimum adjacent and non-adjacent midpoint separations
#   * the mutual-induction expansion parameter chi/(4 pi r^3) for adjacent pairs
#     (the non-self-consistent energy is exact through O(chi^2); this ratio sets
#     the size of the neglected O(chi^3) terms)
#   * an importance-reweighting estimate of <sum cos^2 theta> and <psi> under the
#     full long-range energy, with the effective sample size. If ESS/frames is
#     tiny, long-range terms are not a perturbation and reweighting is meaningless.
#
# Usage:
#   julia trajectory_diagnostics.jl --K1 1 --K2 0 --E0 2 --kT 1 run_trajectory.csv [...]
#
# Frames are thinned samples (every --stepout steps), so treat the statistics as
# indicative, not as precise estimates.

using ArgParse
using DelimitedFiles
using LinearAlgebra
using Printf

s = ArgParseSettings(description = "Neglected long-range energy in nearest-neighbor trajectories");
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
  "--mlen", "-b"
    arg_type = Float64
    default = 1.0
  "--skip"
    help = "number of initial frames to discard"
    arg_type = Int
    default = 0
  "files"
    help = "trajectory csv files"
    nargs = '+'
    required = true
end
pargs = parse_args(s);

@inline function tdipole(nx, ny, nz, E0, K1, K2)
  c = (K1 - K2)*E0*nz
  return (c*nx, c*ny, c*nz + K2*E0)
end

@inline function tpair(μ, i, j, X)
  rx = X[1,i]-X[1,j]; ry = X[2,i]-X[2,j]; rz = X[3,i]-X[3,j]
  r2 = rx*rx + ry*ry + rz*rz; rm = sqrt(r2)
  ux, uy, uz = rx/rm, ry/rm, rz/rm
  mi = μ[1,i]*ux + μ[2,i]*uy + μ[3,i]*uz
  mj = μ[1,j]*ux + μ[2,j]*uy + μ[3,j]*uz
  return (μ[1,i]*μ[1,j] + μ[2,i]*μ[2,j] + μ[3,i]*μ[3,j] - 3*mi*mj)/(4π*r2*rm), rm
end

function analyze(file, E0, K1, K2, kT, b, skip)
  data, header = readdlm(file, ',', Float64, header = true)
  header = vec(header)
  phicols = findall(h -> startswith(String(h), "phi"), header)
  n = length(phicols)
  @assert all(String(header[c+1]) == "theta" * String(header[c])[4:end] for c in phicols)
  χ = max(abs(K1), abs(K2))
  frames = (skip+1):size(data, 1)
  nf = length(frames)
  dU = zeros(nf); c2 = zeros(nf); ψm = zeros(nf)
  minadj = Inf; minnon = Inf; maxpar = 0.0; pars = Float64[]
  N = zeros(3, n); μ = zeros(3, n); X = zeros(3, n)
  for (f, row) in enumerate(frames)
    for i in 1:n
      ϕ = data[row, phicols[i]]; θ = data[row, phicols[i]+1]
      N[1,i] = cos(ϕ)*sin(θ); N[2,i] = sin(ϕ)*sin(θ); N[3,i] = cos(θ)
      μ[1,i], μ[2,i], μ[3,i] = tdipole(N[1,i], N[2,i], N[3,i], E0, K1, K2)
      X[:,i] = i == 1 ? 0.5*b*N[:,1] : X[:,i-1] + 0.5*b*(N[:,i-1] + N[:,i])
    end
    nonadj = 0.0
    for i in 1:n-1
      e, r = tpair(μ, i, i+1, X)
      minadj = min(minadj, r)
      p = χ/(4π*r^3); push!(pars, p); maxpar = max(maxpar, p)
      for j in i+2:n
        e2, r2 = tpair(μ, i, j, X)
        nonadj += e2; minnon = min(minnon, r2)
      end
    end
    dU[f] = nonadj/kT
    c2[f] = sum(N[3,:].^2)
    ψm[f] = sum(acos(clamp(dot(N[:,i], N[:,i+1]), -1.0, 1.0)) for i in 1:n-1)/(n-1)
  end
  lw = -dU; m = maximum(lw); w = exp.(lw .- m)
  ess = sum(w)^2/sum(w.^2)
  sort!(pars)
  @printf("%s\n  n=%d, frames=%d\n", file, n, nf)
  @printf("  neglected through-space energy dU/kT: mean %+.3g  std %.3g  min %+.3g  max %+.3g\n",
          sum(dU)/nf, sqrt(max(0.0, sum(dU.^2)/nf - (sum(dU)/nf)^2)), minimum(dU), maximum(dU))
  @printf("  min midpoint separation: adjacent %.3g b, non-adjacent %.3g b\n", minadj/b, minnon/b)
  @printf("  induction parameter chi/(4 pi r^3), adjacent pairs: median %.3g, 99th pct %.3g, max %.3g\n",
          pars[cld(length(pars),2)], pars[clamp(round(Int, 0.99*length(pars)), 1, length(pars))], maxpar)
  @printf("  <sum cos^2>: NN %.4f -> reweighted %.4f;  <psi>: NN %.4f -> reweighted %.4f;  ESS %.1f of %d (%.1f%%)\n",
          sum(c2)/nf, sum(w .* c2)/sum(w), sum(ψm)/nf, sum(w .* ψm)/sum(w), ess, nf, 100*ess/nf)
end

for f in pargs["files"]
  analyze(f, pargs["E0"], pargs["K1"], pargs["K2"], pargs["kT"], pargs["mlen"], pargs["skip"])
end
