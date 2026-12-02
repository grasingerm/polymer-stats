# inc/quadrature.jl
#
# Deterministic (sampling-free) evaluation of the dielectric chain partition
# function, used as a reference for the MCMC results. Two methods:
#
# transfer  Nearest-neighbor ("Ising") or noninteracting energy, any n.
#           With only adjacent-pair terms the chain is a 1D Markov chain in the
#           monomer orientation, so
#               Z = sum_{k1..kn} s(k1) B(k1,k2) s(k2) ... B(k_{n-1},k_n) s(kn)
#           on an M-point sphere grid, with site weights s (field + force +
#           quadrature weight) and a bond kernel B (dipole-dipole + bending +
#           adjacent hard core). Moments of additive observables follow from a
#           forward recursion. Cost ~ n M^2 per case; cases that share a kernel
#           (same E0, K1, K2, kT, b, kappa, hard core, energy) but differ in force
#           or chain length are batched into the same matrix products.
#           Exact up to quadrature error; NOT applicable to long-range
#           interactions or to excluded volume between non-adjacent monomers.
#           Accuracy: FA and noninteracting cases converge to ~1e-5 at 32x64.
#           FD cases with strong attraction at the hard-core wall converge slowly
#           (the integrand peaks at the wall, a discontinuity the product grid
#           resolves only to one cell): ~0.005 in psi/pi, ~0.003 in S at 48x96.
#           Compare grids (grid_convergence study) before treating differences
#           of that size as sampler error.
#
# brute     Any energy (including full long-range "interacting") and any
#           hard-core rule, by tensor-product quadrature over (S^2)^n.
#           Cost ~ ntheta * M^(n-1) (azimuthal symmetry used when Fx = 0), so
#           n <= 4 in practice.
#
# Conventions follow inc/eap_chain.jl and inc/energy.jl (eps0 = 1):
#   mu_i = [K1 n n + K2 (I - n n)] E0 e3,  site energy -E0 mu_z/2 - b f.n,
#   dipole-dipole (mi.mj - 3 (mi.u)(mj.u)) / (4 pi r^3) between monomer midpoints,
#   bending kappa/2 (psi - psi0)^2. Check with quadrature_eap_chain.jl --self-test.

using LinearAlgebra
using FastGaussQuadrature
using Printf

struct QParams
  E0::Float64; K1::Float64; K2::Float64; kT::Float64
  Fz::Float64; Fx::Float64; b::Float64; κ::Float64; ψ0::Float64
  n::Int; energy::String; hc::Float64; hc_all::Bool
end

# hc is in units of b here; stored in absolute units
function QParams(; E0 = 0.0, K1 = 0.0, K2 = 0.0, kT = 1.0, Fz = 0.0, Fx = 0.0, b = 1.0,
                 kappa = 0.0, psi0 = 0.0, n = 100, energy = "Ising", hc = 0.0,
                 pairs = "adjacent")
  energy in ("Ising", "interacting", "noninteracting") ||
    error("energy must be Ising|interacting|noninteracting, got $energy")
  pairs in ("adjacent", "all") || error("pairs must be adjacent|all, got $pairs")
  n >= 2 || error("need at least 2 monomers")
  return QParams(E0, K1, K2, kT, Fz, Fx, b, kappa, psi0, n, energy, hc*b, pairs == "all")
end

# ---------------------------------------------------------------- physics ----
@inline function qdipole(nx, ny, nz, p::QParams)
  c = (p.K1 - p.K2) * p.E0 * nz
  return (c*nx, c*ny, c*nz + p.K2*p.E0)
end

@inline qsite_energy(nx, ny, nz, μz, p::QParams) =
  -0.5*p.E0*μz - p.b*(p.Fx*nx + p.Fz*nz)

@inline function qpair_dd(mix, miy, miz, mjx, mjy, mjz, rx, ry, rz)
  r2 = rx*rx + ry*ry + rz*rz
  rm = sqrt(r2)
  ux, uy, uz = rx/rm, ry/rm, rz/rm
  mi = mix*ux + miy*uy + miz*uz
  mj = mjx*ux + mjy*uy + mjz*uz
  return (mix*mjx + miy*mjy + miz*mjz - 3*mi*mj) / (4π*r2*rm)
end

@inline qbend(ψ, p::QParams) = p.κ/2 * (ψ - p.ψ0)^2

# total energy of one configuration (3 x n unit vectors), no hard core;
# readable reference used by the self-test
function qconfig_energy(p::QParams, Nm::AbstractMatrix)
  n = size(Nm, 2)
  μ = zeros(3, n); X = zeros(3, n); E = 0.0
  for i in 1:n
    m = qdipole(Nm[1,i], Nm[2,i], Nm[3,i], p)
    μ[1,i], μ[2,i], μ[3,i] = m
    E += qsite_energy(Nm[1,i], Nm[2,i], Nm[3,i], m[3], p)
    X[:,i] = (i == 1 ? 0.5*p.b*Nm[:,1] : X[:,i-1] + 0.5*p.b*(Nm[:,i-1] + Nm[:,i]))
  end
  for i in 1:n-1
    E += qbend(acos(clamp(dot(Nm[:,i], Nm[:,i+1]), -1.0, 1.0)), p)
  end
  if p.energy != "noninteracting"
    for i in 1:n-1
      jmax = p.energy == "interacting" ? n : i + 1
      for j in i+1:jmax
        r = X[:,i] - X[:,j]
        E += qpair_dd(μ[1,i], μ[2,i], μ[3,i], μ[1,j], μ[2,j], μ[3,j], r[1], r[2], r[3])
      end
    end
  end
  return E, μ
end

# ------------------------------------------------------------------- grid ----
struct SphereGrid
  N::Matrix{Float64}   # 3 x M unit vectors, point k = (i-1)*nϕ + j
  w::Vector{Float64}   # weights, sum = 4 pi
  nθ::Int
  nϕ::Int
end

function sphere_grid(nθ::Int, nϕ::Int)
  x, wx = gausslegendre(nθ)
  M = nθ*nϕ
  N = zeros(3, M); w = zeros(M)
  k = 0
  for i in 1:nθ, j in 1:nϕ
    k += 1
    ϕ = 2π*(j-1)/nϕ
    st = sqrt(max(0.0, 1 - x[i]^2))
    N[1,k] = st*cos(ϕ); N[2,k] = st*sin(ϕ); N[3,k] = x[i]
    w[k] = wx[i]*2π/nϕ
  end
  return SphereGrid(N, w, nθ, nϕ)
end

# ---------------------------------------------------------- bond kernel ----
# Everything that does not depend on force or chain length.
struct BondKernel
  B::Matrix{Float64}     # exp(-βΦ - Λ) on allowed pairs, 0 otherwise
  BΦ::Matrix{Float64}    # B .* Φ
  BΦ2::Matrix{Float64}   # B .* Φ.^2   (only if second moments requested)
  BΨ::Matrix{Float64}    # B .* ψ      (bond angle; NOT divided by n-1)
  μ::Matrix{Float64}     # 3 x M dipoles
  Λ::Float64             # deepest attractive bond energy, in kT
  nsing::Int             # exact coincidences skipped (should be 0 with a hard core)
end

kernel_key(p::QParams) = (p.E0, p.K1, p.K2, p.kT, p.b, p.κ, p.ψ0, p.energy, p.hc, p.hc_all)

function build_kernel(p::QParams, g::SphereGrid; second::Bool = false)
  p.energy == "interacting" &&
    error("transfer method cannot treat long-range interactions; use brute")
  p.hc_all && error("transfer method supports only an adjacent hard core")
  N = g.N; M = length(g.w); b = p.b; β = 1/p.kT
  interacting = p.energy == "Ising"
  μ = zeros(3, M)
  for k in 1:M
    m = qdipole(N[1,k], N[2,k], N[3,k], p)
    μ[1,k], μ[2,k], μ[3,k] = m
  end
  Φ = zeros(M, M); Ψ = zeros(M, M); B = zeros(M, M)
  nsing = Threads.Atomic{Int}(0)
  Threads.@threads for l in 1:M
    for k in 1:M
      dkl = N[1,k]*N[1,l] + N[2,k]*N[2,l] + N[3,k]*N[3,l]
      sx = 0.5*b*(N[1,k] + N[1,l]); sy = 0.5*b*(N[2,k] + N[2,l]); sz = 0.5*b*(N[3,k] + N[3,l])
      sep = sqrt(sx*sx + sy*sy + sz*sz)
      sep < p.hc && continue
      ψ = acos(clamp(dkl, -1.0, 1.0))
      e = qbend(ψ, p)
      if interacting
        if sep < 1e-12
          Threads.atomic_add!(nsing, 1)
          continue
        end
        e += qpair_dd(μ[1,k], μ[2,k], μ[3,k], μ[1,l], μ[2,l], μ[3,l], sx, sy, sz)
      end
      Φ[k,l] = e; Ψ[k,l] = ψ; B[k,l] = 1.0
    end
  end
  Λ = -Inf
  @inbounds for idx in eachindex(B)
    B[idx] > 0 && (Λ = max(Λ, -β*Φ[idx]))
  end
  @inbounds for idx in eachindex(B)
    B[idx] = B[idx] > 0 ? exp(-β*Φ[idx] - Λ) : 0.0
  end
  BΦ2 = second ? B .* Φ .* Φ : zeros(0, 0)
  Φ .*= B                      # in place: Φ becomes BΦ
  Ψ .*= B                      # in place: Ψ becomes BΨ
  return BondKernel(B, Φ, BΦ2, Ψ, μ, Λ, nsing[])
end

# ------------------------------------------------------ batched transfer ----
# All ps must share kernel_key; they may differ in Fz, Fx and n.
# Returns one result Dict per entry of ps (same order).
function transfer_batch(ps::Vector{QParams}, g::SphereGrid;
                        second::Bool = false, corr_length::Bool = false,
                        kernel::Union{Nothing,BondKernel} = nothing)
  isempty(ps) && return Dict{String,Any}[]
  key = kernel_key(ps[1])
  all(kernel_key(p) == key for p in ps) || error("transfer_batch: kernel keys differ")
  K = kernel === nothing ? build_kernel(ps[1], g; second = second) : kernel
  second && isempty(K.BΦ2) && error("kernel was built without second moments")
  N = g.N; M = length(g.w); p0 = ps[1]; b = p0.b; β = 1/p0.kT

  forces = unique([(p.Fz, p.Fx) for p in ps])
  C = length(forces)
  cof = Dict(f => c for (c, f) in enumerate(forces))
  nmax = maximum(p.n for p in ps)
  wanted = [Set{Int}() for _ in 1:C]
  for p in ps; push!(wanted[cof[(p.Fz, p.Fx)]], p.n); end

  As = hcat(b .* N[1,:], b .* N[2,:], b .* N[3,:], K.μ[1,:], K.μ[2,:], K.μ[3,:], N[3,:].^2)
  As2 = As.^2
  nA = size(As, 2)
  aU = Vector{Vector{Float64}}(undef, C); svec = Vector{Vector{Float64}}(undef, C)
  for (c, (Fz, Fx)) in enumerate(forces)
    u = [-0.5*p0.E0*K.μ[3,k] - b*(Fx*N[1,k] + Fz*N[3,k]) for k in 1:M]
    Λs = maximum(-β .* u)
    aU[c] = u
    svec[c] = g.w .* exp.(-β .* u .- Λs)
  end

  # column layout per force c, offset o = (c-1)*w:
  #   o+1 F0 | o+2..o+1+nA F1 | o+nA+2 F1U | o+nA+3 F1ψ | [o+nA+4..o+2nA+3 F2 | o+2nA+4 F2U]
  w = second ? 2nA + 4 : nA + 3
  F = zeros(M, w*C)
  for c in 1:C
    o = (c-1)*w; s = svec[c]; u = aU[c]
    F[:, o+1] = s
    F[:, o+2:o+1+nA] = s .* As
    F[:, o+nA+2] = s .* u
    if second
      F[:, o+nA+4:o+2nA+3] = s .* As2
      F[:, o+2nA+4] = s .* u.^2
    end
  end

  snap = Dict{Tuple{Int,Int},Dict{String,Any}}()
  function snapshot!(c, n)
    o = (c-1)*w
    Z = sum(@view F[:, o+1])
    m1 = vec(sum(@view(F[:, o+2:o+1+nA]), dims = 1)) ./ Z
    r = Dict{String,Any}("r" => m1[1:3], "p" => m1[4:6], "cos2" => m1[7],
                         "U" => sum(@view F[:, o+nA+2])/Z,
                         "psi" => sum(@view F[:, o+nA+3])/Z/(n-1),
                         "Lambda" => K.Λ, "nsing" => K.nsing)
    if second
      m2 = vec(sum(@view(F[:, o+nA+4:o+2nA+3]), dims = 1)) ./ Z
      r["rj2"] = m2[1:3]; r["pj2"] = m2[4:6]; r["U2"] = sum(@view F[:, o+2nA+4])/Z
    else
      r["rj2"] = fill(NaN, 3); r["pj2"] = fill(NaN, 3); r["U2"] = NaN
    end
    snap[(c, n)] = r
  end

  X0 = zeros(M, C); X1U = zeros(M, C)
  for i in 2:nmax
    G = K.B * F
    for c in 1:C
      o = (c-1)*w
      X0[:, c] .= @view F[:, o+1]
      X1U[:, c] .= @view F[:, o+nA+2]
    end
    H = K.BΦ * hcat(X0, X1U)
    L = K.BΨ * X0
    Q = second ? K.BΦ2 * X0 : nothing
    @inbounds for c in 1:C
      o = (c-1)*w; s = svec[c]; u = aU[c]
      G0 = G[:, o+1]
      G1 = G[:, o+2:o+1+nA]
      G1U = G[:, o+nA+2] .+ H[:, c]
      G1ψ = G[:, o+nA+3] .+ L[:, c]
      F[:, o+2:o+1+nA] = s .* (G1 .+ As .* G0)
      F[:, o+nA+2] = s .* (G1U .+ u .* G0)
      F[:, o+nA+3] = s .* G1ψ
      if second
        G2 = G[:, o+nA+4:o+2nA+3]
        G2U = G[:, o+2nA+4] .+ 2 .* H[:, C+c] .+ Q[:, c]
        F[:, o+nA+4:o+2nA+3] = s .* (G2 .+ 2 .* As .* G1 .+ As2 .* G0)
        F[:, o+2nA+4] = s .* (G2U .+ 2 .* u .* G1U .+ u.^2 .* G0)
      end
      F[:, o+1] = s .* G0
      mx = maximum(@view F[:, o+1])
      mx > 0 || error("transfer: partition function underflowed (no allowed configurations?)")
      F[:, o+1:o+w] ./= mx
      i in wanted[c] && snapshot!(c, i)
    end
  end

  if corr_length
    for c in 1:C
      sq = sqrt.(svec[c])
      T = Symmetric(sq .* K.B .* sq')
      top = eigvals(T, M-1:M)
      bot = eigvals(T, 1:1)
      λ1 = top[2]; λ2 = max(abs(top[1]), abs(bot[1]))
      ξ = 1/log(λ1/λ2)
      for (k, r) in snap
        k[1] == c && (r["xi"] = ξ)
      end
    end
  end

  return [snap[(cof[(p.Fz, p.Fx)], p.n)] for p in ps]
end

run_transfer(p::QParams, g::SphereGrid; kw...) = transfer_batch([p], g; kw...)[1]

# ------------------------------------------------------------ brute force ----
function run_brute(p::QParams, g::SphereGrid; maxcfg = 2e11, verbose = true)
  N = g.N; M = length(g.w); b = p.b; β = 1/p.kT; n = p.n
  sym = p.Fx == 0.0
  first_pts = sym ? [(i-1)*g.nϕ + 1 for i in 1:g.nθ] : collect(1:M)
  L1 = length(first_pts)
  ncfg = Float64(L1) * Float64(M)^(n-1)
  verbose && @printf(stderr, "brute: n=%d, M=%d, %.3g configurations%s\n", n, M, ncfg,
                     sym ? " (azimuthal symmetry used)" : "")
  ncfg > maxcfg && error("brute: too many configurations ($ncfg); reduce grid or n")

  μ = zeros(3, M); aU = zeros(M); lw = zeros(M)
  for k in 1:M
    m = qdipole(N[1,k], N[2,k], N[3,k], p)
    μ[1,k], μ[2,k], μ[3,k] = m
    aU[k] = qsite_energy(N[1,k], N[2,k], N[3,k], m[3], p)
    lw[k] = log(g.w[k])
  end
  lw1 = sym ? lw[first_pts] .+ log(g.nϕ) : lw

  nobs = 16   # rx ry rz rx2 ry2 rz2 px py pz px2 py2 pz2 U U2 cos2 psi
  nt = Threads.maxthreadid()
  acc = [zeros(nobs) for _ in 1:nt]; Zt = zeros(nt); mt = fill(-Inf, nt)
  sing = zeros(Int, nt); deepest = fill(-Inf, nt)
  interacting = p.energy != "noninteracting"
  allpairs = p.energy == "interacting"

  Threads.@threads :static for o in 0:(L1*M - 1)
    tid = Threads.threadid()
    idx = zeros(Int, n); X = zeros(3, n); v = zeros(nobs)
    idx[1] = first_pts[o ÷ M + 1]; idx[2] = o % M + 1
    for i in 3:n; idx[i] = 1; end
    while true
      ok = true; Uint = 0.0
      for i in 1:n
        k = idx[i]
        if i == 1
          X[1,1] = 0.5*b*N[1,k]; X[2,1] = 0.5*b*N[2,k]; X[3,1] = 0.5*b*N[3,k]
        else
          kp = idx[i-1]
          for a in 1:3; X[a,i] = X[a,i-1] + 0.5*b*(N[a,kp] + N[a,k]); end
        end
      end
      if p.hc > 0
        for i in 1:n-1
          jmax = p.hc_all ? n : i + 1
          for j in i+1:jmax
            dx = X[1,i]-X[1,j]; dy = X[2,i]-X[2,j]; dz = X[3,i]-X[3,j]
            if dx*dx + dy*dy + dz*dz < p.hc^2; ok = false; break; end
          end
          ok || break
        end
      end
      if ok && interacting
        for i in 1:n-1
          jmax = allpairs ? n : i + 1
          ki = idx[i]
          for j in i+1:jmax
            kj = idx[j]
            dx = X[1,i]-X[1,j]; dy = X[2,i]-X[2,j]; dz = X[3,i]-X[3,j]
            if dx*dx + dy*dy + dz*dz < 1e-24; ok = false; sing[tid] += 1; break; end
            Uint += qpair_dd(μ[1,ki], μ[2,ki], μ[3,ki], μ[1,kj], μ[2,kj], μ[3,kj], dx, dy, dz)
          end
          ok || break
        end
      end
      if ok
        Utot = Uint; logw = 0.0
        fill!(v, 0.0)
        ψsum = 0.0
        for i in 1:n
          k = idx[i]
          Utot += aU[k]
          logw += (i == 1 ? lw1[o ÷ M + 1] : lw[k])
          v[1] += b*N[1,k]; v[2] += b*N[2,k]; v[3] += b*N[3,k]
          v[7] += μ[1,k];   v[8] += μ[2,k];   v[9] += μ[3,k]
          v[15] += N[3,k]^2
          if i < n
            k2 = idx[i+1]
            d = N[1,k]*N[1,k2] + N[2,k]*N[2,k2] + N[3,k]*N[3,k2]
            ψ = acos(clamp(d, -1.0, 1.0))
            ψsum += ψ; Utot += qbend(ψ, p)
          end
        end
        v[4] = v[1]^2; v[5] = v[2]^2; v[6] = v[3]^2
        v[10] = v[7]^2; v[11] = v[8]^2; v[12] = v[9]^2
        v[13] = Utot; v[14] = Utot^2; v[16] = ψsum/(n-1)
        deepest[tid] = max(deepest[tid], -β*Uint)
        lwt = logw - β*Utot
        if lwt > mt[tid]
          sc = exp(mt[tid] - lwt)
          acc[tid] .*= sc; Zt[tid] *= sc; mt[tid] = lwt
        end
        wt = exp(lwt - mt[tid])
        Zt[tid] += wt
        @inbounds for a in 1:nobs; acc[tid][a] += wt*v[a]; end
      end
      i = n
      while i >= 3
        idx[i] += 1
        idx[i] <= M && break
        idx[i] = 1; i -= 1
      end
      i < 3 && break
    end
  end

  m = maximum(mt)
  isfinite(m) || error("brute: no allowed configurations")
  Z = sum(Zt[t]*exp(mt[t] - m) for t in 1:nt if isfinite(mt[t]))
  A = sum(acc[t]*exp(mt[t] - m) for t in 1:nt if isfinite(mt[t])) ./ Z
  if sym
    # the first monomer was pinned at phi = 0; restore azimuthal symmetry of the
    # transverse components (means vanish, second moments are shared equally)
    A[1] = A[2] = 0.0; A[7] = A[8] = 0.0
    A[4] = A[5] = 0.5*(A[4] + A[5]); A[10] = A[11] = 0.5*(A[10] + A[11])
  end
  return Dict{String,Any}("r" => A[1:3], "rj2" => A[4:6], "p" => A[7:9], "pj2" => A[10:12],
                          "U" => A[13], "U2" => A[14], "cos2" => A[15], "psi" => A[16],
                          "Lambda" => max(maximum(deepest), 0.0), "nsing" => sum(sing))
end

# --------------------------------------------------------------- output ----
# same format as mcmc_clustering_eap_chain.jl, plus optional <xi>
function write_results(io::IO, res::Dict, p::QParams)
  println(io, "<r>    =   $(res["r"])")
  println(io, "<r/nb> =   $(res["r"] ./ (p.b*p.n))")
  println(io, "<rj2>  =   $(res["rj2"])")
  println(io, "<r2>   =   $(sum(res["rj2"]))")
  println(io, "<p>    =   $(res["p"])")
  println(io, "<pj2>  =   $(res["pj2"])")
  println(io, "<p2>   =   $(sum(res["pj2"]))")
  println(io, "<U>    =   $(res["U"])")
  println(io, "<U2>   =   $(res["U2"])")
  println(io, "<cos2(θ)>   =   $(res["cos2"])")
  println(io, "<ψ>    =   $(res["psi"])")
  println(io, "AR     =   NaN")
  haskey(res, "xi") && println(io, "<xi>   =   $(res["xi"])")
  println(io, "Lambda =   $(res["Lambda"])")
  println(io, "nsing  =   $(res["nsing"])")
end
