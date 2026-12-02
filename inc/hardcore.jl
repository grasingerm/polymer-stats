# inc/hardcore.jl
#
# Short-range regularization for the point-dipole chain: configurations in which
# two monomer midpoints are closer than d get infinite energy (Metropolis rejects
# them). Without this, the dipole-dipole energy is unbounded below at vanishing
# separation and the partition function diverges (FD: ~ -1/q^3 near fold-back;
# FA: ~ -1/q along a thin set of nearly transverse, antiparallel neighbors).
#
# Wraps any existing Energy, so EAPChain and the energy files are unchanged:
#   chain.UFunction = HardcoreEnergy(chain.UFunction, d, allpairs)

struct HardcoreEnergy <: Energy
  inner::Energy
  d::Float64        # minimum midpoint separation (absolute units, i.e. hardcore * mlen)
  allpairs::Bool    # false: adjacent monomers only; true: every pair
end

function violates_hardcore(chain::EAPChain, d::Float64, allpairs::Bool)
  d2 = d*d
  N = n(chain)
  @inbounds for i in 1:N-1
    jmax = allpairs ? N : i + 1
    for j in i+1:jmax
      dx = chain.xs[1,i] - chain.xs[1,j]
      dy = chain.xs[2,i] - chain.xs[2,j]
      dz = chain.xs[3,i] - chain.xs[3,j]
      if dx*dx + dy*dy + dz*dz < d2
        return true
      end
    end
  end
  return false
end

function (h::HardcoreEnergy)(chain::EAPChain)
  return violates_hardcore(chain, h.d, h.allpairs) ? Inf : h.inner(chain)
end

# Replace the chain's orientations with a random configuration that satisfies the
# hard core, grown monomer by monomer (each new monomer is redrawn uniformly on
# the sphere until it clears the previous one, or all previous ones if allpairs).
function hardcore_start!(chain::EAPChain, d::Float64, allpairs::Bool;
                         maxtries::Int = 10_000, maxrestarts::Int = 100)
  N = n(chain); b = chain.b; d2 = d*d
  ns = zeros(3, N); xs = zeros(3, N); v = zeros(3); x = zeros(3)
  for attempt in 1:maxrestarts
    ok = true
    for i in 1:N
      placed = false
      for t in 1:maxtries
        v .= randn(3); v ./= norm(v)
        x .= (i == 1) ? 0.5*b .* v : view(xs, :, i-1) .+ 0.5*b .* (view(ns, :, i-1) .+ v)
        good = true
        for j in (allpairs ? 1 : max(1, i-1)):(i-1)
          if sum(abs2, x .- view(xs, :, j)) < d2
            good = false
            break
          end
        end
        if good
          ns[:, i] .= v; xs[:, i] .= x; placed = true
          break
        end
      end
      if !placed
        ok = false
        break
      end
    end
    if ok
      for i in 1:N
        θ = acos(clamp(ns[3,i], -1.0, 1.0)); ϕ = atan(ns[2,i], ns[1,i])
        move!(chain, i, ϕ - chain.ϕs[i], θ - chain.θs[i])
      end
      isfinite(chain.U) || error("hardcore_start!: constructed start violates the hard core")
      return chain
    end
  end
  error("hardcore_start!: could not grow a chain satisfying the hard core")
end
