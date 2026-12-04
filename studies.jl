# studies.jl
#
# Every simulation behind the paper, plus the reference checks requested in
# review, as named studies. Each study is a function returning a vector of
# cases; run_studies.jl executes them and aggregate_results.jl tabulates them.
#
# Edit the constants in the first block to change the model or the grids.
# A case is a NamedTuple with exactly the fields of CASE_DEFAULTS.
#
# Methods:
#   mcmc      mcmc_clustering_eap_chain.jl (sampler SS | US | SA, move scheme mixture|combined)
#   transfer  inc/quadrature.jl transfer matrix: exact (to quadrature) for the
#             nearest-neighbor ("Ising") and noninteracting energies with an
#             adjacent hard core, at any n. The reference for every n = 100 result.
#   brute     inc/quadrature.jl tensor quadrature: any energy and hard-core rule,
#             n <= 4. The reference for the full long-range energy.

using Printf

# ============================================================== settings ====
# Hard core: minimum distance between monomer midpoints, units of b. Applied to
# adjacent monomers only, it is equivalent to a maximum bond angle
#   psi_max = 2 acos(D_HC), e.g. D_HC = 0.3 -> 145 degrees,
# which is all the nearest-neighbor model needs to be well posed.
const D_HC = 0.3
const D_SWEEP = [0.1, 0.2, 0.3, 0.4, 0.5]

const FA = (K1 = 1.0, K2 = 0.0)          # field-aligning,    chi_par = 1
const FD = (K1 = 0.0, K2 = 1.0)          # field-disaligning, chi_perp = 1

const F_MARKERS = vcat(collect(0.0:0.05:1.0), collect(1.5:0.5:5.0))   # MCMC force grid (Figs. 2-3)
const F_LINE = collect(0.0:0.05:5.0)                                  # transfer force grid (lines)
const FIG2_E0 = [0.0, 1.0, 2.0, 3.0, 5.0]
const FIG3_E0_FA = [0.0, 1.0, 2.0, 3.0, 5.0]
const FIG3_E0_FD = [0.0, 0.01, 0.1, 1.0, 5.0]
const FIG4_ETILDE = vcat(collect(0.05:0.05:1.0), collect(1.5:0.5:5.0), collect(6.0:1.0:10.0))
const FIG4_CHI = [1e-2, 1.0]

logrange(a, b, k) = exp10.(range(log10(a), log10(b), length = k))
const MAP_E0 = logrange(0.2, 5.0, 21)
const MAP_CHI_FA = logrange(1e-2, 1e1, 21)
const MAP_CHI_FD = logrange(1e-3, 1e1, 21)
const MAP_MCMC_STRIDE = 3                 # MCMC on every 3rd map point in each direction

# representative points for the reference checks (f = force along the field)
const REP_POINTS = [
  (label = "FA-E1",   FA..., E0 = 1.0, Fz = 0.0),
  (label = "FA-E3",   FA..., E0 = 3.0, Fz = 0.0),
  (label = "FA-E5",   FA..., E0 = 5.0, Fz = 0.0),
  (label = "FA-E3f",  FA..., E0 = 3.0, Fz = 0.5),
  (label = "FD-E0.1", FD..., E0 = 0.1, Fz = 0.0),
  (label = "FD-E1",   FD..., E0 = 1.0, Fz = 0.0),
  (label = "FD-E3",   FD..., E0 = 3.0, Fz = 0.0),
  (label = "FD-E1f",  FD..., E0 = 1.0, Fz = 1.0),
]

# MCMC run lengths (paper values)
const LONG = (steps = 2_500_000, burnin = 100_000)     # Figs. 3-6
const SHORT = (steps = 1_000_000, burnin = 50_000)     # Fig. 2, Tables I-II
const GRID = (ntheta = 48, nphi = 96)                  # transfer quadrature grid
# Reference values for the validation studies are computed on several grids; their
# spread is the reference uncertainty. FA and noninteracting cases converge to
# ~1e-5. FD cases with strong attraction at the hard-core wall converge slowly
# (integrand peaked at the wall): expect ~0.005 in psi/pi and ~0.003 in S at 48x96.
const REF_GRIDS = [(32, 64), (48, 96), (64, 128)]

# ================================================================= cases ====
const CASE_DEFAULTS = (
  tag = "", method = "mcmc", sampler = "SA", scheme = "mixture",
  energy = "Ising", hc = D_HC, pairs = "adjacent",
  E0 = 0.0, K1 = 0.0, K2 = 0.0, kT = 1.0, Fz = 0.0, Fx = 0.0,
  n = 100, b = 1.0, kappa = 0.0, run = 1,
  steps = LONG.steps, burnin = LONG.burnin, burnsched = "[1000; 100; 10; 2; 1]",
  stepout = 2500, trajstepout = 0,
  ntheta = GRID.ntheta, nphi = GRID.nphi, second = false, corr = false,
)

function mk(; kw...)
  extra = setdiff(keys(kw), keys(CASE_DEFAULTS))
  isempty(extra) || error("unknown case fields: $(collect(extra))")
  c = merge(CASE_DEFAULTS, (; kw...))
  if c.method != "mcmc"            # deterministic: one "replica", no sampling settings
    c = merge(c, (sampler = "", scheme = "", run = 0, steps = 0, burnin = 0))
  end
  return c
end

reps(c, R) = [merge(c, (run = r,)) for r in 1:R]
pick(p) = (K1 = p.K1, K2 = p.K2, E0 = p.E0, Fz = p.Fz)

fmtv(x) = replace(@sprintf("%.6g", x), "." => "p", "-" => "m", "+" => "")

function case_id(c)
  head = c.method == "mcmc" ? "mcmc-$(c.sampler)-$(c.scheme)" : "$(c.method)-g$(c.ntheta)x$(c.nphi)"
  parts = [head, c.energy, "hc-$(fmtv(c.hc))$(c.pairs == "all" ? "all" : "adj")",
           "E0-$(fmtv(c.E0))", "K1-$(fmtv(c.K1))", "K2-$(fmtv(c.K2))", "kT-$(fmtv(c.kT))",
           "Fz-$(fmtv(c.Fz))", "Fx-$(fmtv(c.Fx))", "n-$(c.n)", "b-$(fmtv(c.b))",
           "kappa-$(fmtv(c.kappa))"]
  c.second && push!(parts, "m2")
  c.corr && push!(parts, "xi")
  c.method == "mcmc" && push!(parts, @sprintf("run-%03d", c.run))
  return join(parts, "_")
end

# ============================================================== studies ====
# --- reference checks (cheap; run these first) ---

"Transfer-matrix grid convergence at the hardest points (deep wells, low T, map corners)."
function grid_convergence()
  pts = vcat([pick(p) for p in REP_POINTS],
             [(FA..., E0 = 5.0, Fz = 0.0), (K1 = 10.0, K2 = 0.0, E0 = 5.0, Fz = 0.0),
              (K1 = 0.0, K2 = 10.0, E0 = 5.0, Fz = 0.0), (K1 = 10.0, K2 = 0.0, E0 = 0.2, Fz = 0.0)])
  cs = []
  for d in [0.1, D_HC, 0.5], (nt, np) in [(24, 48), (32, 64), (48, 96), (64, 128)]
    for p in pts
      push!(cs, mk(; tag = "rep", method = "transfer", hc = d, ntheta = nt, nphi = np, p...))
    end
    for (E0, Fx, Fz, kT) in [(1.0, 0.0, 0.0, 0.1), (1.0, 0.0, 1.0, 0.1), (1.0, 1.0, 0.0, 0.1)]
      push!(cs, mk(; tag = "table", method = "transfer", hc = d, ntheta = nt, nphi = np,
                   FA..., E0 = E0, Fx = Fx, Fz = Fz, kT = kT))
    end
  end
  return cs
end

"Sensitivity of the main results to the hard-core size (transfer only, 32x64 grid)."
function hardcore_sensitivity()
  cs = []
  g = (ntheta = 32, nphi = 64)
  for d in D_SWEEP
    for E0 in logrange(0.2, 5.0, 13), K1 in logrange(1e-2, 1e1, 13)
      push!(cs, mk(; tag = "mapFA", method = "transfer", hc = d, g..., K1 = K1, K2 = 0.0, E0 = E0))
    end
    for E0 in logrange(0.2, 5.0, 13), K2 in logrange(1e-3, 1e1, 13)
      push!(cs, mk(; tag = "mapFD", method = "transfer", hc = d, g..., K1 = 0.0, K2 = K2, E0 = E0))
    end
    for en in ["Ising", "noninteracting"], f in 0.0:0.1:5.0
      for E0 in FIG3_E0_FA
        push!(cs, mk(; tag = "fig3a", method = "transfer", energy = en, hc = d, g..., FA..., E0 = E0, Fz = f))
      end
      for E0 in FIG3_E0_FD
        push!(cs, mk(; tag = "fig3b", method = "transfer", energy = en, hc = d, g..., FD..., E0 = E0, Fz = f))
      end
    end
    for chi in FIG4_CHI, Et in FIG4_ETILDE
      push!(cs, mk(; tag = "fig4FA", method = "transfer", hc = d, g..., K1 = chi, K2 = 0.0, E0 = Et/sqrt(chi)))
      push!(cs, mk(; tag = "fig4FD", method = "transfer", hc = d, g..., K1 = 0.0, K2 = chi, E0 = Et/sqrt(chi)))
    end
  end
  return cs
end

"Exact checks at n = 3, 4: brute quadrature (full long-range and nearest-neighbor) vs transfer vs MCMC."
function exact_small_n()
  cs = []
  grids = Dict(3 => [(32, 64), (40, 80)], 4 => [(16, 32), (20, 40)])
  for nn in (3, 4), p in REP_POINTS
    q = pick(p)
    for (nt, np) in grids[nn]
      push!(cs, mk(; tag = p.label, method = "brute", energy = "interacting", pairs = "all",
                   n = nn, ntheta = nt, nphi = np, q...))
      push!(cs, mk(; tag = p.label, method = "brute", energy = "Ising", pairs = "adjacent",
                   n = nn, ntheta = nt, nphi = np, q...))
    end
    for (nt, np) in REF_GRIDS
      push!(cs, mk(; tag = p.label, method = "transfer", n = nn, second = true,
                   ntheta = nt, nphi = np, q...))
    end
    append!(cs, reps(mk(; tag = p.label, energy = "interacting", pairs = "all", n = nn, q...), 10))
    append!(cs, reps(mk(; tag = p.label, energy = "Ising", pairs = "adjacent", n = nn, q...), 10))
    append!(cs, reps(mk(; tag = p.label, energy = "Ising", scheme = "combined", n = nn, q...), 10))
  end
  return cs
end

"Size of the detailed-balance error of the old combined move at n = 100."
function sampler_bias()
  cs = []
  for p in REP_POINTS
    q = pick(p)
    for (nt, np) in REF_GRIDS
      push!(cs, mk(; tag = p.label, method = "transfer", second = true, ntheta = nt, nphi = np, q...))
    end
    for sch in ["mixture", "combined"]
      append!(cs, reps(mk(; tag = p.label, scheme = sch, q...), 10))
    end
  end
  return cs
end

# --- paper figures and tables ---

"Fig. 2a: standard (SS) and umbrella (US) sampling, noninteracting, no hard core."
function fig2a_SS_US()
  cs = []
  for E0 in [0.0, 5.0], f in F_MARKERS, smp in ["SS", "US"]
    append!(cs, reps(mk(; tag = "fig2a", sampler = smp, energy = "noninteracting", hc = 0.0,
                        FA..., E0 = E0, Fz = f, SHORT..., stepout = 10_000), 25))
  end
  for E0 in [0.0, 5.0], f in F_LINE
    push!(cs, mk(; tag = "fig2a-exact", method = "transfer", energy = "noninteracting", hc = 0.0,
                 FA..., E0 = E0, Fz = f))
  end
  return cs
end

"Fig. 2b: symmetry-adapted (SA) sampling, noninteracting, no hard core, vs exact."
function fig2b_SA()
  cs = []
  for E0 in FIG2_E0, f in F_MARKERS
    append!(cs, reps(mk(; tag = "fig2b", energy = "noninteracting", hc = 0.0,
                        FA..., E0 = E0, Fz = f, SHORT..., stepout = 10_000), 25))
  end
  for E0 in FIG2_E0, f in F_LINE
    push!(cs, mk(; tag = "fig2b-exact", method = "transfer", energy = "noninteracting", hc = 0.0,
                 FA..., E0 = E0, Fz = f))
  end
  return cs
end

"Tables I-II: convergence of SS, US, SA (FA, nearest-neighbor + hard core), with exact references."
function tables_convergence()
  conds = [(label = "T1-1", E0 = 1.0, Fx = 0.0, Fz = 0.0, kT = 1.0),
           (label = "T1-2", E0 = 1.0, Fx = 0.0, Fz = 0.0, kT = 0.1),
           (label = "T1-3", E0 = 5.0, Fx = 0.0, Fz = 0.0, kT = 1.0),
           (label = "T2-1", E0 = 1.0, Fx = 0.0, Fz = 1.0, kT = 0.1),
           (label = "T2-2", E0 = 1.0, Fx = 1.0, Fz = 0.0, kT = 0.1),
           (label = "T2-3", E0 = 3.0, Fx = 3.0, Fz = 3.0, kT = 1.0)]
  cs = []
  for c in conds
    q = (FA..., E0 = c.E0, Fx = c.Fx, Fz = c.Fz, kT = c.kT)
    push!(cs, mk(; tag = c.label, method = "transfer", second = true, q...))
    for smp in ["SS", "US", "SA"]
      append!(cs, reps(mk(; tag = c.label, sampler = smp, q..., SHORT..., stepout = 1000), 25))
    end
  end
  return cs
end

"Fig. 3: force-stretch, FA and FD, force parallel (Fz) and orthogonal (Fx) to the field."
function fig3_electroelasticity()
  cs = []
  for (chain, E0s) in [(FA, FIG3_E0_FA), (FD, FIG3_E0_FD)], E0 in E0s
    tg = chain == FA ? "FA" : "FD"
    for f in F_MARKERS
      append!(cs, reps(mk(; tag = "$(tg)-par", chain..., E0 = E0, Fz = f, trajstepout = 25_000), 5))
      f > 0 && append!(cs, reps(mk(; tag = "$(tg)-perp", chain..., E0 = E0, Fx = f, trajstepout = 25_000), 5))
    end
    for f in F_LINE, en in ["Ising", "noninteracting"]
      push!(cs, mk(; tag = "$(tg)-par-line", method = "transfer", energy = en, chain..., E0 = E0, Fz = f))
      f > 0 && push!(cs, mk(; tag = "$(tg)-perp-line", method = "transfer", energy = en, chain..., E0 = E0, Fx = f))
    end
    for f in F_LINE   # freely jointed, no hard core: the old analytical lines
      push!(cs, mk(; tag = "$(tg)-par-FJC", method = "transfer", energy = "noninteracting", hc = 0.0,
                   chain..., E0 = E0, Fz = f))
    end
  end
  return cs
end

"Fig. 4: dielectric response vs dimensionless field E0*sqrt(chi/kT), chi in {1e-2, 1}."
function fig4_dielectric()
  cs = []
  for chi in FIG4_CHI, Et in FIG4_ETILDE, (tg, K1, K2) in [("FA", chi, 0.0), ("FD", 0.0, chi)]
    q = (K1 = K1, K2 = K2, E0 = Et/sqrt(chi))
    append!(cs, reps(mk(; tag = tg, q..., trajstepout = 25_000), 5))
    for en in ["Ising", "noninteracting"]
      push!(cs, mk(; tag = "$(tg)-line", method = "transfer", energy = en, q...))
    end
    push!(cs, mk(; tag = "$(tg)-FJC", method = "transfer", energy = "noninteracting", hc = 0.0, q...))
  end
  return cs
end

function orientation_map(tag, chis, chainfun)
  cs = []
  for (i, E0) in enumerate(MAP_E0), (j, chi) in enumerate(chis)
    q = (chainfun(chi)..., E0 = E0)
    push!(cs, mk(; tag = tag, method = "transfer", q...))
    if (i - 1) % MAP_MCMC_STRIDE == 0 && (j - 1) % MAP_MCMC_STRIDE == 0
      append!(cs, reps(mk(; tag = tag, q..., trajstepout = 25_000), 5))
    end
  end
  return cs
end

"Fig. 5: FA orientational order over (E0, chi_par): transfer on the full grid, MCMC on a subgrid."
fig5_FA_map() = orientation_map("FA", MAP_CHI_FA, chi -> (K1 = chi, K2 = 0.0))

"Fig. 6: FD orientational order over (E0, chi_perp): transfer on the full grid, MCMC on a subgrid."
fig6_FD_map() = orientation_map("FD", MAP_CHI_FD, chi -> (K1 = 0.0, K2 = chi))

"Orientational correlation length over the Fig. 5-6 maps (crossover characterization)."
function corr_length_maps()
  cs = []
  for E0 in MAP_E0
    for chi in MAP_CHI_FA
      push!(cs, mk(; tag = "FA", method = "transfer", corr = true, ntheta = 32, nphi = 64,
                   K1 = chi, K2 = 0.0, E0 = E0, n = 100))
    end
    for chi in MAP_CHI_FD
      push!(cs, mk(; tag = "FD", method = "transfer", corr = true, ntheta = 32, nphi = 64,
                   K1 = 0.0, K2 = chi, E0 = E0, n = 100))
    end
  end
  return cs
end

"Long-range interactions and excluded volume: n = 12 (2x2 design) and n = 100."
function long_range()
  cs = []
  for p in REP_POINTS
    q = pick(p)
    for (nt, np) in REF_GRIDS, nn in (12, 100)
      push!(cs, mk(; tag = p.label, method = "transfer", n = nn, ntheta = nt, nphi = np, q...))
    end
    append!(cs, reps(mk(; tag = "$(p.label)-NN-adj", n = 12, q...), 10))
    append!(cs, reps(mk(; tag = "$(p.label)-NN-all", pairs = "all", n = 12, q...), 10))
    append!(cs, reps(mk(; tag = "$(p.label)-full-all", energy = "interacting", pairs = "all", n = 12, q...), 10))
    append!(cs, reps(mk(; tag = "$(p.label)-NN-all", pairs = "all", n = 100, q..., trajstepout = 25_000), 5))
  end
  return cs
end

# ============================================================== registry ====
const STUDY_DESC = [
  "grid_convergence"       => "transfer: quadrature-grid convergence at the hardest points",
  "hardcore_sensitivity"   => "transfer: maps, Fig. 3 and Fig. 4 curves for hard core d = 0.1 ... 0.5",
  "exact_small_n"          => "n = 3, 4: brute (full and NN) vs transfer vs MCMC",
  "sampler_bias"           => "n = 100: old combined move vs mixture move vs transfer",
  "fig2a_SS_US"            => "Fig. 2a: SS and US, noninteracting, vs exact",
  "fig2b_SA"               => "Fig. 2b: SA, noninteracting, vs exact",
  "tables_convergence"     => "Tables I-II: SS/US/SA convergence with exact references",
  "fig3_electroelasticity" => "Fig. 3: force-stretch, FA/FD, parallel/orthogonal force",
  "fig4_dielectric"        => "Fig. 4: dielectric response vs E0 sqrt(chi/kT)",
  "fig5_FA_map"            => "Fig. 5: FA orientational order map (transfer + MCMC subgrid)",
  "fig6_FD_map"            => "Fig. 6: FD orientational order map (transfer + MCMC subgrid)",
  "corr_length_maps"       => "transfer: orientational correlation length over the maps",
  "long_range"             => "n = 12: NN vs NN + self-avoidance vs full long-range; n = 100 self-avoiding",
]
const STUDY_ORDER = first.(STUDY_DESC)
const STUDIES = Dict(name => getfield(Main, Symbol(name)) for name in STUDY_ORDER)
