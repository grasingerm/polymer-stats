# Regenerating the results (PRE revision)

## Files

| file | role |
|---|---|
| `studies.jl` | every figure, table and check, as named lists of cases; all grids, the hard-core size `D_HC`, replica counts and run lengths are constants at the top |
| `run_studies.jl` | runs studies; skips finished cases; restartable |
| `scripts/aggregate_results.jl` | `raw.csv` (one row per run) and `summary.csv` (replica mean and SEM per parameter set) |
| `scripts/analyze_convergence.jl` | Tables I-II from `tables_convergence`, against both the replica mean and the exact value |
| `inc/quadrature.jl` | transfer matrix (any n, nearest-neighbor) and brute quadrature (n <= 4, any energy) |
| `quadrature_eap_chain.jl` | command-line front end to `inc/quadrature.jl`; `--self-test` checks it against `EAPChain` |
| `inc/hardcore.jl` | hard-core wrapper for any `Energy`, plus a self-avoiding random start |
| `mcmc_clustering_eap_chain.jl` | patched driver (mixture move, hard core, frozen production adaptation, `--traj-stepout`) |
| `trajectory_diagnostics.jl` | neglected long-range energy in nearest-neighbor trajectories |

New Julia dependency: `FastGaussQuadrature`.

## Model change

All interacting runs use a hard core: monomer midpoints may not come closer than
`d = D_HC * b`. For the nearest-neighbor model only adjacent pairs matter, and
the rule is the same as a maximum bond angle `psi_max = 2 acos(d/b)` (145 deg
for d = 0.3). Without it the partition function diverges for both FA and FD
chains. The noninteracting runs in Fig. 2 have no hard core, so that they
compare against the exact freely jointed solution.

### Choosing d

`d` sets how deep the FD wall attraction gets, roughly chi^2 E0^2 / (4 pi d^3),
so FD collapse thresholds scale with it; `hardcore_sensitivity` shows how much.
It also bounds the mutual-induction parameter chi / (4 pi r^3) that controls
the non-self-consistent dipole approximation (Reviewer 1, Major 1). At contact
that is chi / (4 pi d^3): 2.9 for chi = 1, d = 0.3, and 0.64 for chi = 1, d = 0.5.
Two point polarizabilities in line along the field reach the polarization
catastrophe at r^3 = chi / (2 pi). Choose d so that chi / (4 pi d^3) is well
below 1 over the chi range you make claims about, or state where it is not.
`trajectory_diagnostics.jl` reports the distribution of this parameter in any run.

## Where each method applies

* **transfer**: nearest-neighbor or noninteracting energy, adjacent hard core,
  force in any direction, bending, any n. Exact up to the sphere quadrature
  (check `grid_convergence`). It is the reference for every n = 100 result.
  FA and noninteracting cases converge to ~1e-5. FD cases with strong
  attraction at the hard-core wall converge slowly: about 0.005 in psi/pi and
  0.003 in S at 48x96. The validation studies therefore compute references on
  three grids, and the spread is the reference uncertainty.
  It cannot handle interactions between non-adjacent monomers (long-range
  dipoles, self-avoidance), because those break the chain's Markov structure.
* **brute**: any energy and hard-core rule, n <= 4.
* **mcmc**: everything, including the full long-range energy and full
  self-avoidance, which nothing else here can treat at n > 4. This is the
  case for the method.

## Order of operations

```
julia -t auto run_studies.jl --list
julia -t auto run_studies.jl --dry-run all            # case counts and core-hour estimates

# 1. cheap, deterministic: decide d and the grid before any long MCMC
julia -t auto run_studies.jl grid_convergence hardcore_sensitivity
julia scripts/aggregate_results.jl results/grid_convergence results/hardcore_sensitivity

# 2. sampler checks
julia -t auto run_studies.jl --jobs 32 exact_small_n sampler_bias

# 3. paper
julia -t auto run_studies.jl --jobs 32 fig2b_SA tables_convergence fig3_electroelasticity \
      fig4_dielectric fig5_FA_map fig6_FD_map corr_length_maps long_range
julia scripts/analyze_convergence.jl results/tables_convergence
```

`fig2a_SS_US` does not use cluster moves, so the move-scheme fix does not
affect it; rerun it only if you want everything regenerated together.

To run only the fast part of a study, use `--methods transfer` (or `brute`, `mcmc`).
If you change run lengths or a grid in `studies.jl`, use a new `--outroot`:
case ids encode parameters, not run lengths, so old outputs would be treated as done.

## Plotting

`summary.csv` has one row per parameter set. Filter on `method`
(`mcmc` markers, `transfer` lines), `energy` (`Ising`, `noninteracting`),
`hc`, `tag` and the parameters, then plot `<column>_mean` with `<column>_sem`
as error bars. Derived columns: `S` (Hermans), `lam1`, `lam3`, `lam_rms`,
`Etilde`, `pnorm`, `psi_pi`, `xi` (correlation length, `corr_length_maps`).

Example (Fig. 3a): `tag in {FA-par, FA-par-line}`, x = `Fz`, y = `lam3_mean`,
one series per `E0`; markers from `method = mcmc, energy = Ising`, lines
from `method = transfer` with `energy = Ising` (interacting) and
`energy = noninteracting` (same hard core, which isolates the dipole-dipole effect).
