# AMDE — Autonomous Multifunctional Materials Discovery & Optimization Engine

Mission (master prompt): discover an earth-abundant, chemically plausible,
thermodynamically/dynamically stable compound with a **4–6 eV fundamental band gap**
plus strong dielectric (high ε, high breakdown), optical (high n, low loss),
transport (dopability/effective masses) and thermal (high lattice κ) performance —
as a constrained multi-objective (Pareto) problem, with honest trade-offs.

## Layout

- `../D-state/amde/` — engine package (private harness repo):
  - `space.py` — element set (B C N O Al Mg Ca Na Si P S Ti Fe Zn), oxidation-state
    role assignment, prototype templates (rocksalt, zincblende, wurtzite, corundum,
    rutile, quartz, hBN-layer, diboride, perovskite, spinel), charge-neutral
    substitution enumeration with radius-ratio filters, dedup, candidate IDs
  - `backends.py` — calculator abstraction: `MACEBackend` (MLFF; never used for
    electronic structure) and `PySCFPBCBackend` (periodic PBE via pyscf.pbc;
    EXTRAPOLATED gaps, shortlist only)
  - `refs.py` — NIST-JANAF element reference energies; matbench measured datasets
    (expt gap, refractive index) as kNN surrogates with neighbor-list provenance
  - `evaluators.py` — stability (formation energy, hull vs local reference set,
    Lindemann MD screen) + 5 property evaluators, each returning
    (value, uncertainty, provenance, MEASURED/SURROGATE/EXTRAPOLATED)
  - `pareto.py` — non-dominated sorting with hard gap-window constraint (no
    equal-weight sums)
  - `memory.py` — SQLite scientific memory (candidates / calculations / properties
    with provenance; deviation from prompt §10 PostgreSQL documented)
  - `loop.py` — staged campaign: L1 generate → L2 MLFF relax → L3 hull+dynstab →
    L4 surrogates → Pareto → report
  - `benchmarks.py` — Step 6 benchmark reproduction (AlN, hBN, cBN, Al2O3, MgO, SiO2)
    MLFF vs experimental formation enthalpies
- `reports/` (in D-state, mirrored here):
  - `amde_audit.md` — architecture/capability audit (Steps 1–4)
  - `amde_benchmarks.{md,json}` — benchmark MAE vs experiment
  - `amde_campaign.{md,json}` — initial campaign: stats, rejection reasons, Pareto front
- `kaggle/` in D-state — T4 kernel for Level 3/4 on the shortlist:
  MACE-medium relax + pyscf-pbc PBE gap + phonopy RTA κ at 300 K

## Grounding rules (unchanged)

No hallucinated numbers: MLFF energies tagged `mlff:mace_mp-<model>`; PBE gaps tagged
`dft:pyscf-pbc:PBE:EXTRAPOLATED` (HSE/GW pending on Kaggle); surrogates tagged
`surrogate:matbench_<name>:kNN-k5` with the actual neighbor compounds listed;
element refs tagged `nist-janaf`. Cost gate bans Au/Ag/Pt/Pd/Ir/Rh/Ru/Os, Hg/Cd/Pb/
Tl/Be/As, lanthanides, actinides — the exploration set avoids all of them by construction.

## Status

- [x] Step 1–2 audit (`reports/amde_audit.md`)
- [ ] Step 6 benchmark reproduction (running)
- [ ] Step 5–9 pipeline implementation (done in code, campaign running)
- [ ] Step 10 initial campaign report
- [ ] Shortlist DFT/phonons on Kaggle T4
