# Research prompt: room-temperature emitter host for a cavity-QED "synthetic atom" lattice

Hand this to an agent with web/arXiv/literature tools. Goal: pick the solid-state
emitter that should sit in each photonic-crystal cavity of our lattice design.

## Context (the project)

We are designing a room-temperature (300 K, NO cryogenics) quantum lattice:
a 2D photonic-crystal cavity array (Q target 1e7-1e8, kappa/2pi ~ 4-40 MHz) where
each cavity contains one quantum emitter ("synthetic atom"). Qubits are
dressed emitter-photon polaritons; the on-site anharmonicity gives photon
blockade (the entangling gate); an erasure-biased surface code runs on top.
Full spec: `docs/hybrid-optical-lattice-quantum-computer.md`. Simulation code:
`sim/` (blockade g2(0) vs g/kappa already verified).

Everything must work at 300 K. Operating wavelength near atomic lines
780-852 nm if atom-based, or near the emitter's zero-phonon line if solid-state.

## The decisive physics constraint

Strong coupling / blockade needs **g > kappa and g > gamma**, where:
- g = emitter-cavity coupling (depends on emitter dipole moment and cavity mode volume V ~ (lambda/n)^3),
- gamma = emitter linewidth at 300 K (phonon-broadened for solid-state emitters — THIS is the hard part),
- kappa = cavity loss.

Our sim shows blockade needs g/kappa ≳ 3 for g2(0) < 0.5. So the key question
per candidate: **what g/gamma is achievable at 300 K in a realistic small-V cavity?**

## Candidate hosts to compare

1. **hBN vacancy emitters** (V_B- and others) — 2D, transferable onto cavities.
2. **Diamond NV / SiV / GeV / SnV centers** — mature; NV works at 300 K with ms spin T1.
3. **SiC divacancies / V_Si** — mature, telecom-adjacent wavelengths.
4. **TMDC monolayers (WSe2, MoS2) with chalcogen vacancies** — novel; emitters sit ON the cavity surface by construction.
5. **Perovskite nanocrystals (CsPbBr3 etc.)** — very bright at 300 K, broad lines.
6. **Colloidal QDs / other 2D hosts** — if literature supports it.

## Specific questions to answer (with numbers from literature where possible)

1. For each candidate: typical linewidth gamma/2pi at 300 K (ZPL vs phonon sideband), dipole moment, quantum efficiency, and best reported g in a nanophotonic cavity (photonic crystal / microring). Compute implied g/gamma and g/kappa for V ~ 0.5 (lambda/n)^3, Q = 1e7.
2. **Isotope engineering**: how much does 12C enrichment (diamond) or 15N enrichment (hBN) reduce nuclear-spin dephasing at 300 K? Quantify T2 improvements from papers.
3. **Charge-state stability / blinking / spectral diffusion at 300 K**: which emitters are stable, and what surface chemistry (termination, ALD coatings like Al2O3/HfO2, gate electrodes) stabilizes them? This is the chemistry core: what surface/anneal chemistry suppresses spectral diffusion?
4. **Defect creation chemistry**: irradiation + annealing recipes (dose, temperature, atmosphere) that create the desired vacancy in each host at controllable density.
5. **Integration**: can the emitter be within ~100 nm of a SiN/diamond photonic crystal cavity surface at 300 K without being quenched (surface quenching is the big risk for 2D/dipole emitters)? What mitigations exist (thin hBN spacer, low-loss coatings)?
6. Any **cavity-coupled single-photon nonlinearity / photon blockade demonstrated at 300 K** for any candidate? (g2(0) < 0.5 at 300 K is the gold standard — cite if it exists.)

## Deliverables

- A comparison table: candidate x (gamma at 300 K, dipole, g achievable, g/gamma, g/kappa @ Q=1e7, charge stability, integration difficulty, key refs).
- A recommendation: which host + which defect + which surface chemistry, and why, mapped to our noise budget rows (emitter decay gamma, spectral diffusion, memory T1/T2 via electron/nuclear spin).
- The 5-10 most important papers (with the specific numbers used).
- Open risks and what a 3-9-site prototype would measure first for the recommended host.

## Constraints to respect

- 300 K operation is mandatory (the whole point is no cryostat).
- Prefer candidates with demonstrated or credible path to g > gamma at 300 K.
- Assume SiN or diamond photonic crystals, Q up to ~1e7-1e8, wavelengths 700-1600 nm.
- Note explicitly where numbers are extrapolated vs measured.
