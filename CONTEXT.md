# Project context (excerpt of docs/hybrid-optical-lattice-quantum-computer.md)

Hybrid optical-lattice quantum computer, concept v0.1: a 2D photonic-crystal
cavity array where each cavity holds one quantum emitter ("synthetic atom").
Qubits = dressed emitter-photon polaritons; on-site anharmonicity gives photon
blockade (entangling gate); erasure-biased surface code on top.

- 300 K operation mandatory (no cryostat). Optical band 100–500 THz has zero
  ambient thermal noise at 300 K (n ~ 1e-25..1e-40), so the optical transition is
  the protected channel.
- Targets: Q 1e7–1e8 (κ/2π ≈ 4–40 MHz), V ~ 0.5(λ/n)³, wavelengths 700–1600 nm,
  SiN or diamond photonic crystals. Sim (sim/) verified: blockade g2(0) < 0.5
  needs g/κ ≳ 3.
- Decisive constraint: strong coupling/blockade needs g > κ AND g > γ, where γ is
  the 300 K emitter linewidth (phonon-broadened for solid-state emitters).

## Noise budget rows (concept level, from the doc)

| channel | per-round contribution |
|---|---|
| thermal @ optical, RF/EMI/1/f/vibration/magnetic | ~0 |
| cavity loss κ·t_round | erasure 0.5–4 % (dominant, heralded) |
| blockade gate error (κ/g, γ/g) | Pauli ~1e-4–1e-3 |
| emitter decay / trap scattering | 1e-7–1e-5 |
| cavity drift + laser phase noise | ~1e-4 (budgeted) |
| memory/round | hyperfine T1~hours → 1e-5; spin T1 ~ ms @RT → 1e-4 (both ≪ erasure) |

Verdict in doc: emitter choice is an engineering trade (fidelity/memory vs
scale/simplicity); the single number to validate first for a defect emitter is
**g vs the 300 K phonon linewidth** — which is exactly what this study measured.
