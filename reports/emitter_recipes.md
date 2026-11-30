# 300 K emitter recipe cards (what each option buys)

Q=1e+07, V=0.5*(lambda/n)^3; blockade needs g/kappa>=3 and g>gamma.

## #1 diamond — NV- (in 12C-enriched diamond)
- **create**: CVD 12C diamond with N; electron irradiate 2 MeV ~1e17 e/cm2; anneal 800-1000 C vacuum 2 h
- **surface**: ALD Al2O3 ~5-10 nm or HfO2; H-termination; avoid O-termination near defect
- **place**: deterministic nanodiamond transfer into SiN/diamond L3 cavity, or shallow implant 5-10 nm + anneal
- **payoff**: g/2pi=11227.4 MHz, kappa/2pi=47.06 MHz, g/kappa=238.6, g/gamma=11.23, blockade=True, est gate ~0.1 ns
- **gives**: spin memory T1 ~ ms at 300 K (maps to surface-code memory row); optical gamma ~ GHz limits gate rate
- provenance: physics-calc from seed mu/gamma (verify vs mined refs)

## #2 diamond — SiV- / SnV- / GeV- (group-IV)
- **create**: CVD diamond with Si/Sn/Ge dopant; no irradiation needed (metal-vacancy forms in situ); anneal 1000-1200 C
- **surface**: ALD Al2O3/HfO2 low-loss coating; O-termination typical
- **place**: in-situ in diamond photonic crystal cavity (best g)
- **payoff**: g/2pi=6219.8 MHz, kappa/2pi=40.62 MHz, g/kappa=153.1, g/gamma=2.07, blockade=True, est gate ~0.2 ns
- **gives**: largest demonstrated g in cavities (strong coupling already shown); optical-first qubit, weaker spin memory
- provenance: physics-calc from seed mu/gamma (verify vs mined refs)

## #3 SiC (4H) — V_Si (silicon vacancy)
- **create**: electron irradiate 2 MeV ~1e16-1e17 e/cm2; anneal 1400-1600 C inert gas
- **surface**: SiO2 native / ALD Al2O3; SiC surface more benign than diamond
- **place**: SiC photonic crystal or microring (telecom-adjacent ~738 nm / divac ~1100 nm)
- **payoff**: g/2pi=6761.1 MHz, kappa/2pi=40.62 MHz, g/kappa=166.4, g/gamma=3.38, blockade=True, est gate ~0.1 ns
- **gives**: long spin coherence + telecom option; g smaller but g/kappa still >> 3 at Q=1e7
- provenance: physics-calc from seed mu/gamma (verify vs mined refs)

## Verified refs by query

### nitrogen vacancy diamond creation electron irradiation annealing 800 1200 C vacuum recipe dose
- Reconstruction of interactions in the ProtoDUNE-SP detector with Pandora (2022) [crossref:10.1140/epjc/s10052-023-11733-2] None
- The Physics of the B Factories (2014) [crossref:10.1140/epjc/s10052-014-3026-9] None
- Observation of the $T_{c\bar{c}1}(4430)^-$ state in $B^0\to D^{*-}D^0K^+$ decays (2026) [arxiv (unverified)] None
- Stringent limits on $C\!PT$- and Lorentz-invariance violation from $B_s^0$ meson decays (2026) [arxiv (unverified)] None
- Measurement of $Ξ_{c}^{+}$ production in $p$Pb collisions at $\sqrt{s_{NN}}=8.16$ TeV at LHCb (2023) [arxiv (unverified)] None
### shallow NV center near diamond surface nanobeam 300 K linewidth quenching
- Measurement of the CKM angle $γ$ in $B^{\pm} \rightarrow D(\rightarrow K^{0}_{\rm S} h^{\prime+}h^{\ (2026) [arxiv (unverified)] None
- Measurement of $K_S^0$ and $K^{*0}$ in $p$$+$$p$, $d$$+$Au, and Cu$+$Cu collisions at $\sqrt{s_{_{NN (2014) [crossref:10.1103/PhysRevC.90.054905] None
- Measurement of decay-time dependent $CP$ violation in $B^0 \rightarrow K^0_S K^0_S K^0_S$ using 2019 (2022) [arxiv (unverified)] None
- Measurement of the branching fractions and $CP$ asymmetries of $B^+ \rightarrow π^+ π^0$ and $B^+ \r (2022) [arxiv (unverified)] None
- Measurement of the branching fraction for the decay $B \to K^{\ast}(892)\ell^+\ell^-$ at Belle II (2022) [arxiv (unverified)] None
### SnV center diamond room temperature linewidth 300 K cavity strong coupling
- Measurement of the CKM angle $γ$ in $B^{\pm} \rightarrow D(\rightarrow K^{0}_{\rm S} h^{\prime+}h^{\ (2026) [arxiv (unverified)] None
- Measurement of $K_S^0$ and $K^{*0}$ in $p$$+$$p$, $d$$+$Au, and Cu$+$Cu collisions at $\sqrt{s_{_{NN (2014) [crossref:10.1103/PhysRevC.90.054905] None
- Measurement of decay-time dependent $CP$ violation in $B^0 \rightarrow K^0_S K^0_S K^0_S$ using 2019 (2022) [arxiv (unverified)] None
- Measurement of the branching fractions and $CP$ asymmetries of $B^+ \rightarrow π^+ π^0$ and $B^+ \r (2022) [arxiv (unverified)] None
- Measurements of the branching fractions for $B \to K^{*}γ$ decays at Belle II (2021) [arxiv (unverified)] None
### GeV center diamond nanocavity room temperature ZPL linewidth
- Optical diode effect in the room-temperature multiferroic BiFeO$_3 (2015) [crossref:10.1103/PhysRevLett.115.127203] None
- Hybrid nanocavities for resonant enhancement of color center emission in diamond (2011) [crossref:10.1103/PhysRevX.1.011007] None
- Hunting for Room Temperature Superconductors (2025) [crossref:10.59717/j.xinn-mater.2024.100119] None
- Charge-Carrier Mobility in Diamond: Review, Data Compilation, and Modelling for Detector Simulations (2026) [arxiv (unverified)] None
- Diamond nano-pyramids with narrow linewidth SiV centers for quantum technologies (2018) [arxiv (unverified)] None
### SiV center 300 K linewidth phonon broadening excited state lifetime
- Measurement of the CKM angle $γ$ in $B^{\pm} \rightarrow D(\rightarrow K^{0}_{\rm S} h^{\prime+}h^{\ (2026) [arxiv (unverified)] None
- Measurement of $K_S^0$ and $K^{*0}$ in $p$$+$$p$, $d$$+$Au, and Cu$+$Cu collisions at $\sqrt{s_{_{NN (2014) [crossref:10.1103/PhysRevC.90.054905] None
- Measurement of decay-time dependent $CP$ violation in $B^0 \rightarrow K^0_S K^0_S K^0_S$ using 2019 (2022) [arxiv (unverified)] None
- Measurement of the branching fractions and $CP$ asymmetries of $B^+ \rightarrow π^+ π^0$ and $B^+ \r (2022) [arxiv (unverified)] None
- Measurement of the branching fractions of $B\toη' K$ decays using 2019/2020 Belle II data (2021) [arxiv (unverified)] None
### silicon vacancy SiC creation irradiation annealing recipe 1400 1600 C
- Reconstruction of interactions in the ProtoDUNE-SP detector with Pandora (2022) [crossref:10.1140/epjc/s10052-023-11733-2] None
- The Physics of the B Factories (2014) [crossref:10.1140/epjc/s10052-014-3026-9] None
- Observation of the $T_{c\bar{c}1}(4430)^-$ state in $B^0\to D^{*-}D^0K^+$ decays (2026) [arxiv (unverified)] None
- Stringent limits on $C\!PT$- and Lorentz-invariance violation from $B_s^0$ meson decays (2026) [arxiv (unverified)] None
- Measurement of $Ξ_{c}^{+}$ production in $p$Pb collisions at $\sqrt{s_{NN}}=8.16$ TeV at LHCb (2023) [arxiv (unverified)] None
### V_Si SiC microring cavity room temperature single photon g2
- Photon pair generation in a lossy microring resonator. I. Theory (2017) [crossref:10.1103/PhysRevA.96.033847] None
- Optical diode effect in the room-temperature multiferroic BiFeO$_3 (2015) [crossref:10.1103/PhysRevLett.115.127203] None
- Single-photon generation at room temperature using molecular optomechanics in a hybrid photonic-plas (2023) [arxiv (unverified)] None
- Hunting for Room Temperature Superconductors (2025) [arxiv (unverified)] None
- Point defects in SiC as a promising basis for single-defect, single-photon spectroscopy with room te (2013) [arxiv (unverified)] None
### Al2O3 ALD atomic layer deposition coating NV center spectral diffusion suppression
- Atomic layer deposition of high-k oxides on graphene (2011) [arxiv (unverified)] None
- Surface coating with oxide layers to enhance the spin properties of shallow NV centers in diamond (2019) [arxiv (unverified)] None
- Probing the Nucleation of Al2O3 in Atomic Layer Deposition on Aluminum for Ultrathin Tunneling Barri (2013) [crossref:10.1109/TASC.2013.2247452] None
- Protective coatings for front surface silver mirrors by atomic layer deposition (2019) [arxiv (unverified)] None
- Tunnel spin injection into graphene using Al2O3 barrier grown by atomic layer deposition on function (2011) [arxiv (unverified)] None
### HfO2 ALD hBN single photon emitter spectral diffusion room temperature
- Room-temperature giant Stark effect of single photon emitter in van der Waals material (2019) [crossref:10.1021/acs.nanolett.9b02640] None
- Optical diode effect in the room-temperature multiferroic BiFeO$_3 (2015) [crossref:10.1103/PhysRevLett.115.127203] None
- Room-temperature strong coupling in a single photon emitter-dielectric metasurface system (2022) [arxiv (unverified)] None
- Characterization of single photon sources for radiometry applications at room temperature (2020) [arxiv (unverified)] None
- Hunting for Room Temperature Superconductors (2025) [arxiv (unverified)] None
### photon blockade g2 0 less than 0.5 room temperature 300 K cavity demonstration
- Measurement of the CKM angle $γ$ in $B^{\pm} \rightarrow D(\rightarrow K^{0}_{\rm S} h^{\prime+}h^{\ (2026) [arxiv (unverified)] None
- Measurement of $K_S^0$ and $K^{*0}$ in $p$$+$$p$, $d$$+$Au, and Cu$+$Cu collisions at $\sqrt{s_{_{NN (2014) [crossref:10.1103/PhysRevC.90.054905] None
- Measurement of the branching fractions and $CP$ asymmetries of $B^+ \rightarrow π^+ π^0$ and $B^+ \r (2022) [arxiv (unverified)] None
- Measurement of decay-time dependent $CP$ violation in $B^0 \rightarrow K^0_S K^0_S K^0_S$ using 2019 (2022) [arxiv (unverified)] None
- First search for direct $CP$-violating asymmetry in $B^0 \to K^0 π^0$ decays at Belle II (2021) [arxiv (unverified)] None
### SiN L3 photonic crystal cavity Q 1e7 design 300 K
- Measurement of the CKM angle $γ$ in $B^{\pm} \rightarrow D(\rightarrow K^{0}_{\rm S} h^{\prime+}h^{\ (2026) [arxiv (unverified)] None
- First Measurement of the $D_s^+\rightarrow K^0μ^+ν_μ$ Decay (2025) [crossref:10.1103/bk2n-lgps] None
- Precise measurement of the form factors in $D^0\rightarrow K^*(892)^-μ^+ν_μ$ and test of lepton univ (2025) [crossref:10.1103/zfxr-dlzg] None
- First Measurement of the $D_s^+\rightarrow K^{*}(892)^0μ^+ν_μ$ Decay, Study of Dynamics and Test of  (2026) [arxiv (unverified)] None
- Precise measurement of the form factors in $D^0\rightarrow K^*(892)^-\ell^+ν_{\ell}$ and observation (2026) [arxiv (unverified)] None
### surface quenching emitter 100 nm nanocavity surface hBN spacer mitigation
- Incomplete melting of the Si(100) surface from molecular-dynamics simulations using the Effective-Me (1996) [arxiv (unverified)] None
- Applicability of the Broken-Bond Rule to the Surface Energy of the fcc Metals (2001) [crossref:10.1016/S0039-6028(02)01547-9] None
- Surface States and Resonances in Field Emission from Low Index Facets of Clean Tungsten (2001) [crossref:10.1016/S0079-6816(01)00032-6] None
- Ewald methods for polarizable surfaces with application to hydroxylation and hydrogen bonding on the (1997) [arxiv (unverified)] None
- Dynamical Casimir-Polder atom-surface interaction (2011) [arxiv (unverified)] None
### nanodiamond transfer photonic crystal cavity site placement deterministic
- Microwave-to-optical conversion with a gallium phosphide photonic crystal cavity (2021) [crossref:10.1038/s41467-022-28670-5] None
- Enhancement of the Zero Phonon Line emission from a Single NV-Center in a Nanodiamond via Coupling t (2010) [crossref:10.1063/1.3499300] None
- Crystal Growth of a New 8H Perovskite Sr8Os6.3O24 Exhibiting High TC Ferromagnetism (2021) [arxiv (unverified)] None
- Deterministic integrated tuning of multi-cavity resonances and phase for slow-light in coupled photo (2010) [arxiv (unverified)] None
- Deterministic coupling of delta-doped NV centers to a nanobeam photonic crystal cavity (2014) [arxiv (unverified)] None
### isotopically purified 12C diamond CVD growth T2 spin coherence
- Long coherence time of spin qubits in $^{12}$C enriched polycrystalline CVD diamond (2012) [crossref:10.1063/1.4731778] None
- Three-dimensional localization of spins in diamond using 12C implantation (2014) [crossref:10.1063/1.4890613] None
- Spin-Cooling of the Motion of a Trapped Diamond (2019) [crossref:10.1038/s41586-020-2133-z] None
- Ten-Second Electron-Spin Coherence in Isotopically Engineered Diamond (2026) [arxiv (unverified)] None
- High harmonic generation from bulk diamond driven by intense femtosecond laser pulse (2016) [arxiv (unverified)] None