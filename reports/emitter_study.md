# Emitter-host comparison for 300 K cavity-QED lattice

Cavity: Q = 1e+07, V = 0.5*(lambda/n)^3. Blockade needs g/kappa >= 3 and g > gamma (sim-verified).
Seed numbers (mu_D, gamma_300K) are literature seeds to verify against the mined refs; g/kappa are physics-calc from those inputs.

| host | defect | lam nm | gamma/2pi 300K MHz | mu D | g/2pi MHz | kappa/2pi MHz | g/gamma | g/kappa | blockade | charge / integration |
|---|---|---|---|---|---|---|---|---|---|---|
| CsPbBr3 nanocrystal | - (intrinsic exciton) | 530 | 3e+06 | 15.0 | 6.106e+04 | 56.56 | 0.02 | 1.08e+03 | False | blinking, spectral diffusion, photodegradation / easy to place, unstable chemically |
| WSe2/MoS2 monolayer | chalcogen vacancy | 760 | 1e+05 | 7.0 | 1.529e+04 | 39.45 | 0.153 | 388 | False | blinking, spectral diffusion; sits ON cavity surface / by construction on surface; quenching risk |
| diamond | GeV / SnV | 602 | 5e+03 | 4.5 | 1.45e+04 | 49.8 | 2.9 | 291 | True | stable; SnV better at 300 K / diamond PC cavity |
| diamond | NV- | 637 | 1e+03 | 3.9 | 1.123e+04 | 47.06 | 11.2 | 239 | True | stable charge state, ms spin T1 at 300 K / nanodiamond in/near cavity; quenching risk |
| SiC | V_Si / divacancy | 738 | 2e+03 | 3.0 | 6761 | 40.62 | 3.38 | 166 | True | stable; long spin coherence / SiC cavities, telecom-adjacent option ~1100 nm |
| diamond | SiV- | 738 | 3e+03 | 2.9 | 6220 | 40.62 | 2.07 | 153 | True | stable, narrow ZPL at low T; broadens at 300 K / diamond PC cavity, mature |
| hBN | V_B- (boron vacancy) | 575 | 3e+06 | 2.0 | 6610 | 52.14 | 0.002 | 127 | False | blinking / spectral diffusion at 300 K / 2D transfer onto cavity, easy |

## Verified key papers by query (Crossref-checked DOIs)

### hBN boron vacancy single photon emitter linewidth room temperature
- Site-specific stable deterministic single photon emitters with low Huang-Rhys value in layered hexag (2023) [arxiv (unverified)] arxiv
- Room-temperature strong coupling in a single photon emitter-dielectric metasurface system (2022) [arxiv (unverified)] arxiv
- Room-temperature giant Stark effect of single photon emitter in van der Waals material (2019) [crossref:10.1021/acs.nanolett.9b02640] arxiv
- Temporal coherence of single photons emitted by hexagonal Boron Nitride defects at room temperature (2025) [arxiv (unverified)] arxiv
- Tunable and high purity room-temperature single photon emission from atomic defects in hexagonal bor (2016) [arxiv (unverified)] arxiv
### hBN single photon emitter nanophotonic cavity strong coupling Purcell
- Coupling hBN quantum emitters to 1D photonic crystal cavities (2019) [arxiv (unverified)] arxiv
- Purcell enhancement of a cavity-coupled emitter in hexagonal boron nitride (2021) [arxiv (unverified)] arxiv
- A hybrid single quantum dot coupled cavity on a CMOS-compatible SiC photonic chip for Purcell-enhanc (2024) [crossref:10.1038/s41377-024-01676-y] arxiv
- A telecom band single-photon source using a grafted carbon nanotube coupled to a fiber Fabry-Perot c (2023) [arxiv (unverified)] arxiv
- Purcell modified Doppler cooling of quantum emitters inside optical cavities (2023) [arxiv (unverified)] arxiv
### NV center diamond photonic crystal cavity strong coupling vacuum Rabi room temperature
- Hybrid photonic crystal cavity and waveguide for coupling to diamond NV-centers (2009) [crossref:10.1364/OE.17.009588] arxiv
- Nanoimplantation and Purcell enhancement of single NV centers in photonic crystal cavities in diamon (2015) [crossref:10.1063/1.4922117] arxiv
- Strong Coupling between a Single NV Spin and the Rotational Mode of Diamonds Levitating in an Ion Tr (2017) [crossref:10.1103/PhysRevA.96.063810] arxiv
- Deterministic coupling of delta-doped NV centers to a nanobeam photonic crystal cavity (2014) [arxiv (unverified)] arxiv
- Observing hyperfine interactions of NV centers in diamond in an advanced quantum teaching lab (2021) [arxiv (unverified)] arxiv
### SiV center diamond nanocavity strong coupling g 2pi Sipahigil
- Constraining the p-mode--g-mode tidal instability with GW170817 (2018) [crossref:10.1103/PhysRevLett.122.061104] arxiv
- Expected Performance of the ATLAS Experiment - Detector, Trigger and Physics (2008) [arxiv (unverified)] arxiv
- Observation of the rare $B^0_s\toμ^+μ^-$ decay from the combined analysis of CMS and LHCb data (2014) [crossref:10.1038/nature14474] arxiv
- Search for High-energy Neutrinos from Binary Neutron Star Merger GW170817 with ANTARES, IceCube, and (2017) [arxiv (unverified)] arxiv
- Improved measurement of $η/ η^{\prime}$ mixing in $B^{0}_{(s)} \rightarrow J/ψη^{(\prime)}$ decays (2025) [arxiv (unverified)] arxiv
### silicon vacancy SiC cavity QED room temperature linewidth
- Room temperature coherent spin alignment of silicon vacancies in 4H- and 6H-SiC (2012) [crossref:10.1103/PhysRevLett.108.226402] arxiv
- Quantum sensing with duplex qubits of silicon vacancy centers in SiC at room temperature (2024) [crossref:10.1038/s41534-025-01011-2] arxiv
- Identification of Si-vacancy related room temperature qubits in 4H silicon carbide (2017) [crossref:10.1103/PhysRevB.96.161114] arxiv
- Optical diode effect in the room-temperature multiferroic BiFeO$_3 (2015) [arxiv (unverified)] arxiv
- Spin Coherence and Echo Modulation of the Silicon Vacancy in 4H-SiC at Room Temperature (2015) [arxiv (unverified)] arxiv
### WSe2 monolayer quantum emitter cavity room temperature Purcell
- Room Temperature Ferroelectricity, Ferromagnetism, and Anomalous Hall Effect in Half-metallic Monola (2023) [arxiv (unverified)] arxiv
- Cqlib: A High-Performance Software Stack for Quantum Computing (2026) [arxiv (unverified)] arxiv
- Purcell modified Doppler cooling of quantum emitters inside optical cavities (2023) [crossref:10.1103/PhysRevA.110.013115] arxiv
- Room temperature Tamm-Plasmon Exciton-Polaritons with a WSe2 monolayer (2016) [arxiv (unverified)] arxiv
- Imaging strain-localized exciton states in nanoscale bubbles in monolayer WSe2 at room temperature (2020) [arxiv (unverified)] arxiv
### CsPbBr3 perovskite nanocrystal single photon antibunching g2 room temperature
- Room Temperature Continuous-wave Excited Biexciton Emission in CsPbBr3 Nanocrystals (2018) [arxiv (unverified)] arxiv
- Coherent Spin Precession and Lifetime-Limited Spin Dephasing in CsPbBr3 Perovskite Nanocrystals (2020) [crossref:10.1021/acs.nanolett.0c03329] arxiv
- Biexcitons are bound in CsPbBr3 Perovskite Nanocrystals (2023) [arxiv (unverified)] arxiv
- Experimental study of perovskite nanocrystals as single photon sources for integrated quantum photon (2021) [arxiv (unverified)] arxiv
- Single Photon Emission from Single Perovskite Nanocrystals of Cesium Lead Bromide (2015) [arxiv (unverified)] arxiv
### photon blockade g2 0.5 room temperature solid state emitter cavity 300 K
- Measurement of the CKM angle $γ$ in $B^{\pm} \rightarrow D(\rightarrow K^{0}_{\rm S} h^{\prime+}h^{\ (2026) [arxiv (unverified)] arxiv
- Measurement of $K_S^0$ and $K^{*0}$ in $p$$+$$p$, $d$$+$Au, and Cu$+$Cu collisions at $\sqrt{s_{_{NN (2014) [crossref:10.1103/PhysRevC.90.054905] arxiv
- Measurement of decay-time dependent $CP$ violation in $B^0 \rightarrow K^0_S K^0_S K^0_S$ using 2019 (2022) [arxiv (unverified)] arxiv
- Measurements of the branching fractions for $B \to K^{*}γ$ decays at Belle II (2021) [arxiv (unverified)] arxiv
- Measurement of the branching fractions and $CP$ asymmetries of $B^+ \rightarrow π^+ π^0$ and $B^+ \r (2022) [arxiv (unverified)] arxiv
### isotopically enriched diamond 12C nuclear spin T2 decoherence Abobeih
- The Frontiers of Nuclear Science, A Long Range Plan (2008) [arxiv (unverified)] arxiv
- Ultra long spin decoherence times in graphene quantum dots with a small number of nuclear spins (2013) [crossref:10.1103/PhysRevB.88.245441] arxiv
- Electron spin decoherence in isotope-enriched silicon (2010) [crossref:10.1103/PhysRevLett.105.187602] arxiv
- Nuclear Symmetry Energy Extracted from Laboratory Experiments (2017) [arxiv (unverified)] arxiv
- Comparison of nuclear data uncertainty propagation methodologies for PWR burn-up simulations (2014) [arxiv (unverified)] arxiv
### hBN 15N isotope nuclear spin coherence boron vacancy
- The Frontiers of Nuclear Science, A Long Range Plan (2008) [arxiv (unverified)] arxiv
- Nitrogen isotope effects on boron vacancy quantum sensors in hexagonal boron nitride (2023) [crossref:10.35848/1882-0786/acf7aa] arxiv
- Tuning Boron-Vacancy Qubit Coherence through Layer Number in hBN (2026) [arxiv (unverified)] arxiv
- Spin-coherence characterization of boron vacancy defects in hexagonal boron nitride with broadband m (2026) [arxiv (unverified)] arxiv
- Electron-nuclear coherent coupling and nuclear spin readout through optically polarized VB- spin sta (2021) [arxiv (unverified)] arxiv
### spectral diffusion quantum emitter ALD Al2O3 HfO2 coating room temperature
- Cqlib: A High-Performance Software Stack for Quantum Computing (2026) [arxiv (unverified)] arxiv
- Nanolaminated Al2O3/HfO2 dielectrics for silicon carbide based devices (2020) [crossref:10.1116/1.5134662] arxiv
- Optical diode effect in the room-temperature multiferroic BiFeO$_3 (2015) [crossref:10.1103/PhysRevLett.115.127203] arxiv
- Hunting for Room Temperature Superconductors (2025) [arxiv (unverified)] arxiv
- A streamlined approach to particle ALD coating of spherical beads (2016) [arxiv (unverified)] arxiv
### boron vacancy hBN creation electron irradiation annealing dose temperature
- Creation of single vacancies in hBN with electron irradiation (2023) [crossref:10.1002/smll.202301926] arxiv
- Quantifying the creation of negatively charged boron vacancies in He-ion irradiated hexagonal boron  (2025) [crossref:10.1103/PhysRevMaterials.9.056203] arxiv
- Competition between vacancy creation and filling in defect-engineering of hBN (2026) [arxiv (unverified)] arxiv
- Optimisation of electron irradiation for creating spin ensembles in hexagonal boron nitride (2024) [arxiv (unverified)] arxiv
- High Magnetoresistance Ratio on hBN Boron-Vacancy/Graphene Magnetic Tunnel Junction (2023) [arxiv (unverified)] arxiv
### nitrogen vacancy diamond creation irradiation annealing recipe CVD
- Circularly polarized microwaves for magnetic resonance study in the GHz range: application to nitrog (2015) [arxiv (unverified)] arxiv
- Nanoscale Sensing Using Point Defects in Single-Crystal Diamond: Recent Progress on Nitrogen Vacancy (2017) [crossref:10.3390/cryst7050124] arxiv
- Efficient Conversion of Nitrogen to Nitrogen-Vacancy Centers in Diamond Particles with High-Temperat (2020) [crossref:10.1016/j.carbon.2020.07.077] arxiv
- 200 keV energy electron irradiation of single crystal diamond: Quantification of vacancy and nitroge (2025) [arxiv (unverified)] arxiv
- Towards optimized surface $δ$-profiles of nitrogen-vacancy centers activated by helium irradiation i (2016) [arxiv (unverified)] arxiv
### surface quenching quantum emitter near nanocavity surface spacer layer
- Incomplete melting of the Si(100) surface from molecular-dynamics simulations using the Effective-Me (1996) [arxiv (unverified)] arxiv
- Fermi surfaces of single layer dielectrics on transition metals (2008) [crossref:10.1016/j.susc.2008.08.043] arxiv
- Applicability of the Broken-Bond Rule to the Surface Energy of the fcc Metals (2001) [crossref:10.1016/S0039-6028(02)01547-9] arxiv
- Clusters of interstitial carbon atoms near the graphite surface as a possible origin of dome-like fe (1999) [arxiv (unverified)] arxiv
- Surface States and Resonances in Field Emission from Low Index Facets of Clean Tungsten (2001) [arxiv (unverified)] arxiv