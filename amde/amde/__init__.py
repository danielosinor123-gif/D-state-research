"""AMDE - Autonomous Multifunctional Materials Discovery & Optimization Engine.

Staged pipeline: L1 chemical filters -> L2 MLFF relax (MACE) -> L3 hull/dynamic
stability -> L4 property surrogates (measured datasets, provenance-tagged) ->
Pareto front -> shortlist for DFT (pyscf.pbc locally / Kaggle for heavier).
"""

__version__ = "0.1.0"
