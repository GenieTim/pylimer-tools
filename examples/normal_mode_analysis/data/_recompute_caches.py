#!/usr/bin/env python
"""
Utility script to recompute and update precomputed cached datasets
for the normal_mode_analysis examples.

Usage:
    python _recompute_caches.py [-j WORKERS] [--kpm-vs-exact-only] [--kpm-limitations-only] [--topology-viscoelasticity-only]
"""

from __future__ import annotations

from pathlib import Path
import sys

_examples_dir = str(Path(__file__).resolve().parents[2])
if _examples_dir not in sys.path:
    sys.path.insert(0, _examples_dir)

from _example_cache import CacheTaskSpec, run_recompute_cli  # noqa: E402

TASKS = (
    CacheTaskSpec(
        key="kpm_vs_exact_pdms",
        title="KPM vs. Exact PDMS",
        cache_filename="kpm_vs_exact_pdms_cache.npz",
        runner_module="_nma_study_runners",
        runner_name="run_kpm_vs_exact_pdms_study",
        flag="--kpm-vs-exact-only",
        help_text="Recompute only kpm_vs_exact_pdms_cache.npz.",
    ),
    CacheTaskSpec(
        key="kpm_limitations",
        title="KPM Limitations & Hybrid",
        cache_filename="kpm_limitations_and_hybrid_cache.npz",
        runner_module="_kpm_limitations_runner",
        runner_name="run_kpm_limitations_study",
        flag="--kpm-limitations-only",
        help_text="Recompute only kpm_limitations_and_hybrid_cache.npz.",
    ),
    CacheTaskSpec(
        key="topology_viscoelasticity",
        title="Topology, Eigenvalues & Viscoelasticity",
        cache_filename="topology_eigenvalues_viscoelasticity_cache.npz",
        runner_module="_topology_viscoelasticity_runner",
        runner_name="run_topology_viscoelasticity_study",
        flag="--topology-viscoelasticity-only",
        help_text="Recompute only topology_eigenvalues_viscoelasticity_cache.npz.",
    ),
)


def main() -> None:
    run_recompute_cli(
        example_folder="normal_mode_analysis",
        description="Recompute cached datasets for normal_mode_analysis examples.",
        tasks=TASKS,
    )


if __name__ == "__main__":
    main()
