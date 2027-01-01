#!/usr/bin/env python
"""
Utility script to recompute and update precomputed cached datasets
for the dpd_simulations examples.

Usage:
    python _recompute_caches.py [-j WORKERS] [--rheology-only] [--curing-only] [--shear-only]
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
        key="rheology",
        title="DPD Slip-Spring Rheology",
        cache_filename="dpd_slipspring_rheology_cache.npz",
        runner_module="_dpd_rheology_runner",
        runner_name="run_dpd_rheology_study",
        flag="--rheology-only",
        help_text="Recompute only dpd_slipspring_rheology_cache.npz.",
    ),
    CacheTaskSpec(
        key="curing",
        title="DPD Dynamic Curing",
        cache_filename="dpd_dynamic_curing_vs_mc_cache.npz",
        runner_module="_dpd_curing_runner",
        runner_name="run_dpd_curing_study",
        flag="--curing-only",
        help_text="Recompute only dpd_dynamic_curing_vs_mc_cache.npz.",
    ),
    CacheTaskSpec(
        key="shear",
        title="DPD Shear Deformation",
        cache_filename="dpd_shear_deformation_cache.npz",
        runner_module="_dpd_shear_runner",
        runner_name="run_dpd_shear_study",
        flag="--shear-only",
        help_text="Recompute only dpd_shear_deformation_cache.npz.",
    ),
)


def main() -> None:
    run_recompute_cli(
        example_folder="dpd_simulations",
        description="Recompute cached datasets for dpd_simulations examples.",
        tasks=TASKS,
    )


if __name__ == "__main__":
    main()
