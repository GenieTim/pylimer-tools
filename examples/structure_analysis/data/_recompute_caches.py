#!/usr/bin/env python
"""
Utility script to recompute and update precomputed cached datasets
for the structure_analysis examples.

Usage:
    python _recompute_caches.py [-j WORKERS] [--resistance-only | --loop-entanglement-only]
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
        key="resistance",
        title="Resistance vs. MEHP Stress",
        cache_filename="resistance_vs_mehp_stress_cache.npz",
        runner_module="_resistance_mehp_runner",
        runner_name="run_resistance_mehp_study",
        flag="--resistance-only",
        help_text="Only recompute resistance_vs_mehp_stress_cache.npz.",
    ),
    CacheTaskSpec(
        key="loop_entanglement",
        title="PDMS Loop Entanglement",
        cache_filename="loop_entanglement_pdms_cache.npz",
        runner_module="_loop_entanglement_pdms_runner",
        runner_name="run_pdms_loop_entanglement_study",
        flag="--loop-entanglement-only",
        help_text="Only recompute loop_entanglement_pdms_cache.npz.",
    ),
)


def main() -> None:
    run_recompute_cli(
        example_folder="structure_analysis",
        description="Recompute cached datasets for structure_analysis examples.",
        tasks=TASKS,
        mutually_exclusive=True,
    )


if __name__ == "__main__":
    main()
