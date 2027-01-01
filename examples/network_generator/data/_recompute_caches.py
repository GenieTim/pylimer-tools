#!/usr/bin/env python
"""
Utility script to recompute and update precomputed cached datasets
for the network_generator examples.

Usage:
    python _recompute_caches.py [-j WORKERS]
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
        key="mc_pbc_artifacts",
        title="MC Cutoff & PBC Artifacts",
        cache_filename="mc_cutoff_and_pbc_artifacts_cache.npz",
        runner_module="_mc_pbc_artifacts_runner",
        runner_name="run_mc_pbc_artifacts_study",
    ),
)


def main() -> None:
    run_recompute_cli(
        example_folder="network_generator",
        description="Recompute cached datasets for network_generator examples.",
        tasks=TASKS,
    )


if __name__ == "__main__":
    main()
