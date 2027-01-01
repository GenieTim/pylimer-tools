#!/usr/bin/env python
"""
Utility script to recompute and update all precomputed cached datasets
for the force_balance examples.

Usage:
    python _recompute_caches.py [-j WORKERS] [--parallel-caches]
                               [--link-vs-spring-only] [--slipping-vs-fixed-only]
                               [--sampling-only] [--inactive-removal-only]
                               [--sampling-cutoff-only] [--polydispersity-only]
                               [--rve-pdms-only] [--mmt-gelation-only]
                               [--finite-extensibility-only] [--multichemistry-only]
                               [--general-deformation-only]
                               [--literature-comparison-only]
                               [--same-strand-cutoff-only]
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
        key="link_vs_spring",
        title="Entanglement Link vs. Spring",
        cache_filename="entanglement_link_vs_spring_cache.npz",
        runner_module="_study_runners",
        runner_name="run_entanglement_link_vs_spring_simulation",
        flag="--link-vs-spring-only",
        help_text="Recompute only entanglement link vs spring cache",
    ),
    CacheTaskSpec(
        key="slipping_vs_fixed",
        title="Slipping vs. Fixed Links",
        cache_filename="slipping_vs_fixed_cache.npz",
        runner_module="_study_runners",
        runner_name="run_slipping_vs_fixed_simulation",
        flag="--slipping-vs-fixed-only",
        help_text="Recompute only slipping vs fixed links cache",
    ),
    CacheTaskSpec(
        key="sampling",
        title="Entanglement Sampling Comparison",
        cache_filename="entanglement_sampling_comparison_cache.npz",
        runner_module="_study_runners",
        runner_name="run_all_benchmarks",
        flag="--sampling-only",
        help_text="Recompute only entanglement sampling comparison cache",
    ),
    CacheTaskSpec(
        key="inactive_removal",
        title="Inactive Removal and Sampling",
        cache_filename="inactive_removal_and_sampling_cache.npz",
        runner_module="_study_runners",
        runner_name="run_inactive_removal_and_sampling_simulation",
        flag="--inactive-removal-only",
        help_text="Recompute only inactive removal and sampling cache",
    ),
    CacheTaskSpec(
        key="sampling_cutoff",
        title="Sampling Cutoff Effect",
        cache_filename="sampling_cutoff_effect_cache.npz",
        runner_module="_study_runners",
        runner_name="run_sampling_cutoff_simulation",
        flag="--sampling-cutoff-only",
        help_text="Recompute only sampling cutoff effect cache",
    ),
    CacheTaskSpec(
        key="polydispersity",
        title="Polydispersity Study",
        cache_filename="polydispersity_study_cache.npz",
        runner_module="_study_runners",
        runner_name="run_polydispersity_simulation",
        flag="--polydispersity-only",
        help_text="Recompute only polydispersity study cache",
    ),
    CacheTaskSpec(
        key="rve_pdms",
        title="Representative Volume PDMS",
        cache_filename="representative_volume_pdms_cache.npz",
        runner_module="_study_runners",
        runner_name="run_representative_volume_pdms_study",
        flag="--rve-pdms-only",
        help_text="Recompute only representative volume PDMS study cache",
    ),
    CacheTaskSpec(
        key="mmt_gelation",
        title="MMT vs. MEHP Gelation & Loops",
        cache_filename="mmt_vs_mehp_gelation_and_loops_cache.npz",
        runner_module="_mmt_gelation_runner",
        runner_name="run_mmt_vs_mehp_study",
        flag="--mmt-gelation-only",
        help_text="Recompute only MMT vs. MEHP gelation and loops cache",
    ),
    CacheTaskSpec(
        key="finite_extensibility",
        title="Finite Extensibility & Large-Strain Stiffening",
        cache_filename="finite_extensibility_deformation_cache.npz",
        runner_module="_finite_extensibility_runner",
        runner_name="run_finite_extensibility_study",
        flag="--finite-extensibility-only",
        help_text="Recompute only finite extensibility deformation cache",
    ),
    CacheTaskSpec(
        key="multichemistry",
        title="Multi-Chemistry & Coarse-Graining Invariance",
        cache_filename="multichemistry_and_coarse_graining_cache.npz",
        runner_module="_multichemistry_runner",
        runner_name="run_multichemistry_study",
        flag="--multichemistry-only",
        help_text="Recompute only multi-chemistry and coarse-graining cache",
    ),
    CacheTaskSpec(
        key="general_deformation",
        title="General Triclinic Deformations & Frame Objectivity",
        cache_filename="general_deformation_modes_cache.npz",
        runner_module="_general_deformation_runner",
        runner_name="run_general_deformation_study",
        flag="--general-deformation-only",
        help_text="Recompute only general triclinic deformation modes cache",
    ),
    CacheTaskSpec(
        key="literature_comparison",
        title="Literature Comparison",
        cache_filename="literature_comparison_cache.npz",
        runner_module="_literature_comparison_runner",
        runner_name="run_literature_comparison",
        flag="--literature-comparison-only",
        help_text="Recompute only the comparison with literature moduli cache",
    ),
    CacheTaskSpec(
        key="same_strand_cutoff",
        title="Same-Strand Cutoff",
        cache_filename="same_strand_cutoff_cache.npz",
        runner_module="_same_strand_cutoff_runner",
        runner_name="run_same_strand_cutoff_study",
        flag="--same-strand-cutoff-only",
        help_text="Recompute only the same-strand cutoff cache",
    ),
)


def main() -> None:
    run_recompute_cli(
        example_folder="force_balance",
        description="Recompute force_balance example caches in parallel.",
        tasks=TASKS,
        allow_parallel_caches=True,
    )


if __name__ == "__main__":
    main()
