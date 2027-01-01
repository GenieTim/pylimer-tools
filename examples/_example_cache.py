"""
Caching and statistical utilities for Sphinx-Gallery examples.

Provides standardized functions to resolve cache file locations, compute ensemble
statistics (means, standard errors, and Student's t confidence intervals), and
transparently cache/load precomputed simulation data to accelerate documentation builds
and CI while enabling large-scale, statistically robust example studies.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from datetime import datetime, timezone
import importlib
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
from typing import Any, Callable, Dict, Optional, Sequence, Union

import numpy as np


def find_fixtures_dir() -> Path:
    """Locate the ``tests/pylimer_tools/fixtures`` directory.

    Searches relative to this helper module first (works reliably in both
    Sphinx-Gallery builds and standalone runs) and falls back to walking
    upward from the current working directory.

    Returns
    -------
    Path
        Absolute path to the ``tests/pylimer_tools/fixtures`` directory.

    Raises
    ------
    FileNotFoundError
        If the fixtures directory cannot be located.
    """
    candidates = [Path(__file__).resolve().parent, Path.cwd().resolve()]
    for start_dir in candidates:
        for parent in [start_dir] + list(start_dir.parents):
            candidate = parent / "tests" / "pylimer_tools" / "fixtures"
            if candidate.is_dir():
                return candidate.resolve()
    raise FileNotFoundError("Could not locate tests/pylimer_tools/fixtures directory.")


def get_example_cache_path(
    filename: str, example_folder: str = "force_balance"
) -> Path:
    """Resolve the filesystem path to an example's cached data file (.npz).

    Searches intelligently from current working directory, caller file location,
    and repository root to find existing data files, or creates the target directory
    structure for new caches.

    Parameters
    ----------
    filename : str
        Name of the cache file (e.g. "entanglement_link_vs_spring_cache.npz").
    example_folder : str, default="force_balance"
        Subfolder within ``examples/`` where the cache resides.

    Returns
    -------
    Path
        Absolute path to the cache file.
    """
    target_path = Path(filename)
    if target_path.is_file():
        return target_path.resolve()

    # Search candidates from caller file, cwd, and parent directories
    candidates = []
    if "__file__" in globals() and globals()["__file__"]:
        candidates.append(Path(__file__).resolve().parent)
    candidates.append(Path.cwd().resolve())

    # Traverse upward from candidate directories
    for start_dir in list(candidates):
        cur = start_dir
        for p in [cur] + list(cur.parents):
            # Check p/data/filename
            if (p / "data" / filename).is_file():
                return (p / "data" / filename).resolve()
            # Check p/examples/<example_folder>/data/filename
            if (p / "examples" / example_folder / "data" / filename).is_file():
                return (p / "examples" / example_folder / "data" / filename).resolve()
            # Check p/<example_folder>/data/filename
            if (p / example_folder / "data" / filename).is_file():
                return (p / example_folder / "data" / filename).resolve()

    # If not found, resolve default location for creation
    for start_dir in list(candidates):
        cur = start_dir
        for p in [cur] + list(cur.parents):
            if (p / example_folder / "data").is_dir():
                return ((p / example_folder / "data") / filename).resolve()
            target_dir = p / "examples" / example_folder / "data"
            if target_dir.is_dir():
                return (target_dir / filename).resolve()
            if p.name == example_folder and (p / "data").is_dir():
                return (p / "data" / filename).resolve()

    # Fallback: create path relative to cwd or repo root
    fallback_dir = Path.cwd() / "examples" / example_folder / "data"
    fallback_dir.mkdir(parents=True, exist_ok=True)
    return (fallback_dir / filename).resolve()


def compute_ensemble_statistics(
    data: np.ndarray | list[Any],
    axis: int = -1,
    confidence: float = 0.95,
) -> Dict[str, np.ndarray]:
    """Compute ensemble mean, standard deviation, standard error, and Student's t confidence interval.

    Parameters
    ----------
    data : np.ndarray or array-like
        Array of observations where one axis corresponds to independent repetitions/seeds.
    axis : int, default=-1
        Axis representing independent repetitions.
    confidence : float, default=0.95
        Confidence level for the two-sided interval (e.g. 0.95 for 95% CI).

    Returns
    -------
    dict
        Dictionary containing:
        - ``"mean"``: Sample mean along ``axis``.
        - ``"std"``: Sample standard deviation (ddof=1) along ``axis``.
        - ``"sem"``: Standard error of the mean along ``axis``.
        - ``"ci"``: Half-width of the confidence interval (:math:`t_{\\text{crit}} \\times \\text{SEM}`).
        - ``"ci_lower"``: Lower bound (:math:`\\text{mean} - \\text{ci}`).
        - ``"ci_upper"``: Upper bound (:math:`\\text{mean} + \\text{ci}`).
        - ``"n"``: Number of independent repetitions.
    """
    arr = np.asarray(data, dtype=float)
    n = arr.shape[axis]

    mean = np.mean(arr, axis=axis)
    if n <= 1:
        zero_arr = np.zeros_like(mean)
        return {
            "mean": mean,
            "std": zero_arr,
            "sem": zero_arr,
            "ci": zero_arr,
            "ci_lower": mean,
            "ci_upper": mean,
            "n": np.array(n),
        }

    std = np.std(arr, axis=axis, ddof=1)
    sem = std / np.sqrt(n)

    # Calculate Student's t critical value
    from scipy import stats

    t_crit = float(stats.t.ppf((1.0 + confidence) / 2.0, df=n - 1))
    ci = t_crit * sem
    return {
        "mean": mean,
        "std": std,
        "sem": sem,
        "ci": ci,
        "ci_lower": mean - ci,
        "ci_upper": mean + ci,
        "n": np.array(n),
    }


def resolve_max_workers(max_workers: Optional[int] = None) -> int:
    """Resolve the effective number of worker processes for parallel simulation tasks.

    Checks:
    1. Explicit ``max_workers`` argument (if provided and >= 1).
    2. CLI arguments: ``--workers N``, ``-j N``, or ``--workers=N`` in ``sys.argv``.
    3. Environment variables: ``PYLIMER_NUM_WORKERS`` or ``PYLIMER_MAX_WORKERS``.
    4. Default fallback: available CPU cores via ``os.cpu_count() or 1``.

    Parameters
    ----------
    max_workers : int, optional
        Explicit number of workers requested.

    Returns
    -------
    int
        Positive integer for the number of workers to use.
    """
    if max_workers is not None and max_workers >= 1:
        return max_workers

    # Check CLI arguments in sys.argv
    for i, arg in enumerate(sys.argv):
        if arg in ("--workers", "-j") and i + 1 < len(sys.argv):
            try:
                val = int(sys.argv[i + 1])
                if val >= 1:
                    return val
            except ValueError:
                pass
        elif arg.startswith("--workers="):
            try:
                val = int(arg.split("=", 1)[1])
                if val >= 1:
                    return val
            except ValueError:
                pass

    # Check environment variables
    for env_var in ("PYLIMER_NUM_WORKERS", "PYLIMER_MAX_WORKERS"):
        val_str = os.environ.get(env_var, "")
        if val_str:
            try:
                val = int(val_str)
                if val >= 1:
                    return val
            except ValueError:
                pass

    return max(1, os.cpu_count() or 1)


def configure_process_threading(
    workers: Optional[int] = None,
    force_single_thread: bool = False,
    verbose: bool = True,
) -> None:
    """Configure threading environment variables when running in parallel.

    When running simulation workloads across multiple worker processes (e.g. using
    ProcessPoolExecutor), each process running C++ extensions (Eigen, OpenMP,
    OpenBLAS) would otherwise default to using all available CPU cores. This causes
    massive CPU oversubscription (e.g. 12 processes x 12 OpenMP threads = 144 threads
    competing for 12 physical cores), severely degrading performance.

    If workers >= os.cpu_count() (running on all processors) or workers > 1,
    and OMP_NUM_THREADS is not already explicitly set by the user, this function sets
    OMP_NUM_THREADS=1 and related BLAS/LAPACK threading variables to 1.

    .. important::
       OpenMP reads ``OMP_NUM_THREADS`` when ``pylimer_tools_cpp`` (or ``libomp``)
       is first loaded and initialized. Call this function **before** importing
       ``pylimer_tools_cpp`` (or pass the resulting ``os.environ`` to spawned
       subprocesses) for the OpenMP setting to take effect reliably. When
       ``threadpoolctl`` is installed, active BLAS/OpenMP pools are also limited
       at runtime.
    """
    if "OMP_NUM_THREADS" not in os.environ or force_single_thread:
        effective_workers = workers if workers is not None else resolve_max_workers()
        cpu_total = os.cpu_count() or 1
        if (
            effective_workers >= cpu_total
            or effective_workers > 1
            or force_single_thread
        ):
            for var in (
                "OMP_NUM_THREADS",
                "OPENBLAS_NUM_THREADS",
                "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS",
                "NUMEXPR_NUM_THREADS",
            ):
                os.environ[var] = "1"
            try:
                import threadpoolctl

                threadpoolctl.threadpool_limits(1)
            except ImportError:
                pass
            if verbose:
                if "pylimer_tools_cpp" in sys.modules:
                    print(
                        "Note: pylimer_tools_cpp was already imported before "
                        "configure_process_threading(); OMP_NUM_THREADS=1 applies "
                        "to subprocesses and threadpoolctl-managed pools only."
                    )
                print(
                    f"Configured single-threaded OpenMP/BLAS for {effective_workers} parallel worker(s) (OMP_NUM_THREADS=1)."
                )


def worker_process_initializer() -> None:
    """Initializer for ProcessPoolExecutor worker processes to enforce single-threaded OpenMP/BLAS."""
    for var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ[var] = "1"
    try:
        import threadpoolctl

        threadpoolctl.threadpool_limits(1)
    except ImportError:
        pass


def should_recompute(recompute_flag: bool = False) -> bool:
    """Determine whether cached data should be recomputed.

    Evaluates CLI arguments (``--recompute``), environment variables
    (``PYLIMER_RECOMPUTE_CACHE=1``), and explicit function arguments.
    """
    if recompute_flag:
        return True
    if "--recompute" in sys.argv:
        return True
    if os.environ.get("PYLIMER_RECOMPUTE_CACHE", "").lower() in ("1", "true", "yes"):
        return True
    return False


def get_system_info() -> Dict[str, Any]:
    """Collect device, CPU, RAM, and OS metadata for benchmark cache provenance."""
    sys_name = platform.system()
    machine = platform.machine()

    cpu_name = ""
    device_model = ""
    physical_cores = 0
    logical_cores = int(os.cpu_count() or 1)
    ram_gb = 0.0

    if sys_name == "Darwin":
        for sysctl_key, target in (
            ("machdep.cpu.brand_string", "cpu"),
            ("hw.model", "device"),
            ("hw.physicalcpu", "phys"),
            ("hw.memsize", "mem"),
        ):
            try:
                out = subprocess.check_output(
                    ["sysctl", "-n", sysctl_key],
                    text=True,
                    stderr=subprocess.DEVNULL,
                ).strip()
                if target == "cpu":
                    cpu_name = out
                elif target == "device":
                    device_model = out
                elif target == "phys":
                    physical_cores = int(out)
                elif target == "mem":
                    ram_gb = float(int(out)) / (1024.0**3)
            except Exception:
                pass
    elif sys_name == "Linux":
        try:
            with open("/proc/cpuinfo", "r", encoding="utf-8") as f:
                for line in f:
                    if line.startswith("model name") or line.startswith("Model"):
                        cpu_name = line.split(":", 1)[1].strip()
                        break
        except OSError:
            pass
        try:
            with open(
                "/sys/devices/virtual/dmi/id/product_name", "r", encoding="utf-8"
            ) as f:
                device_model = f.read().strip()
        except OSError:
            pass

    if not cpu_name:
        cpu_name = platform.processor() or machine or "Unknown CPU"

    try:
        import psutil

        if physical_cores <= 0:
            physical_cores = int(psutil.cpu_count(logical=False) or 0)
        if ram_gb <= 0.0:
            ram_gb = float(psutil.virtual_memory().total) / (1024.0**3)
    except ImportError:
        if ram_gb <= 0.0 and hasattr(os, "sysconf"):
            try:
                ram_gb = float(
                    os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
                ) / (1024.0**3)
            except (ValueError, OSError):
                pass

    if sys_name == "Darwin":
        mac_ver = platform.mac_ver()[0]
        os_desc = (
            f"macOS {mac_ver} ({machine})"
            if mac_ver
            else f"macOS {platform.release()} ({machine})"
        )
    else:
        os_desc = f"{sys_name} {platform.release()} ({machine})"

    return {
        "meta_cpu": cpu_name,
        "meta_device": device_model,
        "meta_cpu_cores_physical": physical_cores,
        "meta_cpu_cores_logical": logical_cores,
        "meta_ram_gb": round(ram_gb, 2),
        "meta_os": os_desc,
        "meta_python_version": platform.python_version(),
        "meta_timestamp": datetime.now(timezone.utc).strftime("%Y-%m-%d"),
    }


def _extract_scalar(data: Dict[str, Any], key: str, default: Any = None) -> Any:
    """Extract a Python scalar from a dict or 0-d numpy array."""
    if key not in data:
        return default
    val = data[key]
    if isinstance(val, np.ndarray) and val.ndim == 0:
        return val.item()
    return val


def format_benchmark_footnote(data: Dict[str, Any]) -> str:
    """Format cached device, CPU, and RAM metadata as a human-readable footnote."""
    cpu = _extract_scalar(data, "meta_cpu")
    if not cpu:
        return "Benchmark hardware metadata not recorded in cache."

    device = _extract_scalar(data, "meta_device", "")
    phys = int(_extract_scalar(data, "meta_cpu_cores_physical", 0) or 0)
    logical = int(_extract_scalar(data, "meta_cpu_cores_logical", 0) or 0)
    ram_gb = float(_extract_scalar(data, "meta_ram_gb", 0.0) or 0.0)
    os_desc = _extract_scalar(data, "meta_os", "")
    py_ver = _extract_scalar(data, "meta_python_version", "")
    timestamp = _extract_scalar(data, "meta_timestamp", "")

    if phys > 0 and logical > 0 and phys != logical:
        core_str = f"{phys} physical / {logical} logical cores"
    elif logical > 0:
        core_str = f"{logical} cores"
    else:
        core_str = ""

    parts = [f"{cpu} ({core_str})" if core_str else str(cpu)]
    if ram_gb > 0.0:
        parts.append(
            f"{ram_gb:.1f} GB RAM" if ram_gb % 1 != 0 else f"{ram_gb:.0f} GB RAM"
        )
    if device:
        parts.append(str(device))
    if os_desc:
        parts.append(str(os_desc))
    if py_ver:
        parts.append(f"Python {py_ver}")

    summary = ", ".join(parts)
    if timestamp:
        return f"Measured on: {summary} (cached {timestamp})."
    return f"Measured on: {summary}."


def load_or_compute_cache(
    cache_path: Union[str, Path],
    compute_fn: Callable[..., Dict[str, Any]],
    *args: Any,
    recompute: bool = False,
    verbose: bool = True,
    **kwargs: Any,
) -> Dict[str, Any]:
    """Load precomputed data from cache or execute computation and save results.

    Parameters
    ----------
    cache_path : str or Path
        Target file path (.npz).
    compute_fn : callable
        Function returning a dictionary of numpy arrays or serializable values.
    *args : Any
        Positional arguments passed to ``compute_fn``.
    recompute : bool, default=False
        Force recomputation even if cache file exists.
    verbose : bool, default=True
        Print status messages about cache hits or computation.
    **kwargs : Any
        Keyword arguments passed to ``compute_fn``.

    Returns
    -------
    dict
        Dictionary containing cached or newly computed arrays.
    """
    path = Path(cache_path).resolve()
    recompute_needed = should_recompute(recompute) or not path.is_file()

    if not recompute_needed:
        if verbose:
            print(f"Loading cached example data from {path.name}...")
        with np.load(path) as raw_data:
            # Convert np.load archive into standard dictionary so the file handle closes cleanly
            return {k: raw_data[k] for k in raw_data.files}

    if verbose:
        print(f"Computing example data (will save to {path})...")
    configure_process_threading(verbose=verbose)
    data = compute_fn(*args, **kwargs)
    for k, v in get_system_info().items():
        data.setdefault(k, v)

    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path: Optional[Path] = None
    try:
        with tempfile.NamedTemporaryFile(
            dir=path.parent, suffix=".tmp.npz", delete=False
        ) as tmp_file:
            tmp_path = Path(tmp_file.name)
            np.savez_compressed(tmp_file, **data)
            tmp_file.flush()
            os.fsync(tmp_file.fileno())
        os.replace(tmp_path, path)
        tmp_path = None
    finally:
        if tmp_path is not None and tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                pass

    if verbose:
        size_kb = os.path.getsize(path) / 1024.0
        print(f"Saved example cache to {path} ({size_kb:.1f} KB)")

    return data


@dataclass(frozen=True)
class CacheTaskSpec:
    """Declarative specification for a single example cache recomputation task."""

    key: str
    title: str
    cache_filename: str
    runner_module: str
    runner_name: str
    flag: Optional[str] = None
    help_text: Optional[str] = None


def _ensure_example_sys_paths(example_folder: str) -> None:
    """Add repo root, ``src/``, ``examples/``, and ``examples/<folder>/`` to ``sys.path``."""
    examples_dir = Path(__file__).resolve().parent
    repo_root = examples_dir.parent
    src_dir = repo_root / "src"
    folder_dir = examples_dir / example_folder
    for p in (src_dir, examples_dir, folder_dir, repo_root):
        p_str = str(p)
        if p_str not in sys.path:
            sys.path.insert(0, p_str)


def _execute_cache_task(
    example_folder: str,
    task: CacheTaskSpec,
    max_workers: Optional[int],
) -> CacheTaskSpec:
    """Import a task's runner lazily and recompute its cache archive."""
    _ensure_example_sys_paths(example_folder)
    module = importlib.import_module(task.runner_module)
    runner = getattr(module, task.runner_name)
    cache_path = get_example_cache_path(task.cache_filename, example_folder)
    print(f"\n--- Recomputing {task.title} cache ({cache_path.name}) ---")
    load_or_compute_cache(
        cache_path,
        runner,
        recompute=True,
        max_workers=max_workers,
    )
    return task


def run_recompute_cli(
    example_folder: str,
    description: str,
    tasks: Sequence[CacheTaskSpec],
    *,
    allow_parallel_caches: bool = False,
    mutually_exclusive: bool = False,
    argv: Optional[Sequence[str]] = None,
) -> None:
    """Shared CLI entrypoint for ``examples/<folder>/data/_recompute_caches.py`` scripts.

    Configures ``sys.path`` and OpenMP/BLAS threading **before** lazily importing
    simulation runner modules (which import ``pylimer_tools_cpp``).
    """
    _ensure_example_sys_paths(example_folder)

    parser = argparse.ArgumentParser(description=description)
    parser.add_argument(
        "-j",
        "--workers",
        type=int,
        default=None,
        help="Number of parallel worker processes (default: all available CPU cores).",
    )
    if allow_parallel_caches:
        parser.add_argument(
            "--parallel-caches",
            action="store_true",
            help="Recompute independent cache files concurrently across separate processes.",
        )

    flag_dests: Dict[str, str] = {}
    flag_target: Union[argparse.ArgumentParser, argparse._MutuallyExclusiveGroup] = (
        parser.add_mutually_exclusive_group() if mutually_exclusive else parser
    )
    for task in tasks:
        if task.flag is None:
            continue
        dest = task.flag.lstrip("-").replace("-", "_")
        flag_dests[task.key] = dest
        flag_target.add_argument(
            task.flag,
            dest=dest,
            action="store_true",
            help=task.help_text or f"Recompute only {task.cache_filename}.",
        )

    args = parser.parse_args(argv)
    total_workers = resolve_max_workers(args.workers)
    configure_process_threading(total_workers)

    selected_flags = [
        task
        for task in tasks
        if task.key in flag_dests and getattr(args, flag_dests[task.key])
    ]
    tasks_to_run = selected_flags if selected_flags else list(tasks)

    if allow_parallel_caches:
        print(
            f"Recomputing {len(tasks_to_run)} cache task(s) with total available "
            f"workers = {total_workers}..."
        )

    if (
        allow_parallel_caches
        and getattr(args, "parallel_caches", False)
        and len(tasks_to_run) > 1
    ):
        workers_per_cache = max(1, total_workers // len(tasks_to_run))
        print(
            f"Executing {len(tasks_to_run)} caches in parallel "
            f"({workers_per_cache} worker(s) per cache)..."
        )
        with ProcessPoolExecutor(
            max_workers=len(tasks_to_run),
            initializer=worker_process_initializer,
        ) as pool:
            futures = [
                pool.submit(
                    _execute_cache_task, example_folder, task, workers_per_cache
                )
                for task in tasks_to_run
            ]
            for fut in as_completed(futures):
                completed = fut.result()
                print(f"Task '{completed.key}' completed successfully.")
    else:
        for task in tasks_to_run:
            _execute_cache_task(example_folder, task, total_workers)

    if allow_parallel_caches:
        print("\nAll requested caches have been recomputed successfully!")
