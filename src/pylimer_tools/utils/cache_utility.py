"""
Cache the results of slow computations on files, e.g., of parsing large simulation outputs.

The cache is stored with :mod:`pickle`. As loading a pickle can execute arbitrary code,
the default cache directory is only accessible by the current user. If you pass
another directory, make sure that only trusted users can write to it.
"""

from __future__ import annotations

import hashlib
import os
import pickle
import stat
import tempfile
import time
import warnings
from typing import Any, List, NamedTuple, Optional, Sequence, Tuple, Union

from pylimer_tools import __version__

PathLike = Union[str, os.PathLike[str]]

# Part of the cache's file name: entries written by another version of the cache format,
# or by another version of the readers, are never loaded.
_CACHE_VERSION: str = "2-{}".format(__version__)

# Coarsest resolution of modification times of the common file systems (FAT).
_MTIME_RESOLUTION_NS: int = 2_000_000_000


class FileFingerprint(NamedTuple):
    """
    The state of the files a cache entry depends on, at one point in time.
    """

    #: Per file: size, modification time, change time and inode; ``None`` for a missing file
    states: Tuple[Optional[Tuple[int, int, int, int]], ...]
    #: When the states were determined, in nanoseconds since the epoch
    taken_at_ns: int

    def is_current(self, other: FileFingerprint) -> bool:
        """
        Whether the files are certainly unchanged between this and a later fingerprint.

        Files modified just before this fingerprint was taken are treated as changed:
        a further modification might not have altered the modification time.

        :param other: The later fingerprint
        :return: True if the files are unchanged
        """
        return self.states == other.states and all(
            state is None or state[1] + _MTIME_RESOLUTION_NS < self.taken_at_ns
            for state in self.states
        )


def _normalize_files(
    file: Union[PathLike, Sequence[PathLike], None],
) -> List[str]:
    """
    Resolve the file(s) to a sorted list of absolute paths without symbolic links.
    """
    if file is None:
        return []
    files = [file] if isinstance(file, (str, os.PathLike)) else file
    return sorted(os.path.realpath(os.fspath(f)) for f in files)


def get_file_fingerprint(
    file: Union[PathLike, Sequence[PathLike], None],
) -> FileFingerprint:
    """
    Determine the current state of the file(s).

    Take the fingerprint *before* reading the file, and pass it to :func:`do_cache`.
    Then, a modification of the file while it is read (e.g., by a running simulation)
    invalidates the cache.

    :param file: The file(s) to get the fingerprint of
    :return: The fingerprint
    """
    taken_at_ns = time.time_ns()
    states: List[Optional[Tuple[int, int, int, int]]] = []
    for path in _normalize_files(file):
        try:
            info = os.stat(path)
        except (OSError, ValueError):
            states.append(None)
            continue
        states.append((info.st_size, info.st_mtime_ns, info.st_ctime_ns, info.st_ino))
    return FileFingerprint(tuple(states), taken_at_ns)


def _get_default_cache_dir() -> str:
    """
    Get the path of the default, user-specific cache directory, without creating it.
    """
    # Windows has neither user ids nor a temporary directory shared among users
    user = str(os.getuid()) if hasattr(os, "getuid") else "user"
    return os.path.join(tempfile.gettempdir(), "pylimer-tools-cache-{}".format(user))


def _ensure_private_directory(directory: str) -> None:
    """
    Create the directory if needed, and verify that no other user can access it.

    :raises PermissionError: If the directory is not exclusively the current user's
    """
    try:
        os.mkdir(directory, mode=0o700)
    except FileExistsError:
        pass
    # not following symbolic links: another user could have placed one in the shared parent
    info = os.lstat(directory)
    if not stat.S_ISDIR(info.st_mode):
        raise PermissionError(
            "The cache directory {} is not a directory.".format(directory)
        )
    if hasattr(os, "getuid") and (
        info.st_uid != os.getuid() or stat.S_IMODE(info.st_mode) & 0o077
    ):
        raise PermissionError(
            "The cache directory {} is owned by, or accessible to, other users. "
            "Check its content and remove it to enable caching.".format(directory)
        )


def do_cache(
    obj: Any,
    file: Union[PathLike, Sequence[PathLike], None],
    suffix: str,
    tmp_dir: Optional[PathLike] = None,
    fingerprint: Optional[FileFingerprint] = None,
) -> None:
    """
    Store the object in the cache.

    The cache file is replaced atomically, i.e., concurrent readers see either the
    previous or the new content. If the cache cannot be written, a warning is issued.

    :param obj: The object to cache.
    :param file: A part of what's used for the cache's name. Ideally the file that is read,
        such that its state can be used to check whether the cache must be generated anew.
    :param suffix: Distinguishes different objects cached for the same file.
    :param tmp_dir: The directory to store the cache in. By default, a directory
        accessible by the current user only.
    :param fingerprint: The state of ``file`` before it was read, see :func:`get_file_fingerprint`.
        Determined now if omitted, which misses modifications made since the file was read.
    """
    if fingerprint is None:
        fingerprint = get_file_fingerprint(file)
    cache_file_name = get_cache_file_name(file, suffix, tmp_dir)
    cache_dir = os.path.dirname(cache_file_name)
    tmp_file_name: Optional[str] = None
    try:
        if tmp_dir is None:
            _ensure_private_directory(cache_dir)
        with tempfile.NamedTemporaryFile(
            dir=cache_dir, suffix=".tmp", delete=False
        ) as tmp_file:
            tmp_file_name = tmp_file.name
            pickle.dump(tuple(fingerprint), tmp_file)
            pickle.dump(obj, tmp_file)
        os.replace(tmp_file_name, cache_file_name)
        tmp_file_name = None
    except OSError as e:
        warnings.warn("Writing the cache for {} failed: {}".format(file, e))
    finally:
        if tmp_file_name is not None:
            try:
                os.remove(tmp_file_name)
            except OSError:
                pass


def load_cache(
    file: Union[PathLike, Sequence[PathLike], None],
    suffix: str,
    disable_warnings: bool = False,
    tmp_dir: Optional[PathLike] = None,
    anyway: bool = False,
) -> Any:
    """
    Load an object from cache, iff the file(s) did not change since the object was cached.

    :param file: A part of what's used for the cache's name. Ideally the file that is read,
        such that its state can be used to check whether the cache must be generated anew.
    :param suffix: Distinguishes different objects cached for the same file.
    :param disable_warnings: Whether to disable warnings about missing possibilities to check for changes.
    :param tmp_dir: The directory to load the cache from. By default, a directory
        accessible by the current user only.
    :param anyway: Whether to ignore changes of the file(s), and return the cached data anyway,
        as if it were current.
    :return: Either the content of the cache, or None if the cache is outdated, unreadable or non-existent.
    """
    cache_file_name = get_cache_file_name(file, suffix, tmp_dir)
    if not os.path.isfile(cache_file_name):
        return None

    current = get_file_fingerprint(file)
    is_checkable = len(current.states) > 0 and None not in current.states
    if not is_checkable and not disable_warnings:
        warnings.warn(
            "Cache called for non-existent file. Make sure the key is time-restricted"
        )
    try:
        if tmp_dir is None:
            _ensure_private_directory(os.path.dirname(cache_file_name))
        with open(cache_file_name, "rb") as cache_file:
            cached = FileFingerprint(*pickle.load(cache_file))
            if is_checkable and not anyway and not cached.is_current(current):
                return None
            return pickle.load(cache_file)
    # A damaged pickle can raise nearly any exception. The cache is never essential.
    except Exception as e:
        warnings.warn("Loading the cache for {} failed: {!r}".format(file, e))
    return None


class CacheEntry:
    """
    The cached result of reading some file(s).

    Create it before reading the file: its state is determined at this point, such that
    a file that changes while being read is not mistaken for current later on.
    """

    def __init__(self, file: Union[PathLike, Sequence[PathLike]], suffix: str) -> None:
        """
        :param file: The file(s) that will be read
        :param suffix: Distinguishes different objects cached for the same file
        """
        self._file = file
        self._suffix = suffix
        self._fingerprint = get_file_fingerprint(file)

    def load(self) -> Any:
        """Load the cached object, or None, see :func:`load_cache`."""
        return load_cache(self._file, self._suffix)

    def store(self, obj: Any) -> None:
        """Cache the object that was read, see :func:`do_cache`."""
        do_cache(obj, self._file, self._suffix, fingerprint=self._fingerprint)


def get_cache_file_name(
    file: Union[PathLike, Sequence[PathLike], None],
    suffix: str,
    tmp_dir: Optional[PathLike] = None,
) -> str:
    """
    Get the name and path of a cache file. Internal method.

    :param file: A part of what's used for the cache's name. Ideally the file that is read,
        such that its state can be used to check whether the cache must be generated anew.
    :param suffix: Distinguishes different objects cached for the same file.
    :param tmp_dir: The directory of the cache. By default, a directory
        accessible by the current user only.
    :return: The path to the cache file.
    """
    # Paths can neither be empty nor contain "\0", so different keys never coincide
    key = "\0".join([_CACHE_VERSION, *_normalize_files(file), "", suffix])
    return os.path.join(
        _get_default_cache_dir() if tmp_dir is None else os.fspath(tmp_dir),
        "{}.pickle".format(
            hashlib.sha256(key.encode("utf-8", "surrogateescape")).hexdigest()
        ),
    )
