from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Any


# ``os.add_dll_directory`` removes the directory again when its handle is
# closed, so the handles must live for the lifetime of the process.
_DLL_DIRECTORY_HANDLES: list[Any] = []
_REGISTERED_DLL_DIRECTORIES: set[str] = set()


def prepare_native_runtime(*, preload_rdkit: bool = False) -> None:
    """Prepare native-library lookup for a directly invoked Conda Python.

    ``conda activate`` normally prepends these directories to ``PATH``.  A
    direct call to ``<env>\\python.exe`` does not necessarily do that, and may
    inherit ``CONDA_PREFIX``/``PATH`` from the base environment instead.  On
    Windows, loading PySide6 before RDKit can then make ``rdmolfiles`` fail to
    initialize because an incompatible DLL with the same name is already
    resident.  Preloading RDKit before Qt avoids that process-wide collision.
    """

    if os.name != 'nt':
        if preload_rdkit:
            __import__('rdkit.Chem')
        return

    prefix = Path(sys.prefix).resolve()
    candidates = [
        prefix / 'Library' / 'bin',
        prefix / 'DLLs',
        prefix,
        prefix / 'Library' / 'mingw-w64' / 'bin',
        prefix / 'Library' / 'usr' / 'bin',
        prefix / 'Scripts',
    ]
    directories = [path for path in candidates if path.is_dir()]

    existing_path = os.environ.get('PATH', '')
    existing_parts = [part for part in existing_path.split(os.pathsep) if part]
    environment_paths = [str(directory) for directory in directories]
    environment_path_keys = {
        os.path.normcase(os.path.abspath(path)) for path in environment_paths
    }
    remaining_parts = [
        part
        for part in existing_parts
        if os.path.normcase(os.path.abspath(part)) not in environment_path_keys
    ]
    os.environ['PATH'] = os.pathsep.join([*environment_paths, *remaining_parts])
    if (prefix / 'conda-meta').is_dir():
        os.environ['CONDA_PREFIX'] = str(prefix)
        os.environ['CONDA_DEFAULT_ENV'] = prefix.name

    add_dll_directory = getattr(os, 'add_dll_directory', None)
    if add_dll_directory is not None:
        for directory in directories[:3]:
            normalized = os.path.normcase(os.path.abspath(str(directory)))
            if normalized in _REGISTERED_DLL_DIRECTORIES:
                continue
            try:
                _DLL_DIRECTORY_HANDLES.append(add_dll_directory(str(directory)))
                _REGISTERED_DLL_DIRECTORIES.add(normalized)
            except OSError:
                # PATH remains a valid fallback for directories unsupported by
                # AddDllDirectory on older Windows configurations.
                continue

    if preload_rdkit:
        __import__('rdkit.Chem')
