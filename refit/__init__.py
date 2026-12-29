"""refit package — analytic B-Rep reconstruction from meshes.

The implementation is split into numbered sections.  The modules preserve the
original monolith's ``from refit import *`` convention.
"""

from . import deps  # first: it picks the Python and the packages everything below is imported from

# Shared foundation that was at the top of the original monolithic script.
import argparse
import copy
import importlib
import math
import os
import re
import sys
import time
import types
import warnings
from collections import Counter, defaultdict, deque
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

# Export names incrementally while importing the sections.  This lets a later
# section use helpers from all earlier sections through ``from refit import *``.
__all__ = []


def _export(module):
    for name, value in vars(module).items():
        if not (name.startswith("__") and name.endswith("__")):
            globals()[name] = value
    __all__[:] = [
        name for name in globals()
        if not (name.startswith("__") and name.endswith("__"))
    ]


# Keep the original section order: several sections depend on names introduced
# by the preceding ones.
from . import logger
_export(logger)
from . import occ_bindings
_export(occ_bindings)
from . import topology
_export(topology)
from . import io
_export(io)
from . import phase_a
_export(phase_a)
from . import primitives
_export(primitives)
from . import curves
_export(curves)
from . import topology_index
_export(topology_index)
from . import segmentation
_export(segmentation)
from . import surfaces
_export(surfaces)
from . import engine
_export(engine)
from . import phases
_export(phases)
from . import hand_fixes
_export(hand_fixes)
from . import known_faces
_export(known_faces)
from . import report
_export(report)
from . import cli
_export(cli)


# In the monolith every section shared one global dictionary.  A split module's
# ``from refit import *`` is a snapshot, so synchronize the final package
# namespace back into every section after all imports.  This preserves runtime
# lookups for helpers defined in later sections (e.g. phases._plane_circle used
# by primitives._rim_points).
_modules = tuple(
    sys.modules[f"{__name__}.{name}"]
    for name in (
        "logger", "occ_bindings", "topology", "io", "phase_a", "primitives",
        "curves", "topology_index", "segmentation", "surfaces", "engine",
        "phases", "hand_fixes", "known_faces", "report", "cli",
    )
)
_final_namespace = {
    name: value for name, value in globals().items()
    if not (name.startswith("__") and name.endswith("__"))
}
for _module in _modules:
    _module.__dict__.update(_final_namespace)


def _set_state(**values):
    """Update run-wide values in the package and every split module.

    ``global X; X = ...`` changes X in one module only: whatever another module
    reads is changed here, and only here (test_geometry.py, PackageState)."""
    globals().update(values)
    for _module in _modules:
        _module.__dict__.update(values)


for _module in _modules:
    _module.__dict__["_set_state"] = _set_state
__all__.append("_set_state")


# The old monolith had one globals dictionary.  Tests and callers sometimes
# replace a helper through ``import refit as R`` (for example R.phase_a or
# R.refit_exact); make those replacements visible to every split module too.
# Without this, functions that captured ``from refit import *`` would continue
# calling the old implementation.
class _SharedModule(types.ModuleType):
    def __getattr__(self, name):
        if name == "contours":  # (on first use: `python -m refit.contours` must not find it imported)
            return importlib.import_module("refit.contours")
        raise AttributeError(f"module {self.__name__!r} has no attribute {name!r}")

    def __setattr__(self, name, value):
        super().__setattr__(name, value)
        for module in globals().get("_modules", ()):
            module.__dict__[name] = value


sys.modules[__name__].__class__ = _SharedModule
