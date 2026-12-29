"""Before the first third-party import: the repo's own Python, OpenCascade and
packages (.deps/), downloaded when missing, and one BLAS thread per process.
Standard library only."""
from __future__ import annotations

import os
import re
import sys
import time
from typing import Optional

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

_OWN_CONSOLE = False


def wait_notice() -> None:
    """Before a download: asks the user to wait. A double-clicked .pyw has no
    console, so one is opened (pip's progress shows in it too)."""
    global _OWN_CONSOLE
    if os.name == "nt" and sys.stdout is None:
        import ctypes

        if ctypes.windll.kernel32.AllocConsole():
            sys.stdout = sys.stderr = open("CONOUT$", "w")
            _OWN_CONSOLE = True
    print("[deps] Downloading components: this can take several minutes. PLEASE WAIT until it\n"
          "[deps] finishes and do not close this window, even if nothing seems to happen.", flush=True)


def close_notice() -> None:
    if _OWN_CONSOLE:
        import ctypes

        sys.stdout.close()
        sys.stdout = sys.stderr = None
        ctypes.windll.kernel32.FreeConsole()


def use_repo_python() -> None:
    """Windows: everything runs on the Python 3.14 in .deps/ (downloaded on the
    first start), so the system's Python can be upgraded to any version: it is
    only needed to get here, where the same command line is run again."""
    if os.name != "nt":
        return
    home = os.path.join(ROOT, ".deps", "python-3.14")
    tools = os.path.join(home, "tools")
    if os.path.normcase(os.path.dirname(os.path.abspath(sys.executable))) == os.path.normcase(tools):
        return
    if not os.path.isfile(os.path.join(tools, "python.exe")):
        if os.environ.get("REFIT_NO_AUTOINSTALL") or not install_python(home):
            return
    import subprocess

    name = os.path.basename(sys.executable).lower()
    exe = os.path.join(tools, "pythonw.exe" if name.startswith("pythonw") else "python.exe")
    env = dict(os.environ, PYTHONNOUSERSITE="1")  # the system's packages stay out
    env.pop("PYTHONHOME", None)
    env.pop("PYTHONPATH", None)
    close_notice()
    sys.exit(subprocess.run([exe, *sys.orig_argv[1:]], env=env).returncode)


def install_python(home: str) -> bool:
    """Python.org's NuGet package (a complete Python in a zip), unpacked in `home`."""
    import shutil
    import subprocess
    import urllib.request
    import zipfile

    ver = "3.14.11"
    part = home + ".part"  # renamed last: a half-done install is redone
    wait_notice()
    print(f"[deps] installing Python {ver} in {home}", flush=True)
    try:
        shutil.rmtree(part, ignore_errors=True)
        os.makedirs(part)
        package = os.path.join(part, "python.nupkg")
        urllib.request.urlretrieve(f"https://api.nuget.org/v3-flatcontainer/python/{ver}/python.{ver}.nupkg", package)
        with zipfile.ZipFile(package) as z:
            z.extractall(part)
        os.remove(package)
        exe = os.path.join(part, "tools", "python.exe")
        if subprocess.run([exe, "-I", "-m", "ensurepip"]).returncode:
            raise OSError("ensurepip failed")
        shutil.rmtree(home, ignore_errors=True)
        os.rename(part, home)
    except (OSError, zipfile.BadZipFile) as ex:
        print(f"[deps] Python install failed ({ex}), using the system's", flush=True)
        return False
    return True


def use_repo_ocp() -> None:
    """OpenCascade and the exact VTK it links against live in .deps/ inside the
    repo and are loaded first: whatever pip does to the system's packages cannot
    break OCP. PyPI is asked once a day for a newer cadquery-ocp, which replaces
    the current one only if it imports."""
    root = os.path.join(ROOT, ".deps")
    deps = os.environ.get("REFIT_OCP_DIR")  # children: same version as the parent
    if not deps or not os.path.isdir(deps):
        deps = newest_ocp(root)
        stamp = os.path.join(root, "checked")
        fresh = os.path.isfile(stamp) and time.time() - os.path.getmtime(stamp) < 86400
        if not os.environ.get("REFIT_NO_AUTOINSTALL") and not (deps and fresh):
            deps = update_ocp(root) or deps
    if deps:
        os.environ["REFIT_OCP_DIR"] = deps
        sys.path.insert(0, deps)


def newest_ocp(root: str) -> Optional[str]:
    """The highest version completely installed in .deps/, if any."""
    found = []
    for name in os.listdir(root) if os.path.isdir(root) else []:
        if name.startswith("ocp-") and os.path.isfile(os.path.join(root, name, "installed")):
            found.append((tuple(int(n) for n in re.findall(r"\d+", name)), name))
    return os.path.join(root, max(found)[1]) if found else None


def update_ocp(root: str) -> Optional[str]:
    """Installs PyPI's latest cadquery-ocp in .deps/ and returns its folder;
    None when offline, or when it does not install or import."""
    import glob
    import importlib
    import json
    import subprocess
    import urllib.request

    try:
        with urllib.request.urlopen("https://pypi.org/pypi/cadquery-ocp/json", timeout=5) as r:
            ver = json.load(r)["info"]["version"]
    except (OSError, ValueError, KeyError):
        return None
    os.makedirs(root, exist_ok=True)
    open(os.path.join(root, "checked"), "w").close()
    deps = os.path.join(root, "ocp-" + ver)
    if os.path.isfile(os.path.join(deps, "installed")):
        return deps
    if os.path.isfile(os.path.join(deps, "broken")):
        return None
    wait_notice()
    print(f"[deps] installing OpenCascade {ver} and VTK in {deps}", flush=True)
    exe = sys.executable
    if os.path.basename(exe).lower() == "pythonw.exe":  # .pyw: no console
        exe = os.path.join(os.path.dirname(exe), "python.exe")

    def run(*args):
        return subprocess.run([exe, *args]).returncode == 0

    def pip(*pkgs):
        return run("-m", "pip", "install", "--no-deps", "--upgrade", "--target", deps, *pkgs)

    ok = pip("cadquery-ocp==" + ver)
    if ok:  # its own exact pins: the proxy package and vtk
        pins = []
        for meta in glob.glob(os.path.join(deps, "cadquery_ocp-*.dist-info", "METADATA")):
            with open(meta, encoding="utf-8") as f:
                pins += re.findall(r"^Requires-Dist: ([\w-]+==[\d.]+)\s*$", f.read(), re.M)
        ok = not pins or pip(*pins)
    if not ok:  # network or disk: tried again tomorrow
        print("[deps] install in .deps failed", flush=True)
        return None
    if not run("-c", "import sys; sys.path.insert(0, sys.argv[1]); import OCP.OCP", deps):
        open(os.path.join(deps, "broken"), "w").close()
        print(f"[deps] OpenCascade {ver} does not import, not used", flush=True)
        return None
    open(os.path.join(deps, "installed"), "w").close()  # written last
    importlib.invalidate_caches()
    return deps


def ensure_dependencies() -> None:
    """Startup check: pip-installs every missing package, all of them needed
    (pymeshlab = mesh repair, numba = speed of the CAD-face reading, pywebview =
    viewer window). Runs before the first third-party import.
    REFIT_NO_AUTOINSTALL=1 only reports what is missing."""
    import importlib.util
    import subprocess

    required = {"numpy": "numpy", "scipy": "scipy", "OCP": "cadquery-ocp", "numba": "numba",
                "pymeshlab": "pymeshlab", "webview": "pywebview"}

    def missing():
        return [p for m, p in required.items() if importlib.util.find_spec(m) is None]

    req = missing()
    if not req:
        return
    if os.environ.get("REFIT_NO_AUTOINSTALL"):
        sys.exit("Missing dependencies: pip install " + " ".join(req))
    wait_notice()
    print(f"[deps] installing packages: {' '.join(req)}", flush=True)
    exe = sys.executable
    if os.path.basename(exe).lower() == "pythonw.exe":  # .pyw: no console
        exe = os.path.join(os.path.dirname(exe), "python.exe")
    if subprocess.run([exe, "-m", "pip", "install", *req]).returncode:
        sys.exit("Could not install: pip install " + " ".join(req))
    importlib.invalidate_caches()
    if missing():
        sys.exit("Missing dependencies after install: " + " ".join(missing()))


# ⚠️ ONE BLAS THREAD PER PROCESS. numpy's OpenBLAS starts a thread per core
# for every product and solve, and on this code's small systems (B-spline
# grids of a few hundred poles) the threads cost more than the arithmetic:
# a 324x324 solve took 67 ms instead of 0.8, and fit_free's solves were 18 s
# of test15's serial segmentation. With -j the workers each opened 24 more
# threads on cores already busy. The parallelism is the worker processes'.
# Set before numpy is imported (the workers inherit it).
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

use_repo_python()
use_repo_ocp()
ensure_dependencies()
close_notice()
