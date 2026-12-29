# Refit

**Convert triangle meshes (STL) into clean, analytic CAD models (STEP).**

[![Python 3.14](https://img.shields.io/badge/python-3.14-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![Geometry kernel: OpenCascade](https://img.shields.io/badge/kernel-OpenCascade-orange)](https://github.com/CadQuery/OCP)

Refit rebuilds the CAD surfaces behind a mesh. Flat regions become planes, holes become cylinders,
fillets and chamfers get their exact surface, and free-form areas become B-splines. The result is a
closed solid that you can open in any CAD program, in place of thousands of triangles.

| Input: STL mesh | Output: STEP solid |
| :---: | :---: |
| ![Triangle mesh of test15](docs/before.webp) | ![STEP solid rebuilt from test15](docs/after.webp) |
| **36,102 triangles** | **88 faces** |

<sub>[`test/test15.STL`](test/test15.STL), 31 × 44 × 47 mm. The output has 43 planes, 11 cylinders and
34 B-spline surfaces. Its largest deviation from the mesh is 0.013 mm.</sub>

## Contents

- [Features](#features)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Command-line options](#command-line-options)
- [Viewer](#viewer)
- [How it works](#how-it-works)
- [Repository layout](#repository-layout)
- [License](#license)

## Features

- **Verified output.** Every change is local and checked at once: the solid must stay closed and
  valid, and its area and volume must match the mesh. A change that fails the check is undone.
- **Feature recognition.** Holes, fillets, chamfers, countersinks, spheres, bosses, threads, and
  embossed or engraved text.
- **Tight tolerances.** The tolerance is chosen from the size of the part and the noise of the mesh.
  The bundled tools measure the actual deviation.
- **Mesh repair.** Small holes, duplicate or degenerate triangles, non-manifold edges and
  inconsistent orientation are fixed before the conversion.
- **Desktop viewer.** Compare the mesh, the converted model and the original CAD, and correct
  individual faces by hand.
- **Parallel and reproducible.** The work is split over several processes, and the result does not
  depend on how many you use.

## Installation

```bash
git clone https://github.com/boromyr/STL2STEP.git
cd STL2STEP
```

No `git`? Use **Code > Download ZIP** on GitHub and unpack it.

Then follow your system. On the first start Refit downloads what it needs, which can take several
minutes: wait for it to finish. Later starts need no download.

### Windows

1. Install any Python 3.10 or newer from [python.org](https://www.python.org/downloads/).
2. Double-click `Refit Viewer.pyw`, or convert from a terminal in the project folder:

   ```powershell
   python refit.py test/test0.stl
   ```

That is all. Refit downloads its own Python 3.14, OpenCascade and the other packages into `.deps/`
inside the project and always runs on them, so you can upgrade the system's Python to any version.
The installed Python only starts it. A console window shows the progress of the download.

### Linux

Refit runs on the system's Python: use **3.14**, in a virtual environment.

```bash
python3.14 -m venv .venv
source .venv/bin/activate
python refit.py test/test0.stl     # installs the packages on the first run
python viewer/server.py            # the viewer
```

The viewer opens in the browser. For its own window, run `pip install "pywebview[qt]"`.

### macOS

Install Python **3.14** from [python.org](https://www.python.org/downloads/macos/) or with
`brew install python@3.14`, then:

```bash
python3.14 -m venv .venv
source .venv/bin/activate
python refit.py test/test0.stl     # installs the packages on the first run
python viewer/server.py            # the viewer
```

In later sessions on Linux and macOS, run `source .venv/bin/activate` first.

> [!NOTE]
> Linux and macOS have not been tested.

### What gets installed

| Package | What it is for |
| --- | --- |
| `cadquery-ocp`, `vtk` | OpenCascade, the geometry kernel. Kept in `.deps/` and updated to the latest release |
| `numpy`, `scipy` | Numerics |
| `pymeshlab` | Automatic mesh repair |
| `numba` | Speed: reading the original CAD faces from STL files that keep them ([details](#how-it-works)) |
| `pywebview` | The viewer in its own window, instead of the browser |

Set `REFIT_NO_AUTOINSTALL=1` to turn all downloads off. To start over, delete the `.deps/` folder.

## Quick start

Convert one of the example meshes:

```bash
python refit.py test/test0.stl
```

The result is written next to the input, as `test/test0.step`. Use `-o` to choose another path.

Then check it against the mesh (deviation, validity, face and edge types):

```bash
python tools/qa.py test/test0.stl test/test0.step
```

## Command-line options

The defaults suit most parts. These are the options you are most likely to need:

| Option | Description |
| --- | --- |
| `-o FILE` | Output file (default: the input's name with `.step`) |
| `--tol TOL` | Largest distance, in mm, between a mesh vertex and its surface (default: automatic) |
| `-j N` | Number of worker processes (default: up to 8) |
| `--close-holes N` | Close mesh holes of up to `N` edges (default: 10; `0` closes none) |
| `--no-contours` | Convert once, without looking for the original CAD faces |
| `--hints FILE` | Apply the face corrections saved by the viewer |
| `--report` | Write a report with the outcome of every region (`temp/<name>_report.txt`) |
| `--check` | Check the environment and exit |

Run `python refit.py --help` for the full list.

## Viewer

Double-click `Refit Viewer.pyw`, or run:

```bash
python viewer/server.py
```

Pick a mesh, convert it and inspect the result. Faces are coloured by surface type, and hovering over
a face shows its type, dimensions and area.

### Correcting faces by hand

If a surface comes out in several pieces, you can tell Refit what it is:

1. Press **Fix faces** (<kbd>E</kbd>) on the converted model.
2. Click one of the pieces. The selection grows to similar neighbours;
   <kbd>Shift</kbd>+click adds or removes a single face.
3. Choose the surface type: Auto, Plane, Cylinder, Cone, Torus, Sphere, Tube or Free-form.
4. Press **Build** to convert again.

The corrections are saved next to the mesh as `<name>.hints.json`.

Whatever else a conversion writes (report, log, contour hints, intermediate models) goes in a `temp` folder beside the output; it can be deleted.

## How it works

1. **Check and repair** the mesh.
2. **Merge** coplanar triangles into planar faces.
3. **Recognise** curved regions and replace each one with its analytic surface, or with a B-spline
   where no simple surface fits.
4. **Clean up** the edges, turning polylines into exact arcs where they lie on one.
5. **Write** the STEP file and read it back to confirm that it is valid.

Whatever cannot be converted safely stays as triangles, so the output is always consistent with the
input.

Some CAD programs, such as Fusion and Inventor, write STL triangles in an order that reveals which
face each one came from. Refit recognises that order and rebuilds the original faces one by one. Any
other mesh is converted a second time if the first pass left faces in pieces, to rejoin them.

The [technical reference](docs/technical.md) covers the phases, tolerances and output in depth.

## Repository layout

| Path | Contents |
| --- | --- |
| [`refit.py`](refit.py) | The command, with the full guide in its docstring |
| [`refit/`](refit) | The converter's code, one module per stage |
| [`viewer/`](viewer), [`Refit Viewer.pyw`](Refit%20Viewer.pyw) | Desktop viewer and its launcher |
| [`tools/`](tools) | Quality checks, CAD comparison and analysis scripts |
| [`test/`](test) | Example meshes |
| [`docs/technical.md`](docs/technical.md) | Technical reference |

Run the unit tests with `python tools/test_geometry.py`.

## License

Released under the [MIT License](LICENSE).
