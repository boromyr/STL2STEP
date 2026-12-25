# Refit

**Convert triangle meshes (STL) into clean, analytic CAD models (STEP).**

[![Python 3.9+](https://img.shields.io/badge/python-3.9%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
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

Refit needs Python 3.9 or later.

```bash
git clone https://github.com/boromyr/STL2STEP.git
cd STL2STEP
pip install cadquery-ocp numpy scipy
pip install pymeshlab numba pywebview   # optional, recommended
```

| Optional package | What it adds |
| --- | --- |
| `pymeshlab` | Automatic mesh repair |
| `numba` | Reading the original CAD faces from STL files that keep them ([details](#how-it-works)) |
| `pywebview` | The viewer in its own window, instead of the browser |

Refit installs any missing package with pip when it starts, optional ones included. Set
`REFIT_NO_AUTOINSTALL=1` to turn this off.

> [!TIP]
> If `import OCP` fails with "DLL load failed", install the matching version of VTK:
> `pip install vtk==9.6.2`.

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
| `--report` | Write a report with the outcome of every region |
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
| [`refit.py`](refit.py) | The converter |
| [`viewer/`](viewer), [`Refit Viewer.pyw`](Refit%20Viewer.pyw) | Desktop viewer and its launcher |
| [`tools/`](tools) | Quality checks, CAD comparison and analysis scripts |
| [`test/`](test) | Example meshes |
| [`docs/technical.md`](docs/technical.md) | Technical reference |

Run the unit tests with `python tools/test_geometry.py`.

## License

Released under the [MIT License](LICENSE).
