# FEASST

The Free Energy and Advanced Sampling Simulation Toolkit (FEASST) is a free and open-source software to conduct molecular- and particle-based simulations with Monte Carlo methods.
New users can start with the [website](https://feasst.nist.gov/) ([DOI](https://doi.org/10.18434/M3S095)), [manuscript](https://doi.org/10.1063/5.0224283), [GitHub discussion](https://github.com/usnistgov/feasst/discussions) and a [five minute video](https://www.nist.gov/video/how-use-feasst-0255-monte-carlo-molecular-simulation-software).
Support FEASST with a [GitHub](https://github.com/usnistgov/feasst) star or [manuscript](https://doi.org/10.1063/5.0224283) citation!

## Quickstart

```bash
python3 -m venv ~/feasst; source ~/feasst/bin/activate  # or use existing env/conda
pip3 install feasst                                     # install
feasst-menu                                             # interactive tutorial
```

Or, with [pipx](https://pipx.pypa.io) or [uv](https://docs.astral.sh/uv/), which create the environment and put feasst and feasst-menu on your PATH: `pipx install feasst` or `uv tool install feasst`.

On Linux (x86_64) with Python 3.9 to 3.14, pip installs a prebuilt FEASST.
Elsewhere (e.g., macOS), pip builds FEASST from source, which needs a C++ compiler, CMake and the Python headers (e.g., `sudo apt install g++ cmake python3-dev python3-venv`) and takes a few minutes (`CMAKE_BUILD_PARALLEL_LEVEL=8 pip3 install feasst` is faster).
To build from source for your own processor, which may be faster: `CMAKE_ARGS="-DFEASST_ARCH=native" pip3 install --no-binary feasst feasst`.
For Windows, use WSL. For HPC, use `module avail/load`.

## Run

Write a simulation as a text script and run it with the `feasst` executable, or from Python with `feasst.parse`.
`feasst-menu` builds scripts interactively, and the [tutorials](https://feasst.nist.gov/) have many examples.

```bash
feasst < script.txt
```

## Documentation

See [feasst.nist.gov](https://feasst.nist.gov). View the documentation for this version with `feasst-menu`, or download it:

```bash
curl -OL https://github.com/usnistgov/feasst/releases/download/v0.25.22/feasst-0.25.22-html.tar.gz
tar -xf feasst-0.25.22-html.tar.gz
xdg-open feasst-0.25.22-html/index.html  # macOS: open, WSL: wslview
```
