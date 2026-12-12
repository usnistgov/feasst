# FEASST

The Free Energy and Advanced Sampling Simulation Toolkit (FEASST) is a free and open-source software to conduct molecular- and particle-based simulations with Monte Carlo methods.
New users can start with the [website](https://feasst.nist.gov/) ([DOI](https://doi.org/10.18434/M3S095)), [manuscript](https://doi.org/10.1063/5.0224283), [GitHub discussion](https://github.com/usnistgov/feasst/discussions) and a [five minute video](https://www.nist.gov/video/how-use-feasst-0255-monte-carlo-molecular-simulation-software).
Support FEASST with a [GitHub](https://github.com/usnistgov/feasst) star or [manuscript](https://doi.org/10.1063/5.0224283) citation!

## What FEASST is for

- Thermodynamic ensembles: [canonical](https://feasst.nist.gov/tutorial/tutorial.html), [isothermal-isobaric](https://feasst.nist.gov/plugin/monte_carlo/tutorial/tutorial_1_lj_npt.html), [grand canonical](https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_01_lj_gcmc.html), [Gibbs](https://feasst.nist.gov/plugin/gibbs/tutorial/tutorial_1_lj_gibbs.html)
- Free energies and vapor-liquid equilibria with flat histogram methods (Wang-Landau, transition matrix): [Lennard-Jones](https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_04_lj_tm_parallel.html), [SPC/E water](https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_05_spce_tm_parallel.html), [TraPPE alkanes](https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_11_trappe_alkane.html)
- Adsorption and confinement: [CO2 in ZIF-8](https://feasst.nist.gov/plugin/confinement/tutorial/tutorial_2_co2_zif8.html), [porous networks](https://feasst.nist.gov/plugin/confinement/tutorial/tutorial_1_wca_pore.html)
- Second virial coefficients: [square well](https://feasst.nist.gov/plugin/mayer/tutorial/tutorial_0_square_well.html), [proteins](https://feasst.nist.gov/plugin/mayer/tutorial/tutorial_8_b2_pdb.html)
- Colloids and coarse-grained proteins: [patchy particles](https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_09_kf_tm_parallel.html), [antibodies](https://feasst.nist.gov/plugin/mayer/tutorial/tutorial_4_cgmab.html)

Many tutorials check their results against published values or the [NIST Standard Reference Simulation Website](https://www.nist.gov/programs-projects/nist-standard-reference-simulation-website), including those for Lennard-Jones, SPC/E water, TraPPE alkanes and the square well.

## Maintenance and license

- Developed and maintained at the National Institute of Standards and Technology (NIST), a US federal agency, with public releases since 2017.
- The [NIST license](https://feasst.nist.gov/LICENSE.html) has no copyleft: FEASST may be used, modified and redistributed, including in commercial and closed-source software, free of charge. As a work of NIST employees it is considered to be in the public domain in the United States, and royalty-free rights are granted worldwide. It asks for acknowledgment of NIST and a notice on modified versions.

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

To find a class, argument or particle file without the interactive menu:

```bash
feasst-menu --search "cell list"
feasst-menu --doc TrialTranslate
```

AI agents can start from the [FEASST skill](https://feasst.nist.gov/SKILL.md), which is also installed in `feasst/.agents/skills/feasst/SKILL.md`.

## Documentation

See [feasst.nist.gov](https://feasst.nist.gov). View the documentation for this version with `feasst-menu`, or download it:

```bash
curl -OL https://github.com/usnistgov/feasst/releases/download/v0.26.0/feasst-0.26.0-html.tar.gz
tar -xf feasst-0.26.0-html.tar.gz
xdg-open feasst-0.26.0-html/index.html  # macOS: open, WSL: wslview
```
