---
name: feasst
description: Run Monte Carlo simulations of molecules, colloids and coarse-grained models with FEASST (NIST). Use for canonical (NVT), isothermal-isobaric (NPT), grand canonical (GCMC) or Gibbs ensembles, vapor-liquid equilibria, adsorption and confinement, second virial coefficients, and free energies by flat histogram (Wang-Landau, transition matrix).
---

# Monte Carlo simulations with FEASST

FEASST is free software, developed and maintained at NIST with public releases since 2017. Its license has no copyleft
and allows commercial use, with acknowledgment of NIST (https://feasst.nist.gov/LICENSE.html).
A simulation is a short text script, run by a compiled executable or from Python.
Documentation: https://feasst.nist.gov

## Install

```
python3 -m venv ~/feasst; source ~/feasst/bin/activate
pip install feasst
feasst --version
```

Linux x86_64 installs a prebuilt wheel. macOS builds from source and needs a C++ compiler and CMake.
On Windows, use WSL.

## Steps

1. Find the tutorial closest to the request in the table below, and start from its script.
2. Look up classes and arguments instead of guessing their names. These commands match the installed version:
   `feasst-menu --search "cell list"` and `feasst-menu --doc TrialTranslate`.
   `--search` also finds the particle files that are installed (e.g., `feasst-menu --search water`).
3. First reproduce a known result with the same model and method, then change to the requested conditions.
4. Report averages with their uncertainty, and what they were compared with.

## Script format

Each line is the name of a class, followed by `argument=value` pairs. Lines that begin with `#` are comments.
The order is `MonteCarlo`, `RandomMT19937`, `Configuration`, `Potential`, `ThermoParams`, `Metropolis` or
`FlatHistogram`, then trials (`Trial*`), analysis and `Run`.
A value that begins with `/feasst` refers to the installation directory, e.g., `/feasst/particle/spce.txt`.
Run with `feasst < script.txt`, or from Python with `feasst.parse(mc, script)` without the `MonteCarlo` line.
Misspelled names stop the simulation with a message that names the problem.

## Example: energy of a Lennard-Jones fluid (NVT)

This takes seconds, and compares with the NIST Standard Reference Simulation Website (SRSW),
https://mmlapps.nist.gov/srs/LJ_PURE/mc.htm

```bash
cat > nvt.txt << 'EOF'
MonteCarlo
RandomMT19937 seed=1572362164
# 500 particles at density 0.003: side length = (500/0.003)^(1/3)
Configuration cubic_side_length=55.03212081491043 particle_type=lj:/feasst/particle/lj_new.txt
Potential Model=LennardJones VisitModel=VisitModelCell min_length=max_cutoff
Potential VisitModel=LongRangeCorrections
# beta=1/T for T=0.9. The chemical potential is only used by TrialAdd below.
ThermoParams beta=1.1111111111111112 chemical_potential=-1
Metropolis
TrialTranslate weight=1 tunable_param=2 tunable_target_acceptance=0.2
CheckEnergy trials_per_update=1e4 decimal_places=8
# Initialize: this TrialAdd is removed when Run ends
Run until_num_particles=500 particle_type=lj Trial=TrialAdd
# Equilibrate: adjust the maximum displacement, then stop
Tune
Run num_trials=1e5
Remove name=Tune
# Production
Log trials_per_write=1e4 output_file=nvt.csv
Energy trials_per_write=1e4 output_file=nvt_en.csv
Run num_trials=1e6
EOF
feasst < nvt.txt > nvt.log
```

```python
import math
import pandas as pd
en = pd.read_csv('nvt_en.csv')
energy, stdev = en['average'][0]/500, en['block_stdev'][0]/500
print('U/N =', energy, '+/-', stdev, 'reference: -0.029787 +/- 0.0000321')
assert abs(energy + 0.029787) < 4*math.sqrt(stdev**2 + 0.0000321**2)
```

## Example: grand canonical flat histogram

One simulation gives the probability of each number of particles. Reweighting then gives the results at other
chemical potentials, including vapor-liquid equilibrium. This small range of 0 to 5 particles takes seconds.
Compare with https://mmlapps.nist.gov/srs/LJ_PURE/eostmmc.htm

```bash
cat > gcmc.txt << 'EOF'
MonteCarlo
RandomMT19937 seed=123
Configuration cubic_side_length=8 particle_type=lj:/feasst/particle/lj_new.txt
Potential Model=LennardJones
Potential VisitModel=LongRangeCorrections
ThermoParams beta=0.6666666666666666 chemical_potential=-2.352321
Metropolis
TrialTranslate weight=0.25 tunable_param=1
CheckEnergy trials_per_update=1e5 decimal_places=6
# Initialize and equilibrate with 3 particles, then stop adjusting the maximum displacement
Run until_num_particles=3 particle_type=lj Trial=TrialAdd
Tune
Run num_trials=1e5
Remove name=Tune
# Production
FlatHistogram Macrostate=MacrostateNumParticles width=1 min=0 max=5 Bias=TransitionMatrix min_sweeps=50
TrialTransfer weight=1 particle_type=lj
CriteriaUpdater trials_per_update=1e5
CriteriaWriter trials_per_write=1e5 output_file=gcmc_fh.csv
Energy trials_per_write=1e5 output_file=gcmc_en.csv multistate=true
Run until=complete
EOF
feasst < gcmc.txt > gcmc.log
```

```python
import pandas as pd
from feasst import macrostate_distribution
# ln(probability of N / probability of N-1) for N=1 to 5
reference = [4.6701970, 3.9870613, 3.5913915, 3.3132832, 3.0999600]
fh = pd.read_csv('gcmc_fh.csv', comment='#')
for num, ref in enumerate(reference, start=1):
    value, stdev = fh['delta_ln_prob'][num], fh['delta_ln_prob_stdev'][num]
    print(num, value, '+/-', stdev, 'reference:', ref)
    assert abs(value - ref) < 4*stdev
# Reweight to another chemical potential: the argument is the change of beta*mu
lnpi = macrostate_distribution.MacrostateDistribution('gcmc_fh.csv')
print('average number of particles', lnpi.reweight(-1).average_macrostate())
```

For a real system, the maximum number of particles must be large enough that its probability is negligible
(for vapor-liquid equilibrium, beyond the liquid peak), and the range is split among processors. Use the script of tutorial 4
below, which does both. Then `lnpi.equilibrium()` reweights to coexistence and `vapor, liquid = lnpi.split()`
gives the two phases ([analysis](https://feasst.nist.gov/plugin/flat_histogram/tutorial/tutorial_03_reweight_phase_separation.html)).

## Mistakes that give wrong results without an error

- **Units.** `beta` is an inverse energy, not a temperature. Length and energy units are those of the particle file.
  With charges (`Ewald`, `Coulomb`, ...), energy must be in kJ/mol, length in Angstroms and `beta` in mol/kJ:
  beta = 1/(0.008314462618*T) with T in K. `chemical_potential` is an energy, `pressure` is an energy per volume.
- **Tuning during production.** `Tune` changes trials and breaks detailed balance. Remove it before production.
- **Unbalanced trials.** `TrialAdd` without `TrialRemove` only initializes. Use `TrialTransfer` for the grand canonical ensemble.
- **Averages from `Log`.** `Log` has instantaneous values. Use `Energy`, `Density`, `NumParticles` or `Volume`,
  which write `average` and `block_stdev`.
- **Too little sampling.** Use `block_stdev` (not `stdev`) as the uncertainty. Check that results do not change with run length,
  initial configuration and seed. For flat histogram, check `num_sweeps` in the file of `CriteriaWriter`.
- **Cutoffs.** Long-range corrections, cutoff and shift change results. Use the same as the reference.
- Keep `CheckEnergy`, which stops the simulation if the energy drifts from a full calculation.

## Tutorials by task

Pages are in https://feasst.nist.gov/ . Those marked * are checked against published or NIST reference values.
All tutorials: https://feasst.nist.gov/tutorial/README.html

| Task | Page | Main classes |
|---|---|---|
| First simulation, NVT * | tutorial/tutorial.html | Metropolis, TrialTranslate |
| Many conditions, restarts, SLURM * | tutorial/launch.html | Checkpoint |
| NPT | plugin/monte_carlo/tutorial/tutorial_1_lj_npt.html | TrialVolume |
| SPC/E water, NVT * | plugin/charge/tutorial/tutorial_1_spce_nvt.html | Ewald, TrialParticlePivot |
| Grand canonical in parallel (tutorial 4) * | plugin/flat_histogram/tutorial/tutorial_04_lj_tm_parallel.html | FlatHistogram, WLTM, TrialTransfer |
| SPC/E water, grand canonical * | plugin/flat_histogram/tutorial/tutorial_05_spce_tm_parallel.html | FlatHistogram, Ewald |
| Vapor-liquid equilibrium, low temperature * | plugin/flat_histogram/tutorial/tutorial_10_wltm_lowt.html | WLTM, TrialGrow |
| Alkanes, TraPPE * | plugin/flat_histogram/tutorial/tutorial_11_trappe_alkane.html | TrialGrow |
| Gibbs ensemble * | plugin/gibbs/tutorial/tutorial_1_lj_gibbs.html | TrialGibbsParticleTransfer, TrialGibbsVolumeTransfer |
| Gibbs ensemble, alkanes * | plugin/gibbs/tutorial/tutorial_2_trappe_gibbs.html | TrialGrow |
| Mixtures | plugin/flat_histogram/tutorial/tutorial_14_binary.html | TrialMorph |
| Adsorption in a framework (CO2 in ZIF-8) | plugin/confinement/tutorial/tutorial_2_co2_zif8.html | FlatHistogram, Ewald |
| Second virial coefficient * | plugin/mayer/tutorial/tutorial_0_square_well.html | MayerSampling, RefPotential |
| Protein second virial coefficient, all-atom | plugin/mayer/tutorial/tutorial_8_b2_pdb.html | MayerSampling |
| Patchy particles | plugin/flat_histogram/tutorial/tutorial_09_kf_tm_parallel.html | VisitModelInnerPatch |
| Tabulated potential * | plugin/models/tutorial/tutorial_1_lj_table.html | TablePotential |
| New model or analysis in C++ | plugin/example/README.html | ModelExample, AnalyzeExample |

Particle files (geometry and parameters): https://feasst.nist.gov/particle/README.html

## Cite

Hatch HW, Siderius DW, Shen VK (2024) J. Chem. Phys. 161:092501, https://doi.org/10.1063/5.0224283,
and the original papers of the models and methods used.
