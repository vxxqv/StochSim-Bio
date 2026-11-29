# StochSim-Bio

[Replay the trajectories in your browser](https://vxxqv.github.io/StochSim-Bio/) · [Project overview and example output](https://vxxqv.github.io/#stochsim-bio)

[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24664868.svg)](https://doi.org/10.5281/zenodo.24664868)

StochSim-Bio is a Python-based computational simulation project that examines how stochastic biological noise affects molecule populations in biochemical reaction systems. The project uses the Gillespie Stochastic Simulation Algorithm to model reactions as random molecular events rather than smooth deterministic changes, which allows the simulation to represent the variability that occurs in real biological systems. In the current version, the model simulates a basic gene-expression network involving mRNA transcription, protein translation and molecular degradation. The simulation then measures how these molecule counts fluctuate over time and uses values such as mean population, variance, Fano factor and autocorrelation to understand the amount of biological noise present in the system. Overall, this project provides a foundation for modelling more complex biological signalling pathways and helps show how random molecular changes can alter the accuracy and stability of simulated biological measurements.

## Install and run

Use Python 3.11 or newer.

```bash
python -m pip install -r requirements.txt
python Simulation.py
```

## Example output

The program prints the time-weighted mean count, variance, and Fano factor for each simulated species. It then opens a step plot of the trajectory. Supply a seed and keep the same NumPy version to replay a trajectory. The CSV stores the initial state and each event's time and resulting molecule counts.

```bash
python Simulation.py --duration 15 --seed 42 --csv trajectory.csv --plot trajectory.png --no-show
```

[Saved example plot](Molecule%20Count.png) · [How the summary is calculated](docs/statistics.md)

## Browser replay

Compare six trajectories from the Python engine for a synthetic reversible reaction. Switch the seed or population size, inspect the recorded counts through time, and export the selected events as CSV. The dashed curve shows the expected count over repeated runs. [Rebuild the browser data](docs/browser-replay.md)

## Tests

```bash
python -m unittest discover -s tests -v
```

The tests include a third-order reaction, a zero-weight transition, repeated seeded exports, and an exact time-weighted example. CI covers Python 3.11 and 3.14 on Linux, macOS, and Windows.

## License

The [MIT License](LICENSE) covers simulation code and its software documentation. [Private vulnerability reporting](SECURITY.md)
