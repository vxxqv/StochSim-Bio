# StochSim-Bio

[Project overview and example output](https://vxxqv.github.io/#stochsim-bio)

StochSim-Bio is a Python-based computational simulation project that examines how stochastic biological noise affects molecule populations in biochemical reaction systems. The project uses the Gillespie Stochastic Simulation Algorithm to model reactions as random molecular events rather than smooth deterministic changes, which allows the simulation to represent the variability that occurs in real biological systems. In the current version, the model simulates a basic gene-expression network involving mRNA transcription, protein translation and molecular degradation. The simulation then measures how these molecule counts fluctuate over time and uses values such as mean population, variance, Fano factor and autocorrelation to understand the amount of biological noise present in the system. Overall, this project provides a foundation for modelling more complex biological signalling pathways and helps show how random molecular changes can alter the accuracy and stability of simulated biological measurements.

## Run the example

Install NumPy and Matplotlib with `python -m pip install numpy matplotlib`, then run `python Simulation.py`. See the [included plot](Molecule%20Count.png) for a saved example.

## License

The [MIT License](LICENSE) covers simulation code and its software documentation.
