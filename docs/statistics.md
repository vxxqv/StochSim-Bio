# How StochSim-Bio summarizes a trajectory

The simulator records an initial state and then one snapshot after each reaction. A step plot holds the previous population until the next event. The population also remains at its last recorded value until the simulation's selected endpoint.

## Time-weighted summaries

For observation interval `[0, T]`, the weight of each snapshot is the duration before the next event or the final endpoint. The CLI reports the mean and variance weighted by those durations. The Fano factor is variance divided by mean when the mean is positive.

As a check, suppose a population is zero from time 0 to 1, four from 1 to 3, and zero from 3 to 5. The weights are 1, 2, and 2. The time-weighted mean is 8/5, the variance is 96/25, and the Fano factor is 12/5. The test suite checks each value.

The existing `calculate_statistics` and `compute_autocorrelation` Python methods work on event snapshots. Their spacing is one event. Use `calculate_time_weighted_statistics` for the residence-time summary.

## Reaction weights

The stochastic rate is multiplied by the number of distinct combinations of molecules available for each reactant. For example, with five molecules of A, the reaction `3A -> B` has ten possible triples. At rate two its propensity is twenty. It has zero propensity whenever fewer than three A remain. The engine preserves integer counts and samples reaction times and identities separately.
