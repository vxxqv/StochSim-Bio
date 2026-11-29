# Changelog

## v0.3.0

- Replay six seeded paths from the Python simulator in the browser. Change the starting population or seed, pause at any time, and compare the recorded count with its analytical mean.
- Download the exact saved events as CSV or all six trajectories as one JSON file.
- Rebuild the browser fixture with pinned Python dependencies. CI verifies the event data and tests keyboard interaction, reduced motion, forced colors, and downloads in Chromium.

## v0.2.0

- Correct higher-order reaction propensities and use integer molecule counts. Reaction selection skips disabled reactions at the zero-quantile boundary.
- Weight the CLI population summary by time spent in each state, including the final holding interval.
- Add seed, duration, CSV, plot and headless options. CI runs analytic regression and CLI tests on three operating systems.

## v0.1.0

Publish the existing Gillespie simulation, add tested local run instructions and show the saved molecule-count plot. The project-authored software is available under the MIT License.
