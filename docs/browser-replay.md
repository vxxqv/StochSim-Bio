# Reproduce the browser replay

The viewer replays six recorded trajectories for a synthetic reversible reaction. Every molecule starts in A. A switches to B at per-molecule rate 0.55, and B switches to A at per-molecule rate 0.35. The Python engine runs each case to model time 16 using NumPy's default random generator with seeds 7, 23 and 51.

The displayed B count holds its new value immediately after each event and remains constant until the next event. The complementary A count equals the total minus B. The dashed expected count is an average over possible runs, computed as `total * 0.55 / 0.90 * (1 - exp(-0.90 * t))`. The selected path's mean weights event states by the duration they occupy. [Timeline statistics](statistics.md)

## Rebuild or preview

Use Python 3.14 and the versions used to generate the reference file.

```sh
python -m pip install numpy==2.5.0 matplotlib==3.10.7
python -B scripts/build_browser_data.py
python -B scripts/build_browser_data.py --check
python -m http.server --directory site 8000
```

Open `http://localhost:8000/`. JSON contains each initial state and subsequent event. Event times are rounded to nine decimal places for display and CSV export. Time-weighted means are calculated from the engine's internal event times before rounding. The model endpoint is stored separately, so the final event time can be less than 16.

The browser replays the stored data. The [Python CLI](../README.md#install-and-run) runs the original educational example and can export its own CSV.
