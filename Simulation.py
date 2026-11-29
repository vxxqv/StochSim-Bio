import argparse
import csv
from math import comb, isfinite
from operator import index
from pathlib import Path
import re

import matplotlib.pyplot as plt
import numpy as np

class Reaction:
    def __init__(self, reactants, products, rate):
        self.reactants = reactants
        self.products = products
        self.rate = float(rate)
        if not isfinite(self.rate) or self.rate < 0:
            raise ValueError("Reaction rates must be finite and nonnegative.")

class ModelParser:
    def __init__(self):
        self.species_indices = {}
        self.index_species = {}

    def _get_species_index(self, name):
        if name not in self.species_indices:
            idx = len(self.species_indices)
            self.species_indices[name] = idx
            self.index_species[idx] = name
        return self.species_indices[name]

    def parse_equation(self, equation_str, rate):
        parts = equation_str.split("->")
        if len(parts) != 2:
            raise ValueError("A reaction equation must contain exactly one '->'.")
        left = parts[0].strip()
        right = parts[1].strip()
        
        reaction = Reaction({}, {}, rate)
        reactants = self._parse_side(left)
        products = self._parse_side(right)

        reaction.reactants = {self._get_species_index(name): count for name, count in reactants.items()}
        reaction.products = {self._get_species_index(name): count for name, count in products.items()}
        return reaction

    def _parse_side(self, side_str):
        if not side_str or side_str.lower() == "none":
            return {}
        
        tokens = re.split(r'\s*\+\s*', side_str)
        counts = {}
        
        for token in tokens:
            token = token.strip()
            match = re.match(r'^(\d*)\s*(.*)$', token)
            count_str, name = match.groups()
            count = int(count_str) if count_str else 1
            name = name.strip()
            if not name or name.lower() == "none" or count < 1:
                raise ValueError(f"Invalid reaction term: {token!r}.")
            
            counts[name] = counts.get(name, 0) + count
            
        return counts

    def build_stoichiometry_matrix(self, reactions):
        num_species = len(self.species_indices)
        num_reactions = len(reactions)
        matrix = np.zeros((num_species, num_reactions), dtype=np.int64)
        
        for r_idx, rxn in enumerate(reactions):
            for sp_idx, count in rxn.reactants.items():
                matrix[sp_idx, r_idx] -= count
            for sp_idx, count in rxn.products.items():
                matrix[sp_idx, r_idx] += count
                
        return matrix

class GillespieEngine:
    def __init__(self, parser, reactions, initial_state, *, rng=None):
        self.parser = parser
        self.reactions = reactions
        self.stoichiometry = parser.build_stoichiometry_matrix(reactions)
        self.rng = rng if rng is not None else np.random
        
        self.num_species = len(parser.species_indices)
        self.state = np.zeros(self.num_species, dtype=np.int64)
        for name, val in initial_state.items():
            idx = parser.species_indices[name]
            count = index(val)
            if count < 0:
                raise ValueError("Initial molecule counts must be nonnegative integers.")
            self.state[idx] = count

    def calculate_propensities(self, current_state):
        propensities = np.zeros(len(self.reactions))
        for idx, rxn in enumerate(self.reactions):
            populations = [(int(current_state[i]), count) for i, count in rxn.reactants.items()]
            if not rxn.rate or any(population < count for population, count in populations):
                continue
            a = rxn.rate
            for population, count in populations:
                a *= comb(population, count)
            if not isfinite(a):
                raise OverflowError("A reaction propensity exceeds floating-point range.")
            propensities[idx] = a
        return propensities

    def simulate(self, max_time):
        if not isfinite(max_time) or max_time < 0:
            raise ValueError("Maximum simulation time must be finite and nonnegative.")
        time_points = [0.0]
        state_history = [self.state.copy()]
        
        current_time = 0.0
        current_state = self.state.copy()
        
        while current_time < max_time:
            propensities = self.calculate_propensities(current_state)
            cumulative = np.cumsum(propensities)
            a_total = float(cumulative[-1]) if cumulative.size else 0.0
            if not isfinite(a_total):
                raise OverflowError("Combined reaction propensity exceeds floating-point range.")
            
            if a_total <= 0.0:
                break
                
            dt = self.rng.exponential() / a_total
            if current_time + dt <= current_time:
                raise OverflowError("Simulation time can no longer advance at this reaction rate.")
            if current_time + dt > max_time:
                break
                
            # A zero draw must skip zero-weight reactions.
            draw = min(self.rng.random() * a_total, np.nextafter(a_total, 0.0))
            selected_reaction = np.searchsorted(cumulative, draw, side="right")
            
            change = self.stoichiometry[:, selected_reaction]
            increased = change > 0
            if np.any(current_state[increased] > np.iinfo(np.int64).max - change[increased]):
                raise OverflowError("A molecule count exceeds the supported integer range.")
            current_state += change
            current_time += dt
            
            time_points.append(current_time)
            state_history.append(current_state.copy())
            
        return np.array(time_points), np.array(state_history)

class SimulationAnalyzer:
    def __init__(self, parser, time_points, history):
        self.parser = parser
        self.time = time_points
        self.history = history

    def calculate_statistics(self, species_name):
        idx = self.parser.species_indices[species_name]
        data = self.history[:, idx]
        
        mean_val = np.mean(data)
        variance_val = np.var(data)
        fano_factor = variance_val / mean_val if mean_val > 0 else 0
        
        return {
            "mean": mean_val,
            "variance": variance_val,
            "fano_factor": fano_factor
        }

    def calculate_time_weighted_statistics(self, species_name, duration):
        """Measure populations by their residence times over the stated interval."""
        times = np.asarray(self.time, dtype=float)
        if (not isfinite(duration) or duration <= 0 or times.size == 0
                or times[0] != 0 or times[-1] > duration or not np.all(np.isfinite(times))
                or np.any(np.diff(times) < 0)):
            raise ValueError("Provide ordered finite event times in a positive interval starting at zero.")
        species = self.parser.species_indices[species_name]
        population = self.history[:, species].astype(float)
        weights = np.diff(times, append=duration)
        mean = np.average(population, weights=weights)
        variance = np.average((population - mean) ** 2, weights=weights)
        return {"mean": mean, "variance": variance, "fano_factor": variance / mean if mean else 0.0}

    def compute_autocorrelation(self, species_name, max_lags=50):
        idx = self.parser.species_indices[species_name]
        data = self.history[:, idx].astype(np.float64)
        data_normalized = data - np.mean(data)
        
        if np.var(data) == 0:
            return np.zeros(max_lags)
            
        autocorr = np.correlate(data_normalized, data_normalized, mode='full')
        actual_lags = autocorr[autocorr.size // 2:]
        
        return actual_lags[:max_lags] / actual_lags[0]

class ActiveDashboard:
    def __init__(self, parser):
        self.parser = parser

    def render_summary(self, analyzer, monitored_species, *, duration=None):
        print("=" * 50)
        print("        Simulation Results       ")
        print("=" * 50)
        if duration is not None:
            print(f"Time-weighted population statistics over [0, {duration:g}]")
        
        for name in monitored_species:
            if duration is None:
                stats = analyzer.calculate_statistics(name)
            else:
                stats = analyzer.calculate_time_weighted_statistics(name, duration)
            print(f"\nSpecies: {name}")
            print(f"  Mean Population:  {stats['mean']:.2f}")
            print(f"  Variance:         {stats['variance']:.2f}")
            print(f"  Fano Factor (Noise): {stats['fano_factor']:.3f}")
            
        print("\n" + "=" * 50)

    def plot_trajectory(self, time_points, history, species_names, *, duration=None, destination=None, show=True):
        figure, axes = plt.subplots(figsize=(10, 5))
        if duration is not None and duration > time_points[-1]:
            time_points = np.append(time_points, duration)
            history = np.vstack((history, history[-1]))
        for name in species_names:
            idx = self.parser.species_indices[name]
            data = history[:, idx]
            axes.step(time_points, data, where="post", label=name)
        axes.set(xlabel="Time", ylabel="Molecule count", title="Stochastic molecule counts")
        axes.grid(True, linestyle="--", alpha=0.5)
        axes.legend()
        if destination is not None:
            figure.savefig(destination, dpi=150, bbox_inches="tight")
        if show:
            plt.show()
        plt.close(figure)

def main(argv=None):
    arguments = argparse.ArgumentParser(description="Simulate the bundled educational reaction network.")
    arguments.add_argument("--duration", type=float, default=15.0, help="simulation duration (default: 15)")
    arguments.add_argument("--seed", type=int, help="repeat the same trajectory within the same NumPy version")
    arguments.add_argument("--csv", type=Path, help="save initial and event molecule counts to this CSV")
    arguments.add_argument("--plot", type=Path, help="write the trajectory plot to this file")
    arguments.add_argument("--no-show", action="store_true", help="run without opening a plot window")
    options = arguments.parse_args(argv)
    if not isfinite(options.duration) or options.duration <= 0:
        arguments.error("--duration must be finite and positive")
    if options.seed is not None and options.seed < 0:
        arguments.error("--seed must be nonnegative")
    if options.csv is not None and options.plot is not None and options.csv.resolve() == options.plot.resolve():
        arguments.error("--csv and --plot must refer to different files")
    parser = ModelParser()
    
    raw_reactions = [
        ("None -> mRNA", 10.0),
        ("mRNA -> mRNA + Protein", 5.0),
        ("mRNA -> None", 1.0),
        ("Protein -> None", 0.2)
    ]
    
    reactions = [parser.parse_equation(eq, rate) for eq, rate in raw_reactions]
    
    initial_populations = {
        "mRNA": 0,
        "Protein": 0
    }
    
    rng = np.random.default_rng(options.seed)
    engine = GillespieEngine(parser, reactions, initial_populations, rng=rng)
    t, h = engine.simulate(max_time=options.duration)
    
    analyzer = SimulationAnalyzer(parser, t, h)
    dashboard = ActiveDashboard(parser)
    
    dashboard.render_summary(analyzer, ["mRNA", "Protein"], duration=options.duration)
    if options.csv is not None:
        with options.csv.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["time", *parser.species_indices])
            for time, counts in zip(t, h, strict=True):
                writer.writerow([time, *counts])
    if options.plot is not None or not options.no_show:
        dashboard.plot_trajectory(t, h, ["mRNA", "Protein"], duration=options.duration,
                                  destination=options.plot, show=not options.no_show)


if __name__ == "__main__":
    main()
