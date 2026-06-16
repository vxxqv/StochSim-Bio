import numpy as np
import re
import matplotlib.pyplot as plt

class Reaction:
    def __init__(self, reactants, products, rate):
        self.reactants = reactants
        self.products = products
        self.rate = rate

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
        left = parts[0].strip()
        right = parts[1].strip()
        
        reactants = self._parse_side(left)
        products = self._parse_side(right)
        
        return Reaction(reactants, products, rate)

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
            
            idx = self._get_species_index(name)
            counts[idx] = counts.get(idx, 0) + count
            
        return counts

    def build_stoichiometry_matrix(self, reactions):
        num_species = len(self.species_indices)
        num_reactions = len(reactions)
        matrix = np.zeros((num_species, num_reactions))
        
        for r_idx, rxn in enumerate(reactions):
            for sp_idx, count in rxn.reactants.items():
                matrix[sp_idx, r_idx] -= count
            for sp_idx, count in rxn.products.items():
                matrix[sp_idx, r_idx] += count
                
        return matrix

class GillespieEngine:
    def __init__(self, parser, reactions, initial_state):
        self.parser = parser
        self.reactions = reactions
        self.stoichiometry = parser.build_stoichiometry_matrix(reactions)
        
        self.num_species = len(parser.species_indices)
        self.state = np.zeros(self.num_species, dtype=np.int64)
        for name, val in initial_state.items():
            idx = parser.species_indices[name]
            self.state[idx] = val

    def calculate_propensities(self, current_state):
        propensities = np.zeros(len(self.reactions))
        for idx, rxn in enumerate(self.reactions):
            a = rxn.rate
            for sp_idx, count in rxn.reactants.items():
                X = current_state[sp_idx]
                if count == 1:
                    a *= X
                elif count == 2:
                    a *= (X * (X - 1)) / 2.0
                else:
                    factor = 1.0
                    for i in range(count):
                        factor *= (X - i)
                    a *= factor / np.math.factorial(count)
            propensities[idx] = max(0.0, a)
        return propensities

    def simulate(self, max_time):
        time_points = [0.0]
        state_history = [self.state.copy()]
        
        current_time = 0.0
        current_state = self.state.copy()
        
        while current_time < max_time:
            propensities = self.calculate_propensities(current_state)
            a_total = np.sum(propensities)
            
            if a_total <= 0.0:
                break
                
            dt = -np.log(np.random.rand()) / a_total
            if current_time + dt > max_time:
                break
                
            r = np.random.rand() * a_total
            threshold = 0.0
            selected_reaction = 0
            
            for idx, p in enumerate(propensities):
                threshold += p
                if r <= threshold:
                    selected_reaction = idx
                    break
            
            current_state += self.stoichiometry[:, selected_reaction].astype(np.int64)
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

    def render_summary(self, analyzer, monitored_species):
        print("=" * 50)
        print("        Simulation Results       ")
        print("=" * 50)
        
        for name in monitored_species:
            stats = analyzer.calculate_statistics(name)
            print(f"\nSpecies: {name}")
            print(f"  Mean Population:  {stats['mean']:.2f}")
            print(f"  Variance:         {stats['variance']:.2f}")
            print(f"  Fano Factor (Noise): {stats['fano_factor']:.3f}")
            
        print("\n" + "=" * 50)

    def plot_trajectory(self, time_points, history, species_names):
        plt.figure(figsize=(10, 5))
        for name in species_names:
            idx = self.parser.species_indices[name]
            data = history[:, idx]
            plt.step(time_points, data, where="post", label=name)
        plt.xlabel("Time Steps")
        plt.ylabel("Molecule Count")
        plt.title("Stochastic Biochemical Kinetics Simulation")
        plt.grid(True, linestyle="--", alpha=0.5)
        plt.legend()
        plt.show()

if __name__ == "__main__":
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
    
    engine = GillespieEngine(parser, reactions, initial_populations)
    t, h = engine.simulate(max_time=15.0)
    
    analyzer = SimulationAnalyzer(parser, t, h)
    dashboard = ActiveDashboard(parser)
    
    dashboard.render_summary(analyzer, ["mRNA", "Protein"])
    dashboard.plot_trajectory(t, h, ["mRNA", "Protein"])
