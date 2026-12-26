from collections import Counter
import math
import numpy as np


class LigationRule:
    """X + Y -> XY, optionally catalyzed by C."""

    def __init__(self, x, y, catalyst, rate):
        self.x = x
        self.y = y
        self.catalyst = catalyst
        self.rate = rate

    @property
    def product(self):
        return self.x + self.y


class CleavageRule:
    """XY -> X + Y (splits polymer at split_idx)."""

    def __init__(self, polymer, split_idx, rate):
        self.polymer = polymer
        self.split_idx = split_idx
        self.rate = rate

    @property
    def products(self):
        return self.polymer[: self.split_idx], self.polymer[self.split_idx :]


class SimulationHistory:
    def __init__(self, times, counts, inflow_a, inflow_b):
        self.times = times
        self.counts = counts
        self.inflow_a = inflow_a
        self.inflow_b = inflow_b


def atom_counts(species_counts):
    """Return total (A, B) monomer atoms across all free and bound polymers."""
    total_a = sum(s.count("A") * n for s, n in species_counts.items())
    total_b = sum(s.count("B") * n for s, n in species_counts.items())
    return total_a, total_b


def _ligation_propensity(counts, rule):
    """Exact mass-action propensity for X + Y (+ C) -> XY (+ C)."""
    nx = counts[rule.x]
    if nx <= 0:
        return 0.0

    if rule.x == rule.y:
        if nx < 2:
            return 0.0
        pair_factor = 0.5 * nx * (nx - 1)
    else:
        ny = counts[rule.y]
        if ny <= 0:
            return 0.0
        pair_factor = nx * ny

    if rule.catalyst is None:
        return rule.rate * pair_factor

    nc = counts[rule.catalyst]
    if rule.catalyst == rule.x and rule.catalyst == rule.y:
        nc = max(0, nc - 2)
    elif rule.catalyst == rule.x or rule.catalyst == rule.y:
        nc = max(0, nc - 1)

    if nc <= 0:
        return 0.0
    return rule.rate * pair_factor * nc


class ChemostatReactor:
    """Exact Gillespie SSA for a string-rewriting polymer chemostat."""

    def __init__(self, ligations, cleavages, dilution_rate, inflow_schedule,
                 schedule_breakpoints=None, seed=42):
        self.ligations = list(ligations)
        self.cleavages = list(cleavages)
        self.dilution_rate = dilution_rate
        self.inflow_schedule = inflow_schedule
        self.breakpoints = sorted(schedule_breakpoints or [])
        self.rng = np.random.default_rng(seed)

        # Collect all tracked species for clean history arrays
        species = {"A", "B"}
        for r in self.ligations:
            species.update([r.x, r.y, r.product])
            if r.catalyst:
                species.add(r.catalyst)
        for c in self.cleavages:
            p1, p2 = c.products
            species.update([c.polymer, p1, p2])
        self.species_list = sorted(species)

    def run(self, initial_counts, t_max, sample_dt=0.25):
        counts = Counter({s: int(initial_counts.get(s, 0)) for s in self.species_list})
        t = 0.0
        next_sample = 0.0
        bp_idx = 0
        while bp_idx < len(self.breakpoints) and self.breakpoints[bp_idx] <= t:
            bp_idx += 1

        times_out = []
        counts_out = {s: [] for s in self.species_list}
        inflow_a_out = []
        inflow_b_out = []

        def record(current_t, phi_a, phi_b):
            times_out.append(current_t)
            for s in self.species_list:
                counts_out[s].append(counts[s])
            inflow_a_out.append(phi_a)
            inflow_b_out.append(phi_b)

        phi_a, phi_b = self.inflow_schedule(t)
        record(0.0, phi_a, phi_b)
        next_sample += sample_dt

        n_lig = len(self.ligations)
        n_clv = len(self.cleavages)
        n_sp = len(self.species_list)
        # Channel layout: [inflow_A, inflow_B, ligations..., cleavages..., washouts...]
        propensities = np.zeros(2 + n_lig + n_clv + n_sp, dtype=np.float64)

        while t < t_max:
            phi_a, phi_b = self.inflow_schedule(t)
            propensities[0] = max(0.0, phi_a)
            propensities[1] = max(0.0, phi_b)

            idx = 2
            for r in self.ligations:
                propensities[idx] = _ligation_propensity(counts, r)
                idx += 1

            for c in self.cleavages:
                propensities[idx] = c.rate * counts[c.polymer]
                idx += 1

            for s in self.species_list:
                propensities[idx] = self.dilution_rate * counts[s]
                idx += 1

            total_rate = float(propensities.sum())
            next_bp = self.breakpoints[bp_idx] if bp_idx < len(self.breakpoints) else t_max
            horizon = min(next_bp, t_max)

            if total_rate <= 0.0:
                while next_sample <= horizon + 1e-12:
                    record(next_sample, phi_a, phi_b)
                    next_sample += sample_dt
                t = horizon
                if bp_idx < len(self.breakpoints) and abs(t - self.breakpoints[bp_idx]) < 1e-12:
                    bp_idx += 1
                continue

            u1 = max(self.rng.random(), 1e-15)
            tau = -math.log(u1) / total_rate

            # Exact handling of piecewise-constant inflow breakpoints (memoryless property)
            if t + tau >= horizon:
                while next_sample <= horizon + 1e-12:
                    record(next_sample, phi_a, phi_b)
                    next_sample += sample_dt
                t = horizon
                if bp_idx < len(self.breakpoints) and abs(t - self.breakpoints[bp_idx]) < 1e-12:
                    bp_idx += 1
                continue

            t += tau
            while next_sample <= t:
                record(next_sample, phi_a, phi_b)
                next_sample += sample_dt

            # Select reaction channel
            target = self.rng.random() * total_rate
            choice = int(np.searchsorted(np.cumsum(propensities), target))
            if choice >= len(propensities):
                choice = len(propensities) - 1

            if choice == 0:
                counts["A"] += 1
            elif choice == 1:
                counts["B"] += 1
            elif choice < 2 + n_lig:
                r = self.ligations[choice - 2]
                counts[r.x] -= 1
                counts[r.y] -= 1
                counts[r.product] += 1
            elif choice < 2 + n_lig + n_clv:
                c = self.cleavages[choice - 2 - n_lig]
                p1, p2 = c.products
                counts[c.polymer] -= 1
                counts[p1] += 1
                counts[p2] += 1
            else:
                s = self.species_list[choice - 2 - n_lig - n_clv]
                counts[s] -= 1

        return SimulationHistory(
            times=np.array(times_out, dtype=np.float64),
            counts={s: np.array(v, dtype=np.int64) for s, v in counts_out.items()},
            inflow_a=np.array(inflow_a_out, dtype=np.float64),
            inflow_b=np.array(inflow_b_out, dtype=np.float64),
        )