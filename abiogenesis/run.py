from pathlib import Path
from animate import render_rewriting_gif
from experiments import run_feast_famine_experiment, run_parasite_limit_cycle_experiment
from raf import inspect_active_raf
from reactor import ChemostatReactor, CleavageRule, LigationRule, atom_counts
from viz import plot_feast_famine, plot_parasite_cycle


def verify_internal_conservation():
    """Assert that with zero inflow and zero washout, A and B atoms are conserved exactly."""
    ligs = [
        LigationRule("A", "B", "BA", 5e-5),
        LigationRule("B", "A", "AB", 5e-5),
        LigationRule("AB", "A", "ABA", 5e-5),
    ]
    clvs = [
        CleavageRule("AB", 1, 0.5),
        CleavageRule("BA", 1, 0.5),
        CleavageRule("ABA", 2, 0.5),
    ]
    init = {"A": 200, "B": 200, "AB": 20, "BA": 20, "ABA": 10}
    expected_a, expected_b = atom_counts(init)

    reactor = ChemostatReactor(ligs, clvs, dilution_rate=0.0, inflow_schedule=lambda _t: (0.0, 0.0), seed=1)
    hist = reactor.run(init, t_max=10.0, sample_dt=1.0)

    for i in range(len(hist.times)):
        snap = {s: int(hist.counts[s][i]) for s in hist.counts}
        a_now, b_now = atom_counts(snap)
        assert (a_now, b_now) == (expected_a, expected_b), f"Conservation violated at t={hist.times[i]}"


def print_raf_report(label, exp, time_indices):
    print(f"\n=== RAF Inspection: {label} ===")
    h = exp.history
    for idx in time_indices:
        snap = {s: int(h.counts[s][idx]) for s in h.counts}
        raf = inspect_active_raf(snap, exp.ligations, min_count=10)
        species_str = ", ".join(sorted(raf.generated_species)) or "None"
        print(f"  t={h.times[idx]:6.1f} | Active RAF species: {{{species_str}}} ({len(raf.reactions)} catalyzed rxns)")


def main():
    verify_internal_conservation()
    print("Internal A/B atom conservation check passed.")

    out_dir = Path(__file__).resolve().parent / "outputs"

    print("Running Experiment 1: Feast-Famine Ecology...")
    exp1 = run_feast_famine_experiment()
    plot_feast_famine(exp1, out_dir / "exp1_feast_famine.png")
    print_raf_report("Feast-Famine", exp1, [50, 150, 250, 350])

    print("Running Experiment 2: Autonomous Parasite Limit Cycle...")
    exp2 = run_parasite_limit_cycle_experiment()
    plot_parasite_cycle(exp2, out_dir / "exp2_parasite_cycle.png")
    print_raf_report("Parasite Limit Cycle", exp2, [50, 150, 300, 450])

    print("Rendering rewriting micro/macro GIF...")
    render_rewriting_gif(out_dir / "rewriting_micro_macro.gif")

    print(f"\nSaved figures to {out_dir.resolve()}")


if __name__ == "__main__":
    main()