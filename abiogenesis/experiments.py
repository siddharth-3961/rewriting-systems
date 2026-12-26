from reactor import ChemostatReactor, CleavageRule, LigationRule, SimulationHistory


class ExperimentOutput:
    def __init__(self, name, history, ligations, cleavages, drought_windows):
        self.name = name
        self.history = history
        self.ligations = ligations
        self.cleavages = cleavages
        self.drought_windows = drought_windows


def run_feast_famine_experiment(t_max=160.0, period=40.0, seed=42):
    """
    Experiment 1: Competing Generalist (AB/BA) vs Specialist (AA/BB)
    under periodic feast-and-drought monomer inflow.
    """
    dilution_rate = 0.25
    feast_inflow = 200.0
    drought_inflow = 32.0
    k_spont = 2.0e-6

    ligations = [
        # Generalist cycle G = {AB, BA}: fast synthesis, high cleavage
        LigationRule("A", "B", catalyst="BA", rate=5.0e-5),
        LigationRule("B", "A", catalyst="AB", rate=5.0e-5),
        # Specialist cycle S = {AA, BB}: slower effective synthesis (1/2 factor), very stable
        LigationRule("A", "A", catalyst="BB", rate=5.0e-5),
        LigationRule("B", "B", catalyst="AA", rate=5.0e-5),
        # Tiny spontaneous background ligation (allows re-nucleation after crashes)
        LigationRule("A", "B", catalyst=None, rate=k_spont),
        LigationRule("B", "A", catalyst=None, rate=k_spont),
        LigationRule("A", "A", catalyst=None, rate=k_spont),
        LigationRule("B", "B", catalyst=None, rate=k_spont),
    ]

    cleavages = [
        CleavageRule("AB", split_idx=1, rate=1.25),
        CleavageRule("BA", split_idx=1, rate=1.25),
        CleavageRule("AA", split_idx=1, rate=0.05),
        CleavageRule("BB", split_idx=1, rate=0.05),
    ]

    half = period / 2.0
    breakpoints = [half * k for k in range(1, int(t_max / half) + 1)]
    drought_windows = []
    t_cur = half
    while t_cur < t_max:
        drought_windows.append((t_cur, min(t_cur + half, t_max)))
        t_cur += period

    def schedule(t):
        in_drought = (t % period) >= half
        phi = drought_inflow if in_drought else feast_inflow
        return phi, phi

    reactor = ChemostatReactor(
        ligations=ligations,
        cleavages=cleavages,
        dilution_rate=dilution_rate,
        inflow_schedule=schedule,
        schedule_breakpoints=breakpoints,
        seed=seed,
    )

    initial_counts = {
        "A": 400,
        "B": 400,
        "AB": 15,
        "BA": 15,
        "AA": 15,
        "BB": 15,
    }

    history = reactor.run(initial_counts=initial_counts, t_max=t_max, sample_dt=0.2)
    return ExperimentOutput(
        name="feast_famine",
        history=history,
        ligations=ligations,
        cleavages=cleavages,
        drought_windows=drought_windows,
    )


def run_parasite_limit_cycle_experiment(t_max=180.0, seed=7):
    """
    Experiment 2: Constant monomer inflow. Host cycle {AB, BA} vs.
    selfish molecular parasite ABA -> autonomous Lotka-Volterra oscillations.
    """
    dilution_rate = 0.20
    const_inflow = 160.0

    ligations = [
        # Host cycle H = {AB, BA}
        LigationRule("A", "B", catalyst="BA", rate=2.0e-5),
        LigationRule("B", "A", catalyst="AB", rate=2.0e-5),
        # Selfish parasite P = ABA (hijacks host polymer AB; catalyzes only itself)
        LigationRule("AB", "A", catalyst="ABA", rate=6.0e-5),
        # Tiny spontaneous background for re-nucleation
        LigationRule("A", "B", catalyst=None, rate=2.0e-6),
        LigationRule("B", "A", catalyst=None, rate=2.0e-6),
        LigationRule("AB", "A", catalyst=None, rate=5.0e-7),
    ]

    cleavages = [
        CleavageRule("AB", split_idx=1, rate=0.10),
        CleavageRule("BA", split_idx=1, rate=0.10),
        CleavageRule("ABA", split_idx=2, rate=0.25),  # ABA -> AB + A
    ]

    reactor = ChemostatReactor(
        ligations=ligations,
        cleavages=cleavages,
        dilution_rate=dilution_rate,
        inflow_schedule=lambda _t: (const_inflow, const_inflow),
        seed=seed,
    )

    initial_counts = {
        "A": 400,
        "B": 400,
        "AB": 30,
        "BA": 30,
        "ABA": 5,
    }

    history = reactor.run(initial_counts=initial_counts, t_max=t_max, sample_dt=0.2)
    return ExperimentOutput(
        name="parasite_limit_cycle",
        history=history,
        ligations=ligations,
        cleavages=cleavages,
        drought_windows=[],
    )