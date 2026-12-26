from reactor import LigationRule


class RAFResult:
    def __init__(self, reactions, generated_species, food_set):
        self.reactions = reactions
        self.generated_species = generated_species
        self.food_set = food_set


def compute_closure(food_set, reactions):
    """Compute all molecules reachable from food_set via the given reactions."""
    closure = set(food_set)
    rxn_list = list(reactions)
    changed = True
    while changed:
        changed = False
        for r in rxn_list:
            if r.x in closure and r.y in closure and r.product not in closure:
                closure.add(r.product)
                changed = True
    return closure


def find_max_raf(food_set, ligations, present_species=None):
    """
    Hordijk-Steel maxRAF algorithm.
    If present_species is provided, restricts to catalyzed reactions whose
    catalyst and product are currently active in the reactor.
    """
    active = [r for r in ligations if r.catalyst is not None]
    if present_species is not None:
        active = [
            r
            for r in active
            if r.catalyst in present_species and r.product in present_species
        ]

    while True:
        closure = compute_closure(food_set, active)
        pruned = [
            r
            for r in active
            if r.x in closure and r.y in closure and r.catalyst in closure
        ]
        if len(pruned) == len(active):
            generated = closure - set(food_set)
            return RAFResult(reactions=pruned, generated_species=generated, food_set=set(food_set))
        active = pruned


def inspect_active_raf(counts_snapshot, ligations, min_count=5, food_set=None):
    """Inspect which autocatalytic reactions are actively sustaining themselves."""
    food = food_set or {"A", "B"}
    present = {s for s, n in counts_snapshot.items() if n >= min_count} | food
    return find_max_raf(food, ligations, present_species=present)