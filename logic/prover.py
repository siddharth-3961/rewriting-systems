from collections import deque
from formulae import And, Bottom, Iff, Imp, Not, Or


class Step:
    def __init__(self, formula, rule, refs=None):
        self.formula = formula
        self.rule = rule
        self.refs = list(refs) if refs else []


class Subproof:
    def __init__(self, assumption, items):
        self.assumption = assumption
        self.items = items

    def conclusion(self):
        if not self.items:
            return self.assumption
        return self.items[-1]


class Proof:
    def __init__(self, premises, items):
        self.premises = premises
        self.items = items


def _bfs_expand(known, goal, classical, limit=60):
    """Forward BFS closure using non-branching elimination and derived rules."""
    added = []
    queue = deque(known.values())

    def record(formula, rule, refs):
        if formula in known or len(added) >= limit:
            return None
        step = Step(formula, rule, refs)
        known[formula] = step
        added.append(step)
        queue.append(step)
        return step

    while queue and len(added) < limit:
        if goal in known:
            return known[goal], added
        if Bottom() in known and goal != Bottom():
            step = record(goal, "⊥E", [known[Bottom()]])
            return step, added

        cur = queue.popleft()
        f = cur.formula

        # 1-premise rules
        if isinstance(f, And):
            record(f.left, "∧E", [cur])
            record(f.right, "∧E", [cur])
            if isinstance(f.left, Not) and isinstance(f.right, Not):
                record(Not(Or(f.left.inner, f.right.inner)), "DeM", [cur])

        elif isinstance(f, Or):
            if isinstance(f.left, Not) and isinstance(f.right, Not):
                record(Not(And(f.left.inner, f.right.inner)), "DeM", [cur])

        elif isinstance(f, Not):
            inner = f.inner
            if classical and isinstance(inner, Not):
                record(inner.inner, "DNE", [cur])
            elif isinstance(inner, Or):
                record(And(Not(inner.left), Not(inner.right)), "DeM", [cur])
            elif classical and isinstance(inner, And):
                record(Or(Not(inner.left), Not(inner.right)), "DeM", [cur])

        # 2-premise rules against all currently known formulas
        snapshot = list(known.values())
        for other in snapshot:
            if goal in known or len(added) >= limit:
                break
            g = other.formula

            # Negation Elimination (¬E)
            if isinstance(f, Not) and f.inner == g:
                record(Bottom(), "¬E", [other, cur])
            elif isinstance(g, Not) and g.inner == f:
                record(Bottom(), "¬E", [cur, other])

            # Modus Ponens (MP) and Modus Tollens (MT)
            if isinstance(f, Imp):
                if g == f.left:
                    record(f.right, "MP", [cur, other])
                elif g == Not(f.right):
                    record(Not(f.left), "MT", [cur, other])
            if isinstance(g, Imp):
                if f == g.left:
                    record(g.right, "MP", [other, cur])
                elif f == Not(g.right):
                    record(Not(g.left), "MT", [other, cur])

            # Disjunctive Syllogism (DS)
            if isinstance(f, Or):
                if g == Not(f.left):
                    record(f.right, "DS", [cur, other])
                elif g == Not(f.right):
                    record(f.left, "DS", [cur, other])
            if isinstance(g, Or):
                if f == Not(g.left):
                    record(g.right, "DS", [other, cur])
                elif f == Not(g.right):
                    record(g.left, "DS", [other, cur])

            # Biconditional Elimination (↔E)
            if isinstance(f, Iff):
                if g == f.left:
                    record(f.right, "↔E", [cur, other])
                elif g == f.right:
                    record(f.left, "↔E", [cur, other])
            if isinstance(g, Iff):
                if f == g.left:
                    record(g.right, "↔E", [other, cur])
                elif f == g.right:
                    record(g.left, "↔E", [other, cur])

    if goal in known:
        return known[goal], added
    if Bottom() in known and goal != Bottom():
        step = Step(goal, "⊥E", [known[Bottom()]])
        known[goal] = step
        added.append(step)
        return step, added
    return None, added


def _build_subproof(known, assumption_formula, goal, classical, depth, active_goals, used_splits):
    assump = Step(assumption_formula, "Assump")
    sub_known = dict(known)
    sub_known[assumption_formula] = assump

    result = _search(sub_known, goal, classical, depth - 1, active_goals, used_splits)
    if result is None:
        return None
    final_step, sub_items = result

    # If the goal was already in scope (e.g., the assumption itself), add a clean Reiteration line.
    if not sub_items or sub_items[-1] is not final_step:
        reit = Step(goal, "R", [final_step])
        sub_items = sub_items + [reit]

    return Subproof(assump, sub_items)


def _search(known, goal, classical, depth, active_goals, used_splits):
    if goal in known:
        return known[goal], []
    if depth <= 0:
        return None

    local_known = dict(known)
    hit, bfs_steps = _bfs_expand(local_known, goal, classical)
    if hit is not None:
        return hit, bfs_steps

    next_goals = active_goals | {goal}

    # 1. Structural goal introduction rules
    if isinstance(goal, Imp):
        sub = _build_subproof(local_known, goal.left, goal.right, classical, depth, next_goals, used_splits)
        if sub is not None:
            step = Step(goal, "→I", [sub])
            return step, bfs_steps + [sub, step]

    elif isinstance(goal, And):
        remaining = _flatten_and(goal)
        proved_steps = {}
        known_for_conjuncts = dict(local_known)
        conjunct_items = list(bfs_steps)

        while remaining:
            selected_conjunct = None
            selected_items = None
            selected_step = None

            for budget in range(1, depth + 1):
                candidates = []

                for conjunct in remaining:
                    res = _search(dict(known_for_conjuncts), conjunct, classical, budget, next_goals, used_splits)
                    if res is None:
                        continue

                    conjunct_step, items = res

                    needed = set()

                    def mark(obj):
                        oid = id(obj)
                        if oid in needed:
                            return
                        needed.add(oid)
                        if isinstance(obj, Step):
                            for ref in obj.refs:
                                mark(ref)
                        elif isinstance(obj, Subproof):
                            mark(obj.assumption)
                            mark(obj.conclusion())

                    mark(conjunct_step)

                    def prune_for_count(items):
                        kept = []
                        for item in items:
                            if id(item) not in needed:
                                continue
                            if isinstance(item, Subproof):
                                kept.append(Subproof(item.assumption, prune_for_count(item.items)))
                            else:
                                kept.append(item)
                        return kept

                    line_count = _count_lines(prune_for_count(items))
                    candidates.append((line_count, conjunct, conjunct_step, items))

                if candidates:
                    _, selected_conjunct, selected_step, selected_items = min(
                        candidates, key=lambda candidate: candidate[0]
                    )
                    break

            if selected_step is None:
                break

            _add_top_level_steps(known_for_conjuncts, selected_items, selected_step)
            proved_steps[selected_conjunct] = selected_step
            conjunct_items.extend(selected_items)
            remaining.remove(selected_conjunct)

        if not remaining:
            step, reassembly_items = _reassemble_and(goal, proved_steps)
            conjunct_items.extend(reassembly_items)
            return step, conjunct_items

    elif isinstance(goal, Iff):
        sub1 = _build_subproof(local_known, goal.left, goal.right, classical, depth, next_goals, used_splits)
        if sub1 is not None:
            sub2 = _build_subproof(local_known, goal.right, goal.left, classical, depth, next_goals, used_splits)
            if sub2 is not None:
                step = Step(goal, "↔I", [sub1, sub2])
                return step, bfs_steps + [sub1, sub2, step]

    elif isinstance(goal, Not):
        sub = _build_subproof(local_known, goal.inner, Bottom(), classical, depth, next_goals, used_splits)
        if sub is not None:
            step = Step(goal, "¬I", [sub])
            return step, bfs_steps + [sub, step]

    elif isinstance(goal, Or):
        for disjunct in (goal.left, goal.right):
            if disjunct not in next_goals:
                res = _search(local_known, disjunct, classical, depth - 1, next_goals, used_splits)
                if res is not None:
                    d_step, d_items = res
                    _add_top_level_steps(local_known, d_items, d_step)
                    step = Step(goal, "∨I", [d_step])
                    return step, bfs_steps + d_items + [step]

    # 2. Disjunction elimination (proof by cases) on available disjunctions
    def disjunction_priority(entry):
        formula = entry[0]
        if not isinstance(formula, Or):
            return 2

        shares_goal_vars = bool(formula.vars() & goal.vars())
        contradicts_known = False
        for disjunct in (formula.left, formula.right):
            if disjunct in local_known and Not(disjunct) in local_known:
                contradicts_known = True
            elif isinstance(disjunct, Not) and disjunct.inner in local_known:
                contradicts_known = True
        return 0 if shares_goal_vars or contradicts_known else 1

    for formula, step_obj in sorted(list(local_known.items()), key=disjunction_priority):
        if isinstance(formula, Or) and formula not in used_splits:
            new_splits = used_splits | {formula}
            sub1 = _build_subproof(local_known, formula.left, goal, classical, depth, next_goals, new_splits)
            if sub1 is not None:
                sub2 = _build_subproof(local_known, formula.right, goal, classical, depth, next_goals, new_splits)
                if sub2 is not None:
                    step = Step(goal, "∨E", [step_obj, sub1, sub2])
                    return step, bfs_steps + [sub1, sub2, step]

    # 3. Subgoal on antecedents of available implications / biconditionals
    for formula, step_obj in list(local_known.items()):
        if isinstance(formula, Imp) and formula.right not in local_known and formula.left not in next_goals:
            ant_res = _search(local_known, formula.left, classical, depth - 1, next_goals, used_splits)
            if ant_res is not None:
                ant_step, ant_items = ant_res
                derived = Step(formula.right, "MP", [step_obj, ant_step])
                updated_known = dict(local_known)
                _add_top_level_steps(updated_known, ant_items, ant_step)
                updated_known[formula.left] = ant_step
                updated_known[formula.right] = derived
                rest = _search(updated_known, goal, classical, depth - 1, next_goals, used_splits)
                if rest is not None:
                    final_step, rest_items = rest
                    return final_step, bfs_steps + ant_items + [derived] + rest_items

        elif isinstance(formula, Iff):
            for ant, cons in ((formula.left, formula.right), (formula.right, formula.left)):
                if cons not in local_known and ant not in next_goals:
                    ant_res = _search(local_known, ant, classical, depth - 1, next_goals, used_splits)
                    if ant_res is not None:
                        ant_step, ant_items = ant_res
                        derived = Step(cons, "↔E", [step_obj, ant_step])
                        updated_known = dict(local_known)
                        _add_top_level_steps(updated_known, ant_items, ant_step)
                        updated_known[ant] = ant_step
                        updated_known[cons] = derived
                        rest = _search(updated_known, goal, classical, depth - 1, next_goals, used_splits)
                        if rest is not None:
                            final_step, rest_items = rest
                            return final_step, bfs_steps + ant_items + [derived] + rest_items

    # 4. If proving Bottom, try proving A for any ~A in scope to trigger ¬E
    if goal == Bottom():
        for formula, step_obj in list(local_known.items()):
            if isinstance(formula, Not) and formula.inner not in next_goals:
                res = _search(local_known, formula.inner, classical, depth - 1, next_goals, used_splits)
                if res is not None:
                    pos_step, pos_items = res
                    _add_top_level_steps(local_known, pos_items, pos_step)
                    bot = Step(Bottom(), "¬E", [pos_step, step_obj])
                    return bot, bfs_steps + pos_items + [bot]

    # 5. Classical Reductio ad Absurdum (RAA)
    if classical and goal != Bottom() and Not(goal) not in local_known:
        sub = _build_subproof(local_known, Not(goal), Bottom(), classical, depth, next_goals, used_splits)
        if sub is not None:
            step = Step(goal, "RAA", [sub])
            return step, bfs_steps + [sub, step]

    # 6. Explosion fallback (useful in intuitionistic proofs when premises are inconsistent)
    if goal != Bottom() and Bottom() not in next_goals:
        if any(isinstance(f, Not) for f in local_known):
            bot_res = _search(local_known, Bottom(), classical, depth - 1, next_goals, used_splits)
            if bot_res is not None:
                bot_step, bot_items = bot_res
                _add_top_level_steps(local_known, bot_items, bot_step)
                step = Step(goal, "⊥E", [bot_step])
                return step, bfs_steps + bot_items + [step]

    return None


def _prune(proof):
    """Walk backward from the conclusion and drop unused BFS derivations."""
    if not proof.items:
        return proof

    needed = set()

    def mark(obj):
        oid = id(obj)
        if oid in needed:
            return
        needed.add(oid)
        if isinstance(obj, Step):
            for ref in obj.refs:
                mark(ref)
        elif isinstance(obj, Subproof):
            mark(obj.assumption)
            mark(obj.conclusion())

    mark(proof.items[-1])

    def filter_items(items):
        kept = []
        for item in items:
            if id(item) not in needed:
                continue
            if isinstance(item, Subproof):
                item.items = filter_items(item.items)
                if (len(item.items) >= 2
                        and isinstance(item.items[-1], Step)
                        and item.items[-1].rule == "R"
                        and len(item.items[-1].refs) == 1
                        and item.items[-1].refs[0] is item.items[-2]):
                    item.items.pop()
            kept.append(item)
        return kept

    return Proof(proof.premises, filter_items(proof.items))


def prove(premises, conclusion, classical=True, max_depth=6):
    """Search for a Fitch proof. Tries constructive proof first even in classical mode."""
    prem_steps = [Step(p, "Premise") for p in premises]
    known = {step.formula: step for step in prem_steps}

    # Try constructive search first so classical mode still produces direct proofs when possible.
    result = _search(known, conclusion, False, max_depth, frozenset(), frozenset())
    if result is None and classical:
        result = _search(known, conclusion, True, max_depth, frozenset(), frozenset())

    if result is None:
        return None

    final_step, items = result
    if not items or items[-1] is not final_step:
        items = items + [Step(conclusion, "R", [final_step])]

    return _prune(Proof(prem_steps, items))


def _add_top_level_steps(known, items, final_step=None):
    """Add derived top-level steps to the known formulas, excluding subproof internals."""
    for item in items:
        if isinstance(item, Step):
            known[item.formula] = item
    if final_step is not None:
        known[final_step.formula] = final_step


def _flatten_and(formula):
    if isinstance(formula, And):
        return _flatten_and(formula.left) + _flatten_and(formula.right)
    return [formula]


def _reassemble_and(formula, proved_steps):
    if not isinstance(formula, And):
        return proved_steps[formula], []

    left_step, left_items = _reassemble_and(formula.left, proved_steps)
    right_step, right_items = _reassemble_and(formula.right, proved_steps)
    step = Step(formula, "∧I", [left_step, right_step])
    return step, left_items + right_items + [step]


def _count_lines(items):
    total = 0
    for item in items:
        if isinstance(item, Step):
            total += 1
        elif isinstance(item, Subproof):
            total += 1 + _count_lines(item.items)
    return total