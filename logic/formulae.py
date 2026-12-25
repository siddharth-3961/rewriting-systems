import itertools


class Formula:
    prec = 0

    def vars(self):
        return set()

    def evaluate(self, env):
        raise NotImplementedError

    def pretty(self, unicode=True):
        raise NotImplementedError

    def __str__(self):
        return self.pretty(unicode=True)


class Var(Formula):
    prec = 6

    def __init__(self, name):
        self.name = name

    def vars(self):
        return {self.name}

    def evaluate(self, env):
        return env[self.name]

    def pretty(self, unicode=True):
        return self.name

    def __eq__(self, other):
        return isinstance(other, Var) and self.name == other.name

    def __hash__(self):
        return hash(("Var", self.name))

    def __repr__(self):
        return "Var(%r)" % (self.name,)


class Bottom(Formula):
    prec = 6

    def evaluate(self, env):
        return False

    def pretty(self, unicode=True):
        return "⊥" if unicode else "_|_"

    def __eq__(self, other):
        return isinstance(other, Bottom)

    def __hash__(self):
        return hash("Bottom")

    def __repr__(self):
        return "Bottom()"


class Not(Formula):
    prec = 5

    def __init__(self, inner):
        self.inner = inner

    def vars(self):
        return self.inner.vars()

    def evaluate(self, env):
        return not self.inner.evaluate(env)

    def pretty(self, unicode=True):
        sym = "¬" if unicode else "~"
        text = self.inner.pretty(unicode)
        if self.inner.prec < self.prec:
            return "%s(%s)" % (sym, text)
        return "%s%s" % (sym, text)

    def __eq__(self, other):
        return isinstance(other, Not) and self.inner == other.inner

    def __hash__(self):
        return hash(("Not", self.inner))

    def __repr__(self):
        return "Not(%r)" % (self.inner,)


class BinaryOp(Formula):
    unicode_sym = ""
    ascii_sym = ""
    right_assoc = False

    def __init__(self, left, right):
        self.left = left
        self.right = right

    def vars(self):
        return self.left.vars() | self.right.vars()

    def _format_child(self, child, is_right, fmt):
        text = fmt(child)
        if self.right_assoc:
            needs_parens = child.prec < self.prec if is_right else child.prec <= self.prec
        else:
            needs_parens = child.prec <= self.prec if is_right else child.prec < self.prec
        return "(%s)" % text if needs_parens else text

    def pretty(self, unicode=True):
        sym = self.unicode_sym if unicode else self.ascii_sym
        left_str = self._format_child(self.left, False, lambda f: f.pretty(unicode))
        right_str = self._format_child(self.right, True, lambda f: f.pretty(unicode))
        return "%s %s %s" % (left_str, sym, right_str)

    def __eq__(self, other):
        return type(self) is type(other) and self.left == other.left and self.right == other.right

    def __hash__(self):
        return hash((type(self).__name__, self.left, self.right))

    def __repr__(self):
        return "%s(%r, %r)" % (type(self).__name__, self.left, self.right)


class And(BinaryOp):
    prec = 4
    unicode_sym = "∧"
    ascii_sym = "&"
    def evaluate(self, env):
        return self.left.evaluate(env) and self.right.evaluate(env)


class Or(BinaryOp):
    prec = 3
    unicode_sym = "∨"
    ascii_sym = "|"
    def evaluate(self, env):
        return self.left.evaluate(env) or self.right.evaluate(env)


class Imp(BinaryOp):
    prec = 2
    unicode_sym = "→"
    ascii_sym = "->"
    right_assoc = True

    def evaluate(self, env):
        return (not self.left.evaluate(env)) or self.right.evaluate(env)


class Iff(BinaryOp):
    prec = 1
    unicode_sym = "↔"
    ascii_sym = "<->"
    right_assoc = True

    def evaluate(self, env):
        return self.left.evaluate(env) == self.right.evaluate(env)


def find_countermodel(premises, conclusion):
    """Return a truth assignment where all premises are True and conclusion is False, or None."""
    names = set(conclusion.vars())
    for p in premises:
        names |= p.vars()
    ordered = sorted(names)

    for values in itertools.product([True, False], repeat=len(ordered)):
        env = dict(zip(ordered, values))
        if all(p.evaluate(env) for p in premises) and not conclusion.evaluate(env):
            return env
    return None