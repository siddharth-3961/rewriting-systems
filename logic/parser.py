from formulae import And, Bottom, Iff, Imp, Not, Or, Var


class ParseError(ValueError):
    pass


def tokenize(text):
    tokens = []
    i = 0
    n = len(text)
    while i < n:
        ch = text[i]
        if ch.isspace():
            i += 1
        elif text.startswith("<->", i):
            tokens.append(("IFF", "<->", i))
            i += 3
        elif text.startswith("->", i):
            tokens.append(("IMP", "->", i))
            i += 2
        elif text.startswith("_|_", i):
            tokens.append(("BOT", "_|_", i))
            i += 3
        elif ch == "↔":
            tokens.append(("IFF", ch, i))
            i += 1
        elif ch == "→":
            tokens.append(("IMP", ch, i))
            i += 1
        elif ch == "⊥":
            tokens.append(("BOT", ch, i))
            i += 1
        elif ch in ("&", "∧"):
            tokens.append(("AND", ch, i))
            i += 1
        elif ch in ("|", "∨"):
            tokens.append(("OR", ch, i))
            i += 1
        elif ch in ("~", "¬"):
            tokens.append(("NOT", ch, i))
            i += 1
        elif ch == "(":
            tokens.append(("LPAREN", ch, i))
            i += 1
        elif ch == ")":
            tokens.append(("RPAREN", ch, i))
            i += 1
        elif ch.isalpha():
            start = i
            while i < n and (text[i].isalnum() or text[i] == "_"):
                i += 1
            tokens.append(("VAR", text[start:i], start))
        else:
            raise ParseError("Unexpected character %r at position %d" % (ch, i))
    tokens.append(("EOF", "", n))
    return tokens


class Parser:
    def __init__(self, tokens):
        self.tokens = tokens
        self.pos = 0

    def peek(self):
        return self.tokens[self.pos]

    def consume(self, expected=None):
        tok = self.tokens[self.pos]
        if expected and tok[0] != expected:
            raise ParseError("Expected %s but got %r at position %d" % (expected, tok[1], tok[2]))
        self.pos += 1
        return tok

    def parse(self):
        expr = self.parse_iff()
        if self.peek()[0] != "EOF":
            tok = self.peek()
            raise ParseError("Unexpected token %r at position %d" % (tok[1], tok[2]))
        return expr

    def parse_iff(self):
        left = self.parse_imp()
        if self.peek()[0] == "IFF":
            self.consume("IFF")
            return Iff(left, self.parse_iff())
        return left

    def parse_imp(self):
        left = self.parse_or()
        if self.peek()[0] == "IMP":
            self.consume("IMP")
            return Imp(left, self.parse_imp())
        return left

    def parse_or(self):
        left = self.parse_and()
        while self.peek()[0] == "OR":
            self.consume("OR")
            left = Or(left, self.parse_and())
        return left

    def parse_and(self):
        left = self.parse_not()
        while self.peek()[0] == "AND":
            self.consume("AND")
            left = And(left, self.parse_not())
        return left

    def parse_not(self):
        if self.peek()[0] == "NOT":
            self.consume("NOT")
            return Not(self.parse_not())
        return self.parse_atom()

    def parse_atom(self):
        kind, val, pos = self.peek()
        if kind == "VAR":
            self.consume("VAR")
            return Var(val)
        if kind == "BOT":
            self.consume("BOT")
            return Bottom()
        if kind == "LPAREN":
            self.consume("LPAREN")
            expr = self.parse_iff()
            self.consume("RPAREN")
            return expr
        raise ParseError("Expected formula at position %d (got %r)" % (pos, val))


def parse_formula(text):
    return Parser(tokenize(text)).parse()


def parse_sequent(text):
    """Parse 'P -> Q, P |- Q' (or a standalone theorem 'P | ~P')."""
    if "|-" in text:
        left, right = text.split("|-", 1)
    elif "⊢" in text:
        left, right = text.split("⊢", 1)
    else:
        left, right = "", text

    premises = [parse_formula(part.strip()) for part in left.split(",") if part.strip()]
    conclusion = parse_formula(right.strip())
    return premises, conclusion
