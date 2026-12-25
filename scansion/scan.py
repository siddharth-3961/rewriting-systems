import argparse
from pathlib import Path
from greek import scan_greek
from hexameter import format_html, format_parse, format_trace
from latin import scan_latin

CORPUS = [
    ("Virgil, Aeneid 1.1", "latin", "Arma virumque canō, Trōiae quī prīmus ab ōrīs"),
    ("Virgil, Aeneid 1.3", "latin", "lītora, multum ille et terrīs iactātus et altō"),
    ("Virgil, Aeneid 1.4", "latin", "vī superum saevae memorem Iūnōnis ob īram;"),
    ("Virgil, Aeneid 1.5", "latin", "multa quoque et bellō passus, dum conderet urbem,"),
    ("Virgil, Aeneid 2.663 (muta cum liquida)", "latin", "nātum ante ōra patris, patrem quī obtruncat ad ārās"),
    ("Virgil, Eclogues 1.1", "latin", "Tītyre, tū patulae recubāns sub tegmine fāgī"),
    ("Homer, Iliad 1.1 (synizesis -εω)", "greek", "Μῆνιν ἄειδε, θεά, Πηληϊάδεω Ἀχιλῆος"),
    ("Homer, Iliad 1.2 (trochaic caesura)", "greek", "οὐλομένην, ἣ μυρί’ Ἀχαιοῖς ἄλγε’ ἔθηκε,"),
    ("Homer, Iliad 1.3 (elided δ’, double ψ)", "greek", "πολλὰς δ’ ἰφθίμους ψυχὰς Ἄϊδι προΐαψεν"),
    ("Homer, Iliad 1.5", "greek", "οἰωνοῖσί τε πᾶσι, Διὸς δ’ ἐτελείετο βουλή,"),
    ("Homer, Odyssey 1.1 (epic correption)", "greek", "Ἄνδρα μοι ἔννεπε, Μοῦσα, πολύτροπον, ὃς μάλα πολλὰ"),
]


def detect_lang(line):
    return "greek" if any("\u0370" <= c <= "\u03FF" or "\u1F00" <= c <= "\u1FFF" for c in line) else "latin"


def scan(line, lang="auto"):
    lang = detect_lang(line) if lang == "auto" else lang
    return scan_greek(line) if lang == "greek" else scan_latin(line)


def main():
    p = argparse.ArgumentParser(description="Scan Latin or Homeric Greek dactylic hexameter.")
    p.add_argument("line", nargs="?", help="Hexameter line to scan")
    p.add_argument("--lang", choices=["auto", "latin", "greek"], default="auto")
    p.add_argument("--demo", action="store_true", help="Run the built-in Virgil & Homer corpus")
    p.add_argument("--trace", action="store_true", help="Show rewrite trace and syllable ledger")
    p.add_argument("--all", dest="show_all", action="store_true", help="Show all valid parses")
    p.add_argument("--ascii", action="store_true", help="Use ASCII (-/u/x) instead of Unicode (¯/˘/×)")
    p.add_argument("--html", metavar="FILE", help="Export standalone HTML scansion view")
    args = p.parse_args()

    items = CORPUS if args.demo else ([("Input", args.lang, args.line)] if args.line else [])
    if not items:
        p.print_help()
        return

    bundle = []
    for title, lang, text in items:
        res = scan(text, lang)
        bundle.append((title, res))
        print(f"=== {title} ===")
        if not res["parses"]:
            print("No valid dactylic hexameter parse found.")
        else:
            shown = res["parses"] if args.show_all else res["parses"][:1]
            for i, parse in enumerate(shown, 1):
                if len(shown) > 1:
                    print(f"[Parse {i}]")
                print(format_parse(parse, ascii_mode=args.ascii))
            if not args.show_all and len(res["parses"]) > 1:
                print(f"({len(res['parses']) - 1} alternative parse(s); pass --all to view)")
        if args.trace:
            print("\n" + format_trace(res, ascii_mode=args.ascii))
        print()

    if args.html:
        Path(args.html).write_text(format_html(bundle), encoding="utf-8")
        print(f"Wrote {args.html}")


if __name__ == "__main__":
    main()