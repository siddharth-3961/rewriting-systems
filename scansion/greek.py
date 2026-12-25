import copy
import itertools
import re
import unicodedata
from hexameter import match_hexameter

VOWELS = set("αεηιουω")
LONG_V = set("ηω")
SHORT_V = set("εο")
STOPS = set("πβφτδθκγχ")
LIQUIDS = set("λρ")
DOUBLES = set("ζξψ")
DIPHTHONGS = {"αι", "ει", "οι", "υι", "αυ", "ευ", "ηυ", "ου"}
SYNIZESIS = {"εω", "εα", "εοι", "εου"}
APOSTROPHES = {"'", "’", "ʼ", "᾽"}
MARKS = {"\u0300", "\u0301", "\u0313", "\u0314", "\u0342"}


def _seg(kind, text, base, w_idx, long=None, double=False, note=""):
    return {"kind": kind, "text": text, "base": base, "w": w_idx, "long": long, "double": double, "note": note}


def _snap(words):
    return " ".join("".join(f"[{s['text']}]" if s["kind"] == "V" else s["text"] for s in segs) for segs in words)


def _tokenize(line):
    words, puncts = [], []
    for w_idx, raw in enumerate(line.strip().split()):
        m = re.match(r"^([^\w\u0370-\u03FF\u1F00-\u1FFF]*)([\w\u0370-\u03FF\u1F00-\u1FFF'’ʼ᾽]+)([^\w\u0370-\u03FF\u1F00-\u1FFF]*)$", raw)
        if not m:
            continue
        lead, core, trail = m.groups()
        puncts.append(trail)
        segs = []
        for i, ch in enumerate(unicodedata.normalize("NFC", core)):
            if ch in APOSTROPHES:
                if segs:
                    segs[-1]["text"] += ch
                continue
            nfd = unicodedata.normalize("NFD", ch)
            base = "σ" if nfd[0].lower() == "ς" else nfd[0].lower()
            marks = set(nfd[1:])
            disp = (lead if i == 0 else "") + ch
            if base in VOWELS:
                if base in LONG_V or "\u0342" in marks or "\u0345" in marks or "\u0304" in marks:
                    is_long = True
                elif base in SHORT_V:
                    is_long = False
                else:
                    is_long = None  # Dichronon (α, ι, υ)
                note = "diaeresis" if "\u0308" in marks else ("marked" if marks & MARKS else "")
                segs.append(_seg("V", disp, base, w_idx, long=is_long, note=note))
            elif base.isalpha():
                segs.append(_seg("C", disp, base, w_idx, double=(base in DOUBLES)))
        if segs:
            words.append(segs)
    return words, puncts


def _attach_elided(words, puncts):
    merged, i = 0, 0
    while i + 1 < len(words):
        if not any(s["kind"] == "V" for s in words[i]):
            words[i][-1]["text"] += " "
            words[i + 1] = words[i] + words[i + 1]
            words.pop(i)
            puncts.pop(i)
            for idx, w in enumerate(words):
                for s in w:
                    s["w"] = idx
            merged += 1
        else:
            i += 1
    return merged


def _rewrite_diphthongs(words):
    n = 0
    for segs in words:
        i = 0
        while i + 1 < len(segs):
            a, b = segs[i], segs[i + 1]
            pair = a["base"] + b["base"]
            if a["kind"] == "V" and b["kind"] == "V" and pair in DIPHTHONGS and b["note"] != "diaeresis" and a["note"] != "marked":
                segs[i : i + 2] = [_seg("V", a["text"] + b["text"], pair, a["w"], long=True, note="diphthong")]
                n += 1
            else:
                i += 1
    return n


def _find_synizesis_sites(words):
    """Return (word_idx, seg_idx) pairs that can undergo synizesis."""
    sites = []
    for word_idx, segs in enumerate(words):
        for seg_idx in range(len(segs) - 1):
            a, b = segs[seg_idx], segs[seg_idx + 1]
            pair = a["base"] + b["base"]
            if (
                a["kind"] == "V"
                and b["kind"] == "V"
                and pair in SYNIZESIS
                and b["note"] != "diaeresis"
            ):
                sites.append((word_idx, seg_idx))
    return sites


def _rewrite_synizesis(words, sites):
    selected = set(sites)
    notes = []

    for word_idx, segs in enumerate(words):
        rewritten = []
        i = 0
        while i < len(segs):
            a = segs[i]
            if i + 1 < len(segs) and (word_idx, i) in selected:
                b = segs[i + 1]
                pair = a["base"] + b["base"]
                if (
                    a["kind"] == "V"
                    and b["kind"] == "V"
                    and pair in SYNIZESIS
                    and b["note"] != "diaeresis"
                ):
                    txt = a["text"] + b["text"]
                    rewritten.append(
                        _seg("V", txt, pair, a["w"], long=True, note="synizesis")
                    )
                    notes.append(f"{txt} ({pair})")
                    i += 2
                    continue
            rewritten.append(a)
            i += 1
        words[word_idx] = rewritten

    return notes


def _syllabify(words, puncts):
    flat = [s for w in words for s in w]
    v_idx = [i for i, s in enumerate(flat) if s["kind"] == "V"]
    if not v_idx:
        return []

    starts = [0]
    for k in range(len(v_idx) - 1):
        v1, v2 = v_idx[k], v_idx[k + 1]
        if flat[v1]["w"] != flat[v2]["w"]:
            split = v1 + 1
            while split < v2 and flat[split]["w"] == flat[v1]["w"]:
                split += 1
            starts.append(split)
        else:
            cs = [j for j in range(v1 + 1, v2) if flat[j]["kind"] == "C"]
            if len(cs) <= 1:
                starts.append(v1 + 1)
            elif len(cs) == 2 and not flat[cs[0]]["double"] and not flat[cs[1]]["double"] and flat[cs[0]]["base"] in STOPS and flat[cs[1]]["base"] in LIQUIDS:
                starts.append(cs[0])
            else:
                starts.append(cs[0] + 1)
    starts.append(len(flat))

    syls = []
    for k, vi in enumerate(v_idx):
        v = flat[vi]
        span = flat[starts[k] : starts[k + 1]]
        nxt_v = v_idx[k + 1] if k + 1 < len(v_idx) else len(flat)
        cons = [s for s in flat[vi + 1 : nxt_v] if s["kind"] == "C"]
        c_count = sum(2 if c["double"] else 1 for c in cons)
        hiatus = k + 1 < len(v_idx) and not cons and flat[vi]["w"] != flat[nxt_v]["w"]

        if v["long"] is True:
            wt, reason = ("?", f"epic correption ({v['text']} before vowel)") if hiatus else ("¯", f"by nature ({v['note'] or v['text']})")
        elif c_count >= 2:
            if len(cons) == 2 and not cons[0]["double"] and not cons[1]["double"] and cons[0]["base"] in STOPS and cons[1]["base"] in LIQUIDS:
                wt, reason = "?", f"muta cum liquida ({cons[0]['base']}+{cons[1]['base']})"
            else:
                cl = "+".join(
                    f"double {c['base']}" if c["double"] else c["base"]
                    for c in cons
                )
                wt, reason = "¯", f"by position ({cl})"
        elif v["long"] is False:
            wt, reason = "˘", f"by nature ({v['text']})"
        else:
            wt, reason = "?", f"dichronon ({v['text']})"

        last_w = span[-1]["w"]
        nxt_w = flat[starts[k + 1]]["w"] if k + 1 < len(v_idx) else -1
        word_end = last_w != nxt_w
        syls.append({
            "text": "".join(s["text"] for s in span),
            "weight": wt,
            "reason": reason,
            "word_end": word_end,
            "punct": puncts[last_w] if (word_end and last_w < len(puncts)) else "",
        })
    return syls


def scan_greek(line):
    steps = []
    words, puncts = _tokenize(line)
    steps.append(("tokenize", "Decompose polytonic Unicode & classify V/C", _snap(words)))

    if n := _attach_elided(words, puncts):
        steps.append(("elided_particles", f"Attached {n} elided particle(s)", _snap(words)))
    if n := _rewrite_diphthongs(words):
        steps.append(("diphthongs", f"Grouped {n} diphthong(s)", _snap(words)))

    syls = _syllabify(words, puncts)
    parses = match_hexameter(syls)

    if not parses:
        sites = _find_synizesis_sites(words)
        found = False
        for size in range(1, len(sites) + 1):
            for subset in itertools.combinations(sites, size):
                syn_words = copy.deepcopy(words)
                syn_notes = _rewrite_synizesis(syn_words, subset)
                if not syn_notes:
                    continue

                syn_syls = _syllabify(syn_words, puncts)
                syn_parses = match_hexameter(syn_syls)
                if syn_parses:
                    steps.append(
                        (
                            "synizesis",
                            "Applied synizesis: " + ", ".join(syn_notes),
                            _snap(syn_words),
                        )
                    )
                    syls, parses = syn_syls, syn_parses
                    found = True
                    break
            if found:
                break

    steps.append(("syllabify", f"Produced {len(syls)} syllables", " ".join(f"{s['text']}({s['weight']})" for s in syls)))
    return {"original": line, "language": "greek", "syllables": syls, "steps": steps, "parses": parses}