import re
import unicodedata
from hexameter import match_hexameter

VOWELS = set("aeiouy")
STOPS = set("pbtdcgkf")
LIQUIDS = set("lr")
DIPHTHONGS = {"ae", "au", "oe", "eu"}
UI_WORDS = {"cui", "huic"}
ASCII_MACRONS = {"a_": "ā", "e_": "ē", "i_": "ī", "o_": "ō", "u_": "ū", "y_": "ȳ",
                 "A_": "Ā", "E_": "Ē", "I_": "Ī", "O_": "Ō", "U_": "Ū", "Y_": "Ȳ"}


def _seg(kind, text, base, w_idx, long=False, double=False, silent=False, elided="", note=""):
    return {"kind": kind, "text": text, "base": base, "w": w_idx,
            "long": long, "double": double, "silent": silent, "elided": elided, "note": note}


def _snap(words):
    out = []
    for segs in words:
        tok = "".join(f"[{s['text']}]" if s["kind"] == "V" else s["text"] for s in segs if not s["elided"])
        el = "".join(s["elided"] for s in segs if s["elided"])
        out.append(tok + el)
    return " ".join(out)


def _tokenize(line):
    for k, v in ASCII_MACRONS.items():
        line = line.replace(k, v)
    words, puncts = [], []
    for w_idx, raw in enumerate(line.strip().split()):
        m = re.match(r"^([^\w]*)([\w\u0100-\u024F\u0300-\u036F]+)([^\w]*)$", raw)
        if not m:
            continue
        lead, core, trail = m.groups()
        puncts.append(trail)
        segs = []
        for i, ch in enumerate(unicodedata.normalize("NFC", core)):
            nfd = unicodedata.normalize("NFD", ch)
            base, is_long = nfd[0].lower(), "\u0304" in nfd
            disp = (lead if i == 0 else "") + ch
            if base in VOWELS:
                segs.append(_seg("V", disp, base, w_idx, long=is_long))
            elif base.isalpha():
                segs.append(_seg("C", disp, base, w_idx, double=(base in "xz"), silent=(base == "h")))
        if segs:
            words.append(segs)
    return words, puncts


def _rewrite_qu_gu(words):
    n = 0
    for segs in words:
        i = 0
        while i + 2 < len(segs):
            a, b, c = segs[i], segs[i + 1], segs[i + 2]
            is_qu = a["base"] == "q" and b["base"] == "u" and c["kind"] == "V"
            is_ngu = i > 0 and segs[i - 1]["base"] == "n" and a["base"] == "g" and b["base"] == "u" and c["kind"] == "V"
            if is_qu or is_ngu:
                segs[i : i + 2] = [_seg("C", a["text"] + b["text"], a["base"] + b["base"], a["w"], note="labiovelar")]
                n += 1
            i += 1
    return n


def _rewrite_consonantal_i(words):
    n = 0
    for segs in words:
        for i, s in enumerate(segs):
            if s["kind"] == "V" and s["base"] == "i" and not s["long"]:
                nxt_v = i + 1 < len(segs) and segs[i + 1]["kind"] == "V"
                prv_v = i > 0 and segs[i - 1]["kind"] == "V"
                if i == 0 and nxt_v:
                    s["kind"], s["note"] = "C", "consonantal i"
                    n += 1
                elif prv_v and nxt_v:
                    s["kind"], s["double"], s["note"] = "C", True, "intervocalic i (double)"
                    n += 1
    return n


def _rewrite_diphthongs(words):
    n = 0
    for segs in words:
        wbase = "".join(s["base"] for s in segs)
        i = 0
        while i + 1 < len(segs):
            a, b = segs[i], segs[i + 1]
            pair = a["base"] + b["base"]
            if a["kind"] == "V" and b["kind"] == "V" and not a["long"] and not b["long"] and (pair in DIPHTHONGS or (pair == "ui" and wbase in UI_WORDS)):
                segs[i : i + 2] = [_seg("V", a["text"] + b["text"], pair, a["w"], long=True, note="diphthong")]
                n += 1
            else:
                i += 1
    return n


def _rewrite_elision(words):
    notes = []
    for i in range(len(words) - 1):
        cur, nxt = words[i], words[i + 1]
        nxt_active = next((s for s in nxt if not s["silent"]), None)
        if not nxt_active or nxt_active["kind"] != "V":
            continue
        if len(cur) >= 2 and cur[-1]["base"] == "m" and cur[-2]["kind"] == "V":
            el = f"({cur[-2]['text']}{cur[-1]['text']})"
            cur[-2:] = [_seg("ELIDED", "", "", cur[0]["w"], elided=el)]
            notes.append(f"{el} before {''.join(s['text'] for s in nxt)}")
        elif cur and cur[-1]["kind"] == "V":
            el = f"({cur[-1]['text']})"
            cur[-1:] = [_seg("ELIDED", "", "", cur[0]["w"], elided=el)]
            notes.append(f"{el} before {''.join(s['text'] for s in nxt)}")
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
                if flat[split]["kind"] == "ELIDED":
                    if split - 1 > v1 and flat[split - 1]["kind"] == "C":
                        split -= 1
                    break
                split += 1
            starts.append(split)
        else:
            cs = [j for j in range(v1 + 1, v2) if flat[j]["kind"] == "C" and not flat[j]["silent"]]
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
        pieces = []
        for j, s in enumerate(span):
            if j > 0 and s["w"] != span[j - 1]["w"]:
                pieces.append(" ")
            pieces.append(s["elided"] if s["kind"] == "ELIDED" else s["text"])

        nxt_v = v_idx[k + 1] if k + 1 < len(v_idx) else len(flat)
        cons = [s for s in flat[vi + 1 : nxt_v] if s["kind"] == "C" and not s["silent"]]
        c_count = sum(2 if c["double"] else 1 for c in cons)

        if v["long"]:
            wt, reason = "¯", f"by nature ({v['note'] or v['text']})"
        elif c_count >= 2:
            if len(cons) == 2 and not cons[0]["double"] and not cons[1]["double"] and cons[0]["base"] in STOPS and cons[1]["base"] in LIQUIDS:
                wt, reason = "?", f"muta cum liquida ({cons[0]['base']}+{cons[1]['base']})"
            else:
                if len(cons) == 2 and cons[1]["note"] in {
                    "consonantal i",
                    "intervocalic i (double)",
                }:
                    cluster = f"{cons[0]['base']} + consonantal i"
                elif len(cons) == 1 and cons[0]["double"]:
                    cluster = f"double {cons[0]['base']}"
                else:
                    cluster = "+".join(c["base"] for c in cons)
                wt, reason = "¯", f"by position ({cluster})"
        else:
            wt, reason = "˘", f"by nature ({v['text']})"

        last_w = span[-1]["w"]
        nxt_w = flat[starts[k + 1]]["w"] if k + 1 < len(v_idx) else -1
        word_end = last_w != nxt_w
        syls.append({
            "text": "".join(pieces),
            "weight": wt,
            "reason": reason,
            "word_end": word_end,
            "punct": puncts[last_w] if (word_end and last_w < len(puncts)) else "",
        })
    return syls


def scan_latin(line):
    steps = []
    words, puncts = _tokenize(line)
    steps.append(("tokenize", "Decompose Unicode macrons & classify V/C", _snap(words)))

    if n := _rewrite_qu_gu(words):
        steps.append(("labiovelar", f"Merged {n} qu/gu cluster(s)", _snap(words)))
    if n := _rewrite_consonantal_i(words):
        steps.append(("consonantal_i", f"Rewrote {n} consonantal i", _snap(words)))
    if n := _rewrite_diphthongs(words):
        steps.append(("diphthongs", f"Grouped {n} diphthong(s)", _snap(words)))
    if el := _rewrite_elision(words):
        steps.append(("elision", "Elided: " + ", ".join(el), _snap(words)))

    syls = _syllabify(words, puncts)
    steps.append(("syllabify", f"Produced {len(syls)} syllables", " ".join(f"{s['text']}({s['weight']})" for s in syls)))
    return {"original": line, "language": "latin", "syllables": syls, "steps": steps, "parses": match_hexameter(syls)}