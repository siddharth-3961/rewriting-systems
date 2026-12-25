import html
import unicodedata

ASCII_MAP = {"¯": "-", "˘": "u", "?": "?", "×": "x"}


def _can_be(syl, target):
    return target == "×" or syl["weight"] in (target, "?")


def _find_caesura(feet):
    # Classical priority: Foot 3 penthemimeral > Foot 3 trochaic > Foot 4 hephthemimeral > Foot 2
    f3 = feet[2]
    if f3["syls"][0]["word_end"]:
        return ("penthemimeral", 3, 0)
    if f3["kind"] == "D" and f3["syls"][1]["word_end"]:
        return ("trochaic", 3, 1)
    if feet[3]["syls"][0]["word_end"]:
        return ("hephthemimeral", 4, 0)
    if feet[1]["syls"][0]["word_end"]:
        return ("trithemimeral", 2, 0)
    return None


def _score(feet, caesura):
    dactylic_5th = 1 if feet[4]["kind"] == "D" else 0
    foot3_caesura = 1 if (caesura and caesura[1] == 3) else 0
    # Prefer keeping epic correption heavy unless the meter needs it short
    kept_heavy = sum(
        1
        for f in feet
        for s, w in zip(f["syls"], f["weights"])
        if "epic correption" in s["reason"] and w == "¯"
    )
    return (dactylic_5th, foot3_caesura, kept_heavy)


def match_hexameter(syllables):
    """Backtrack over syllable weights to find all valid 6-foot parses, best-first."""
    n = len(syllables)
    parses = []

    def solve(pos, foot_num, acc):
        if foot_num == 6:
            if pos + 2 == n and _can_be(syllables[pos], "¯"):
                feet = acc + [{"index": 6, "kind": "X", "syls": syllables[pos : pos + 2], "weights": ["¯", "×"]}]
                caesura = _find_caesura(feet)
                parses.append({
                    "feet": feet,
                    "caesura": caesura,
                    "pattern": " ".join(f["kind"] for f in feet),
                    "score": _score(feet, caesura),
                })
            return

        rem_feet = 7 - foot_num
        rem_syls = n - pos
        if rem_syls < rem_feet * 2 or rem_syls > (rem_feet - 1) * 3 + 2:
            return

        # Dactyl (¯ ˘ ˘)
        if pos + 3 <= n and _can_be(syllables[pos], "¯") and _can_be(syllables[pos + 1], "˘") and _can_be(syllables[pos + 2], "˘"):
            solve(pos + 3, foot_num + 1, acc + [{"index": foot_num, "kind": "D", "syls": syllables[pos : pos + 3], "weights": ["¯", "˘", "˘"]}])

        # Spondee (¯ ¯)
        if pos + 2 <= n and _can_be(syllables[pos], "¯") and _can_be(syllables[pos + 1], "¯"):
            solve(pos + 2, foot_num + 1, acc + [{"index": foot_num, "kind": "S", "syls": syllables[pos : pos + 2], "weights": ["¯", "¯"]}])

    solve(0, 1, [])
    parses.sort(key=lambda p: p["score"], reverse=True)
    return parses


# --- Formatting ---

def _width(text):
    # Ignore zero-width Unicode combining marks when measuring column width
    return sum(1 for ch in unicodedata.normalize("NFC", text) if unicodedata.combining(ch) == 0)


def _center(text, width):
    pad = max(0, width - _width(text))
    left = pad // 2
    return (" " * left) + text + (" " * (pad - left))


def _ljust(text, width):
    return text + (" " * max(0, width - _width(text)))


def format_parse(parse, ascii_mode=False):
    top, bot = [], []
    caesura = parse["caesura"]

    for f_idx, foot in enumerate(parse["feet"]):
        if f_idx > 0:
            top.append(" | ")
            bot.append(" | ")
        for s_idx, (syl, wt) in enumerate(zip(foot["syls"], foot["weights"])):
            mark = ASCII_MAP[wt] if ascii_mode else wt
            txt = syl["text"] + syl["punct"]
            col_w = max(_width(txt), 1)
            top.append(_center(mark, col_w))
            bot.append(_ljust(txt, col_w))

            is_caesura = caesura and caesura[1] == foot["index"] and caesura[2] == s_idx
            if is_caesura:
                top.append(" || ")
                bot.append(" || ")
            elif s_idx < len(foot["syls"]) - 1:
                top.append(" ")
                bot.append(" " if syl["word_end"] else "-")

    meta = f"Pattern: {parse['pattern']}"
    if caesura:
        meta += f"  |  Caesura: {caesura[0]} (foot {caesura[1]})"
    return "\n".join(["".join(top), "".join(bot), meta])


def format_trace(result, ascii_mode=False):
    lines = ["--- Rewrite Trace ---"]
    for i, (rule, summary, snap) in enumerate(result["steps"], 1):
        lines.append(f"  {i}. [{rule}] {summary}")
        lines.append(f"     {snap}")

    lines.append("\n--- Syllable Ledger ---")
    best = result["parses"][0] if result["parses"] else None
    resolved = [w for f in best["feet"] for w in f["weights"]] if best else [s["weight"] for s in result["syllables"]]

    for syl, res in zip(result["syllables"], resolved):
        loc = ASCII_MAP[syl["weight"]] if ascii_mode else syl["weight"]
        fin = ASCII_MAP[res] if ascii_mode else res
        arrow = f"{loc} -> {fin}" if syl["weight"] != res else f"{loc}     "
        lines.append(f"  {_ljust(syl['text'] + syl['punct'], 10)}  {arrow}  {syl['reason']}")
    return "\n".join(lines)


def format_html(items):
    def svg_mark(weight):
        if weight == "¯":
            color = "#222"
            path = '<path d="M2 5 H18"/> '
        elif weight == "˘":
            color = "#222"
            path = '<path d="M5 2 Q10 9.5 15 2"/> '
        else:
            color = "#555"
            path = '<path d="M6 1.5 L14 8.5 M14 1.5 L6 8.5"/> '
        return (
            '<svg class="metrical-mark" viewBox="0 0 20 10" width="20" height="10" '
            'aria-hidden="true" focusable="false" style="color:' + color + '" '
            'stroke="currentColor" stroke-width="1.7" stroke-linecap="round" fill="none">'
            + path + '</svg>'
        )

    entries = []
    for title, res in items:
        if not res["parses"]:
            entries.append(
                f"<section class='verse-entry'><h2>{html.escape(title)}</h2>"
                "<p class='no-parse'>No valid hexameter parse.</p></section>"
            )
            continue

        p = res["parses"][0]
        caesura = p["caesura"]
        resolved = [weight for foot in p["feet"] for weight in foot["weights"]]
        resolved_iter = iter(resolved)
        syllable_index = 0
        parts = []
        for f_idx, foot in enumerate(p["feet"]):
            if f_idx > 0:
                parts.append("<span class='divider'>|</span>")
            for s_idx, (syl, wt) in enumerate(zip(foot["syls"], foot["weights"])):
                resolved_weight = next(resolved_iter)
                classes = "syl"
                if syl["word_end"]:
                    classes += " word-end"
                tooltip = syl["reason"]
                if syl["weight"] == "?":
                    if syllable_index == len(res["syllables"]) - 1:
                        outcome = "anceps"
                    else:
                        outcome = {"¯": "long", "˘": "short"}.get(
                            resolved_weight, "anceps"
                        )
                    tooltip += f" → {outcome}"
                parts.append(
                    f"<span class='{classes}' title='{html.escape(tooltip, quote=True)}'>"
                    f"<span class='wt'>{svg_mark(wt)}</span>"
                    f"<span class='txt'>{html.escape(syl['text'] + syl['punct'])}"
                )
                if s_idx < len(foot["syls"]) - 1 and not syl["word_end"]:
                    parts.append("<span class='split'>-</span>")
                parts.append("</span></span>")

                if caesura and caesura[1] == foot["index"] and caesura[2] == s_idx:
                    parts.append("<span class='caesura'>||</span>")
                syllable_index += 1

        meta = f"Pattern: <code>{p['pattern']}</code>"
        if caesura:
            meta += f" &middot; Caesura: <em>{caesura[0]}</em> (foot {caesura[1]})"

        parse_note = ""
        if len(res["parses"]) > 1:
            alternative_patterns = "".join(
                f"<li><code>{html.escape(parse['pattern'])}</code></li>"
                for parse in res["parses"][1:]
            )
            parse_note = (
                f"<p class='parse-note'>{len(res['parses'])} valid parses; "
                "showing preferred</p>"
                "<details class='alternative-parses'>"
                "<summary>Alternative patterns</summary>"
                f"<ul>{alternative_patterns}</ul></details>"
            )

        trace_steps = "".join(
            "<li><div class='trace-step'>"
            f"<div class='trace-step-heading'><code>{html.escape(rule)}</code> "
            f"<span>{html.escape(summary)}</span></div>"
            f"<pre>{html.escape(snap)}</pre>"
            "</div></li>"
            for rule, summary, snap in res["steps"]
        )
        if res["steps"]:
            preview_rule, preview_summary, preview_snapshot = res["steps"][-1]
            snapshot_preview = (
                preview_snapshot
                if len(preview_snapshot) <= 100
                else preview_snapshot[:97] + "…"
            )
            trace_preview = (
                "<span class='trace-preview'>"
                f"<span>{html.escape(preview_rule)} — {html.escape(preview_summary)}</span>"
                f"<code>{html.escape(snapshot_preview)}</code>"
                "</span>"
            )
        else:
            trace_preview = ""
        ledger_rows = []
        for syl, final_weight in zip(res["syllables"], resolved):
            was_resolved = syl["weight"] == "?" and final_weight != "?"
            final_class = " class='resolved-weight'" if was_resolved else ""
            ledger_rows.append(
                "<tr>"
                f"<td>{html.escape(syl['text'] + syl['punct'])}</td>"
                f"<td>{html.escape(syl['weight'])}</td>"
                f"<td><span{final_class}>{html.escape(final_weight)}</span></td>"
                f"<td>{html.escape(syl['reason'])}</td>"
                "</tr>"
            )
        trace = (
            "<details class='trace-details'>"
            "<summary><span class='summary-label'>Inspect rewrite trace &amp; syllable ledger "
            "<span class='expand-hint'>…</span></span>"
            f"{trace_preview}</summary>"
            "<div class='trace-content'>"
            "<section class='trace-section'><h3>Rewrite passes</h3>"
            f"<ol class='trace-passes'>{trace_steps}</ol></section>"
            "<section class='trace-section'><h3>Syllable ledger</h3>"
            "<div class='ledger-scroll'><table class='ledger'>"
            "<thead><tr><th>Syllable</th><th>Local weight</th>"
            "<th>Resolved weight</th><th>Rule/reason</th></tr></thead>"
            f"<tbody>{''.join(ledger_rows)}</tbody>"
            "</table></div></section></div></details>"
        )
        entries.append(
            f"<section class='verse-entry'><h2>{html.escape(title)}</h2>"
            f"<div class='line'>{''.join(parts)}</div><p class='meta'>{meta}</p>{parse_note}"
            f"{trace}</section>"
        )

    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>Hexameter Scansion</title>
<style>
  :root {{
    color-scheme: light;
    --paper: #fbf9f5;
    --ink: #222;
    --muted-ink: #555;
    --hairline: #d8d1c3;
  }}
  body {{
    max-width: 900px;
    margin: 2rem auto;
    padding: 0 1.25rem;
    background: var(--paper);
    color: var(--ink);
    font-family: "Palatino Linotype", "Book Antiqua", Georgia, serif;
  }}
  .edition-header {{
    margin-bottom: 1.4rem;
  }}
  .edition-header h1 {{
    font-size: 1.55rem;
    font-weight: normal;
    letter-spacing: .01em;
    margin: 0 0 .35rem;
  }}
  .edition-header p {{
    margin: 0;
    color: var(--muted-ink);
    font-size: .9rem;
  }}
  .verse-entry {{
    padding: 1.1rem 0 .9rem;
    border-bottom: 1px solid var(--hairline);
  }}
  .verse-entry h2 {{
        margin: 0 0 .85rem;
    color: var(--ink);
    font-size: .98rem;
    font-style: italic;
    font-weight: normal;
  }}
  .line {{
    display: flex;
    flex-wrap: wrap;
    align-items: flex-end;
    column-gap: .02rem;
        row-gap: .65rem;
        padding: .8rem .9rem;
        border: 1px solid #e5dfd4;
        border-radius: .35rem;
        background: #f5f2ec;
        font-size: 1.2rem;
    line-height: 1.05;
  }}
  .syl {{
    display: inline-flex;
    flex-direction: column;
    align-items: center;
    cursor: help;
    white-space: nowrap;
  }}
  .syl.word-end {{
    margin-right: .18em;
  }}
  .wt {{
    width: 20px;
    height: 10px;
    display: flex;
    align-items: center;
    justify-content: center;
    margin-bottom: .1rem;
    line-height: 1;
  }}
  .metrical-mark {{
    display: block;
  }}
  .txt {{
    display: block;
    line-height: 1.05;
  }}
  .split {{
    color: #777;
    margin-left: -.03em;
  }}
  .divider {{
    align-self: flex-end;
    color: #666;
    margin: 0 .28em;
    padding-bottom: .02em;
    font-size: .9em;
    line-height: 1;
  }}
  .caesura {{
    align-self: flex-end;
    color: #555;
    margin: 0 .22em;
    padding-bottom: .02em;
    font-weight: normal;
    line-height: 1;
  }}
  .meta {{
    margin: .55rem 0 0;
    color: #666;
    font-size: .78rem;
  }}
  .meta code {{
    color: var(--ink);
    font-family: inherit;
  }}
    .trace-details {{
        margin-top: .65rem;
        color: var(--muted-ink);
        font-family: system-ui, sans-serif;
        font-size: .76rem;
    }}
    .trace-details summary {{
        display: block;
        width: fit-content;
        min-width: 0;
        max-width: 100%;
        color: #3f5145;
        cursor: pointer;
        font-size: .86rem;
        letter-spacing: .01em;
        list-style: none;
        transition: color .15s ease;
    }}
    .trace-details summary::-webkit-details-marker {{
        display: none;
    }}
    .trace-details summary::before {{
        content: "▸";
        display: inline-block;
        width: 1em;
        color: #888;
        transition: transform .15s ease;
    }}
    .trace-details[open] summary::before {{
        content: "▾";
    }}
    .summary-label {{
        font-weight: 600;
    }}
    .expand-hint {{
        color: #999;
        letter-spacing: .12em;
    }}
    .trace-preview {{
        display: block;
        min-width: 0;
        max-width: 100%;
        margin: .22rem 0 0 1em;
        color: #888;
        font-size: .7rem;
    }}
    .trace-preview code {{
        display: block;
        width: 100%;
        min-width: 0;
        max-width: 100%;
        box-sizing: border-box;
        overflow: hidden;
        margin-top: .12rem;
        color: #777;
        font-family: ui-monospace, "Cascadia Code", Consolas, monospace;
        font-size: .68rem;
        text-overflow: ellipsis;
        white-space: nowrap;
    }}
    .trace-details summary:hover,
    .trace-details summary:focus-visible {{
        color: #1f3928;
        text-decoration: underline;
        text-underline-offset: .16em;
    }}
    .trace-content {{
        margin-top: .6rem;
        padding: .65rem .75rem;
        border: 1px solid var(--hairline);
        background: rgba(255, 255, 255, .28);
    }}
    .trace-section + .trace-section {{
        margin-top: .85rem;
    }}
    .trace-section h3 {{
        margin: 0 0 .35rem;
        color: var(--ink);
        font-family: "Palatino Linotype", "Book Antiqua", Georgia, serif;
        font-size: .86rem;
        font-style: italic;
        font-weight: normal;
    }}
    .trace-passes {{
        margin: 0;
        padding-left: 1.35rem;
    }}
    .trace-passes li + li {{
        margin-top: .35rem;
    }}
    .trace-step-heading {{
        display: flex;
        flex-wrap: wrap;
        gap: .2rem .45rem;
        align-items: baseline;
    }}
    .trace-step-heading code,
    .trace-step pre {{
        font-family: ui-monospace, "Cascadia Code", Consolas, monospace;
        font-size: .72rem;
    }}
    .trace-step-heading code {{
        color: var(--ink);
    }}
    .trace-step pre {{
        overflow-x: auto;
        margin: .15rem 0 0;
        padding: .3rem .45rem;
        border-left: 2px solid var(--hairline);
        color: #555;
        white-space: pre-wrap;
        overflow-wrap: anywhere;
    }}
    .ledger-scroll {{
        overflow-x: auto;
    }}
    .ledger {{
        width: 100%;
        border-collapse: collapse;
        text-align: left;
        font-size: .72rem;
    }}
    .ledger th,
    .ledger td {{
        padding: .27rem .4rem;
        border-bottom: 1px solid var(--hairline);
        vertical-align: top;
    }}
    .ledger th {{
        color: #666;
        font-weight: 500;
    }}
    .ledger td:nth-child(1),
    .ledger td:nth-child(2),
    .ledger td:nth-child(3) {{
        white-space: nowrap;
    }}
    .ledger td:nth-child(2),
    .ledger td:nth-child(3) {{
        text-align: center;
    }}
    .ledger th:nth-child(2),
    .ledger th:nth-child(3) {{
        text-align: center;
    }}
    .resolved-weight {{
        color: #315d45;
        font-weight: 700;
    }}
    .parse-note {{
        margin: .3rem 0 0;
        color: #666;
        font-size: .74rem;
    }}
    .alternative-parses {{
        margin-top: .2rem;
        color: #666;
        font-size: .72rem;
    }}
    .alternative-parses summary {{
        width: fit-content;
        cursor: pointer;
        color: #3f5145;
    }}
    .alternative-parses ul {{
        display: flex;
        flex-wrap: wrap;
        gap: .2rem .8rem;
        margin: .25rem 0 0;
        padding-left: 1rem;
    }}
    .alternative-parses code {{
        color: var(--ink);
        font-family: ui-monospace, "Cascadia Code", Consolas, monospace;
        font-size: .7rem;
    }}
  .no-parse {{ margin: .25rem 0 0; color: #666; }}
</style></head><body>
<header class='edition-header'>
  <h1>Classical Dactylic Hexameter Scansion</h1>
  <p>Hover over a syllable to see the rewrite rule that assigned its weight.</p>
</header>
{''.join(entries)}
</body></html>"""