"""Markdown and TSV reports of a comparison."""
import math

KEYS = ["W", "AUROC_A_O", "AUROC_B_O", "D_O", "id_lo", "id_hi", "c_star", "h",
        "AUROC_A_U", "AUROC_B_U", "D_U", "AUROC_A_target", "AUROC_B_target", "D_target",
        "regional_term", "c", "ratio",
        "AP_A_O", "AP_B_O", "dAP_O", "AP_A_U", "AP_B_U", "dAP_U",
        "AP_A_target", "AP_B_target", "dAP_target", "G_AP"]
MINUS = "−"
SYMBOL = {"D_O": "Δ_O", "D_U": "Δ_U", "c": "c", "c_star": "c*", "D_target": "Δ_target", "h": "h",
          "dAP_O": "ΔAP_O", "dAP_target": "ΔAP_target", "G_AP": "G_AP"}


def version():
    from . import __version__
    return __version__


def _nan(x):
    return x is None or (isinstance(x, float) and math.isnan(x))


def num(x, d=4, signed=False):
    if _nan(x):
        return "n/a"
    if isinstance(x, float) and math.isinf(x):
        return "∞"
    s = f"{x:+.{d}f}" if signed else f"{x:.{d}f}"
    return s.replace("-", MINUS)


def iv(ci, d=4, signed=True):
    if not ci or all(_nan(v) for v in ci):
        return ""
    return f"({num(ci[0], d, signed)}, {num(ci[1], d, signed)})"


def count(x):
    if _nan(x):
        return "n/a"
    return f"{x:,.0f}" if float(x).is_integer() else f"{x:,.3f}"


def _sign_word(x):
    return "positive" if x > 0 else "negative" if x < 0 else "zero"


def _denominators(res, meta):
    den, p = res["denominators"], res["point"]
    out = ["| | Positives | Eligible negatives (O) | Excluded negatives (U) | Excluded share |",
           "|---|---|---|---|---|",
           f"| Rows scored by both models | {count(den['n_pos'])} | {count(den['n_O'])} | "
           f"{count(den['n_U'])} | {num(den['W_rows'], 4)} |"]
    if any(den[k] != den[n] for k, n in (("weight_pos", "n_pos"), ("weight_O", "n_O"), ("weight_U", "n_U"))):
        out.append(f"| Weight of those rows | {count(den['weight_pos'])} | {count(den['weight_O'])} | "
                   f"{count(den['weight_U'])} | {num(den['W_weighted_rows'], 4)} |")
    if den.get("target_eligible") is not None:
        out.append(f"| Target | | {count(den['target_eligible'])} | {count(den['target_excluded'])} | "
                   f"{num(p['W'], 4)} |")
    out.append("")
    src = {"target counts": "from the target counts, held fixed in every replicate",
           "given target share": "given directly, held fixed in every replicate; no denominators were supplied",
           "weighted rows": "the weighted excluded share of the scored negatives",
           "rows": "the excluded share of the scored negatives"}[den["W_used_source"]]
    out.append(f"W used: **{num(p['W'], 4)}** ({src}).")
    if den["W_used_source"] in ("target counts", "given target share") and abs(den["W_rows"] - p["W"]) >= 0.05:
        out.append(f"The scored rows' own excluded share ({num(den['W_rows'], 4)}) differs from the target's "
                   f"({num(p['W'], 4)}). Each region's rows are weighted to the region's target share; "
                   "the rows' share would misstate the target.")
    left = []
    for key, what in (("missing_score_A_only", f"without a score from {meta['name_a']}"),
                      ("missing_score_B_only", f"without a score from {meta['name_b']}"),
                      ("missing_both_scores", "without a score from either model"),
                      ("other_label", "with a label other than 1/0")):
        if den[key]:
            left.append(f"{count(den[key])} {what}")
    out.append("Rows left out: " + ("; ".join(left) if left else "none") +
               f" (of {count(den['rows_in_input'])} rows).")
    if "bootstrap" in res:
        b = res["bootstrap"]
        unit = ("clusters" if b["scheme"] == "cluster"
                else "entities (a row's weight is the product of its two entities' Poisson(1) weights)")
        out.append(f"Intervals: 95% percentiles of {count(b['replicates'])} bootstrap replicates over "
                   f"{count(den['units_in_input'])} {unit}, {count(den['units_in_comparison'])} of them in "
                   f"this comparison; {count(b['redraws'])} replicates redrawn because the positives or a "
                   "region received no weight.")
    return out


def _sections(res, meta):
    p, ci = res["point"], res["ci95"]
    A, B = meta["name_a"], meta["name_b"]
    W, d_o = p["W"], p["D_O"]
    out = ["### 1. The eligible region", "",
           f"| | {A} | {B} | Δ_O (95% interval) |", "|---|---|---|---|",
           f"| AUROC on O | {num(p['AUROC_A_O'])} | {num(p['AUROC_B_O'])} | "
           f"{num(d_o, signed=True)} {iv(ci.get('D_O'))} |", ""]
    if res.get("unit_D_O") is not None:
        out += [f"With unit weights, as sampled, Δ_O would be {num(res['unit_D_O'], signed=True)}; the "
                f"difference, {num(d_o - res['unit_D_O'], signed=True)}, is the second term of (2): the "
                "benchmark's weighting inside O.", ""]
    out += ["### 2. What the eligible region can settle", ""]
    if W == 0:
        out += ["W = 0: the eligible region is the whole target, so Δ_O is the target difference.", ""]
    else:
        # core.identification_interval sets endpoints within rounding error of zero to
        # zero, so these comparisons and the M4 line below use one boundary decision.
        lo, hi = p["id_lo"], p["id_hi"]
        if lo > 0 or hi < 0:
            lead = A if lo > 0 else B
            verdict = (f"It excludes zero: {lead} leads on the target for every excluded-region behaviour "
                       "this model allows.")
        elif lo == 0 or hi == 0:
            safe = A if lo == 0 else B
            verdict = (f"One endpoint is zero: {safe} cannot trail on the target, but a tie is allowed, so no "
                       "strict ordering is identified.")
        else:
            verdict = ("It contains zero: without assumptions about U the target ordering is not identified. "
                       "This does not show that a reversal has occurred.")
        out.append(f"- Identification interval for Δ_target, letting the excluded-region difference take any "
                   f"value from −1 to 1: [{num(lo, signed=True)}, {num(hi, signed=True)}]. {verdict}")
        need = W / (1 - W) if W < 1 else math.inf
        if W > 0.5:
            out.append(f"- W = {num(W, 3)} exceeds one half, so no eligible-region advantage could identify a "
                       "strict ordering without assumptions about U.")
        elif W == 0.5:
            out.append("- W = 0.5: even |Δ_O| = 1 would leave a tie possible, so no eligible-region advantage "
                       "could identify a strict ordering without assumptions about U.")
        else:
            rel = "above" if lo > 0 or hi < 0 else "equal to" if lo == 0 or hi == 0 else "below"
            out.append(f"- A strict ordering is identified exactly when |Δ_O| > W/(1 − W) = {num(need)}; at "
                       f"equality a tie is allowed. Here |Δ_O| = {num(abs(d_o))} is {rel} that. "
                       "W ≤ 0.5 alone certifies nothing.")
        out.append(f"- Break-even regional difference c* = |Δ_O|/W = {num(p['c_star'])} "
                   f"{iv(ci.get('c_star'), signed=False)}: the sign of Δ_O persists whenever "
                   "c = |Δ_U − Δ_O| is below it.")
    if "h" in p:
        tiers = ", ".join(f"{t['tier']} ({count(t['n_O'])})" for t in res["tiers"])
        ratio = (f"; c*/h = {num(p['c_star'] / p['h'], 2)}" if not _nan(p["h"]) and p["h"] > 0
                 and not _nan(p["c_star"]) else "")
        out.append(f"- Within-O scale h = {num(p['h'])} {iv(ci.get('h'), signed=False)}, the largest deviation "
                   f"of a tier's Δ from Δ_O over tiers {tiers}{ratio}. h is a reference scale set by the "
                   "chosen tiers, not a bound on the excluded region.")
    out.append("")
    if "D_target" not in p:
        out += ["### 3. The excluded region", "",
                "No excluded negatives carry scores from both models, so only the readings above are "
                "available. Scoring a sample of U would give Δ_U, Δ_target and c.", ""]
        return out
    out += ["### 3. The excluded region, measured", "",
            f"| | {A} | {B} | Δ (95% interval) |", "|---|---|---|---|",
            f"| AUROC on U | {num(p['AUROC_A_U'])} | {num(p['AUROC_B_U'])} | "
            f"Δ_U {num(p['D_U'], signed=True)} {iv(ci.get('D_U'))} |",
            f"| AUROC on the target | {num(p['AUROC_A_target'])} | {num(p['AUROC_B_target'])} | "
            f"Δ_target {num(p['D_target'], signed=True)} {iv(ci.get('D_target'))} |", ""]
    c, cs = p["c"], p["c_star"]
    same = (p["D_target"] > 0) == (d_o > 0) and p["D_target"] != 0
    out.append(f"- Regional term W(Δ_U − Δ_O) = Δ_target − Δ_O = {num(p['regional_term'], signed=True)} "
               f"{iv(ci.get('regional_term'))}.")
    if not _nan(cs):
        rel = "below" if c < cs else "at or above"
        out.append(f"- c = {num(c)} {iv(ci.get('c'), signed=False)} is {rel} c* = {num(cs)}; Δ_target has "
                   f"{'the same sign as' if same else 'the opposite sign to'} Δ_O.")
    if "h" in p and not _nan(p["h"]) and p["h"] > 0:
        out.append(f"- c/h = {num(c / p['h'], 2)}: variation within O "
                   f"{'understates' if c > p['h'] else 'does not understate'} the change across regions.")
    if d_o != 0:
        out.append(f"- Δ_target/Δ_O = {num(p['ratio'], 2, signed=True)} {iv(ci.get('ratio'), 2)}.")
    if "outcome" in res:
        out.append(f"- Outcome under the paper's four-way rule: **{res['outcome']}** (reversal if the signs differ "
                   "and Δ_target's interval excludes zero; shrinkage if |Δ_target| ≤ |Δ_O|/2; amplification if "
                   "|Δ_target| > |Δ_O| and c exceeds the half-width of Δ_O's interval; stable otherwise).")
        out.append(f"- Reading under the paper's ratio rule: **{res['reading']}** (a reversal needs opposite "
                   "signs with both intervals excluding zero; otherwise the ratio is read only when Δ_O's "
                   "interval excludes zero).")
    else:
        out.append("- Outcome labels need bootstrap intervals (give clusters or endpoints).")
    if W > 0:
        eps = abs(p["regional_term"]) / (4 * W)
        out.append(f"- Label error: if at most a share ε of each region's scored negatives were undetected "
                   f"positives, each AUROC could move by at most ε and the regional term by at most 4Wε. "
                   f"The implied lower bound on the common cap needed to cancel the change is "
                   f"approximately {num(100 * eps, 2)}%.")
    out.append("")
    return out


def _ap(res, meta):
    p, ci = res["point"], res["ci95"]
    if "dAP_O" not in p:
        return []
    A, B = meta["name_a"], meta["name_b"]
    out = [f"### Average precision at a fixed positive share (π = {num(res['ap_share'], 4)})", "",
           f"| Negatives | {A} | {B} | ΔAP (95% interval) |", "|---|---|---|---|",
           f"| O | {num(p['AP_A_O'])} | {num(p['AP_B_O'])} | {num(p['dAP_O'], signed=True)} {iv(ci.get('dAP_O'))} |"]
    if "dAP_U" in p:
        out += [f"| U | {num(p['AP_A_U'])} | {num(p['AP_B_U'])} | {num(p['dAP_U'], signed=True)} "
                f"{iv(ci.get('dAP_U'))} |",
                f"| Target | {num(p['AP_A_target'])} | {num(p['AP_B_target'])} | "
                f"{num(p['dAP_target'], signed=True)} {iv(ci.get('dAP_target'))} |", "",
                f"G_AP = ΔAP_target − ΔAP_O = {num(p['G_AP'], signed=True)} {iv(ci.get('G_AP'))}."]
    out += ["", "Every region keeps the same positives at the same share π. AP uses score thresholds. "
            "The linear mixture identity, c* and h above apply to full AUROC only.", ""]
    return out


NOTES = [
    "### Notes", "",
    "- Δ = AUROC(A) − AUROC(B) with ties counted as one half. Δ_target = (1 − W)Δ_O + WΔ_U holds exactly because "
    "AUROC is linear in the negative mixture.",
    "- The identification interval describes what the excluded region could change; it is not a confidence "
    "interval. Bootstrap intervals describe variability among the resampled units, not uncertainty about "
    "candidates that were never scored.",
    "- W ≤ 0.5 is not a certificate: below one half the size of the eligible-region gap still decides whether the "
    "ordering is identified.",
    "",
]


def _extra(g):
    out = []
    def limits(pair):
        return "—" if pair is None else f"[{pair[0]:+.7g}, {pair[1]:+.7g}]"
    if "fixed_W_projection" in g:
        out += ["### Eligible sampling uncertainty and unrestricted U", "",
                "Fixed-W projection of the 95% bootstrap interval for Δ_O: " +
                limits(g["fixed_W_projection"]) + ". Coverage depends on the underlying bootstrap.", ""]
    if "score_bounds" in g:
        out += ["### Unrestricted score completions", "",
                "| Metric | A − B on O | Possible target extremes | Measured target |",
                "|---|---:|---:|---:|"]
        for name, r in g["score_bounds"].items():
            target = f"{r['D_target']:+.7g}" if "D_target" in r else "—"
            out.append(f"| {name} | {r['D_O']:+.7g} | {limits((r['lower'],r['upper']))} | {target} |")
        out += ["", "Extremes condition on positive and eligible scores. Raw partial areas use linear ROC "
                "interpolation up to the stated FPR. A strict partial-area ranking requires W below both "
                "the cutoff and one half. AP uses the specified share and groups ties.", ""]
    if "deletion" in g:
        d = g["deletion"]
        out += ["### Paired negative deletions at fixed W", "",
                "| O / U caps | Max rows O / U | Before scoring U | Measured target | Target minus O |",
                "|---|---|---|---|---|"]
        for r in d["curve"]:
            n = "—" if r["k_U"] is None else r["k_U"]
            out.append(f"| {r['cap_O']:.6g} / {r['cap_U']:.6g} | {r['k_O']} / {n} | "
                       f"{limits(r['eligible_only'])} | {limits(r.get('target'))} | {limits(r.get('change'))} |")
        out += ["", "Caps apply separately within regions. Positive labels stay fixed. These are separate "
                "extrema over whole-row deletions, not contamination estimates or sampling intervals.", ""]
        for name, hit in d.get("first_loss", {}).items():
            val = "no such cap below 1" if hit is None else (
                f"{hit['cap']:.8%} (at most {hit['k_O']} in O and {hit['k_U']} in U)")
            out.append(f"- First common cap allowing loss of the strict sign ({name}): {val}.")
        out.append("")
    return out


def markdown(result):
    meta = result.meta
    A, B = meta["name_a"], meta["name_b"]
    out = [f"# negscope: {A} vs {B}", "",
           f"Δ = AUROC({A}) − AUROC({B}). Positives are fixed; the eligibility rule splits the negatives into the "
           "eligible region O and the excluded region U." +
           (f" Input: `{meta['source']}`." if meta.get("source") else ""), ""]
    groups = result.groups
    if len(groups) == 1:
        res = groups[0]
        out += ["## Denominators", ""] + _denominators(res, meta) + [""]
        out += _sections(res, meta) + _ap(res, meta) + _extra(res)
    else:
        by = meta["columns"].get("by")
        measured = all("D_target" in g["point"] for g in groups)
        head = ["Group", "W", "Δ_O", "c*"] + (["h"] if all("h" in g["point"] for g in groups) else [])
        if measured:
            head += ["Δ_U", "c", "Δ_target", "Sign persists"]
        out += [f"## Summary over {len(groups)} groups of `{by}`", "",
                "| " + " | ".join(head) + " |", "|" + "---|" * len(head)]

        def row(name, p, persists):
            cells = [name, num(p["W"], 3), num(p["D_O"], signed=True), num(p["c_star"])]
            if "h" in head:
                cells.append(num(p.get("h")))
            if measured:
                cells += [num(p["D_U"], signed=True), num(p["c"]), num(p["D_target"], signed=True), persists]
            return "| " + " | ".join(cells) + " |"
        for g in groups:
            out.append(row(str(g["group"]), g["point"], "yes" if g.get("sign_persists") else "no"))
        s = result.summary
        out.append(row("Mean", s["point"], s.get("sign_persists", "")))
        out.append("")
        if s["ci95"]:
            keys = [k for k in ("D_O", "D_U", "c", "c_star", "D_target", "h", "dAP_O", "dAP_target", "G_AP")
                    if k in s["ci95"]]
            out.append("Means over groups, with 95% intervals from replicate-wise means: " + "; ".join(
                f"{SYMBOL[k]} {num(s['point'][k], signed=k not in ('c', 'c_star', 'h'))} "
                f"{iv(s['ci95'][k], signed=k not in ('c', 'c_star', 'h'))}" for k in keys) + ".")
            out.append("")
        for g in groups:
            out += [f"## Group {by} = {g['group']}", ""] + _denominators(g, meta) + [""]
            out += _sections(g, meta) + _ap(g, meta) + _extra(g)
    out += NOTES
    out.append(f"negscope {version()}; options: " + ", ".join(
        f"{k}={v}" for k, v in meta.items() if k not in ("columns", "source", "name_a", "name_b") and v is not None))
    return "\n".join(out) + "\n"


def _cell(x):
    if x is None:
        return ""
    if isinstance(x, float):
        return "" if math.isnan(x) else repr(float(x))
    return str(x)


def _flat(g):
    out = {}
    def bounds(prefix, pair):
        out[prefix + "_min"], out[prefix + "_max"] = pair
    if "fixed_W_projection" in g:
        bounds("fixed_W_projection", g["fixed_W_projection"])
    for key, r in g.get("score_bounds", {}).items():
        for field in ("D_O", "lower", "upper", "D_target", "W_ceiling"):
            if field in r:
                out[key + "_" + field] = r[field]
    for i, row in enumerate(g.get("deletion", {}).get("curve", [])):
        for k, v in row.items():
            key = f"trim{i}_{k}"
            if isinstance(v, list):
                bounds(key, v)
            else:
                out[key] = v
    for name, hit in g.get("deletion", {}).get("first_loss", {}).items():
        for k in ("cap", "k_O", "k_U"):
            out[f"loss_{name}_{k}"] = hit[k] if hit else None
    return out


def tsv(result):
    meta = result.meta
    rows = [(g["group"], g) for g in result.groups]
    if result.summary is not None:
        rows.append(("mean", result.summary))
    keys = [k for k in KEYS if any(k in r["point"] for _, r in rows)]
    head = ["group", "model_A", "model_B", "n_pos", "n_O", "n_U", "W_source"]
    for k in keys:
        head += [k, k + "_lo", k + "_hi"]
    head += ["sign_persists", "outcome", "reading", "ap_share"]
    extras = list(dict.fromkeys(k for _, r in rows for k in _flat(r)))
    lines = ["\t".join(head + extras)]
    for name, r in rows:
        den = r.get("denominators", {})
        cells = [_cell(name), meta["name_a"], meta["name_b"], _cell(den.get("n_pos")), _cell(den.get("n_O")),
                 _cell(den.get("n_U")), _cell(den.get("W_used_source"))]
        for k in keys:
            ci = r["ci95"].get(k, [None, None])
            cells += [_cell(r["point"].get(k)), _cell(ci[0]), _cell(ci[1])]
        cells += [_cell(r.get("sign_persists")), _cell(r.get("outcome")), _cell(r.get("reading")),
                  _cell(r.get("ap_share"))]
        more = _flat(r)
        lines.append("\t".join(cells + [_cell(more.get(k)) for k in extras]))
    return "\n".join(lines) + "\n"
