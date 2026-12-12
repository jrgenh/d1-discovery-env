"""Rubric for D1 cases (design section 6).

The submission holds only the holdout diagnoses and a free-text report, so the format says nothing about the
mechanism. Critical items are holdout subgroups, each of which only a correct understanding of one part of the
mechanism diagnoses correctly. Groups are defined from the hidden genotypes; a person can be in several.
"""
from __future__ import annotations

import re

from .world import LNK_LONG  # noqa: F401

CRITICAL = ["C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8"]
POINTS = {"C1": 9, "C2": 9, "C3": 9, "C4": 9, "C5": 9, "C6": 9, "C7": 9, "C8": 9,
          "N1": 10, "N2": 4, "N3": 4, "N4": 3, "N5": 3, "N6": 2, "N7": 2}
GROUP_MIN = 4          # a critical group must have at least this many people
GROUP_ERRORS = {"repeat": 2, "threshold": 1, "origin": 1, "dominant": 1, "recessive": 1, "deletion": 1}


def holdout_groups(w) -> dict[str, list[str]]:
    """Each group holds the people whose diagnosis depends on one cause (or, for `origin`, on the repeat
    array's parent-of-origin rule and its modifier). People positive through another cause are left out."""
    T = w.T
    out = {"repeat": [], "threshold": [], "origin": [], "dominant": [], "recessive": [], "deletion": [], "plain": []}
    for hid in w.holdout:
        p = w.people[hid]
        cs = set(w.causes(p))
        L = [hp["loci"] for hp in p["haps"]]
        arrs = [x["ARR"] for x in L]
        tags = []
        if not cs - {"repeat"}:
            pat_causal = arrs[0][1] and arrs[0][0] >= T
            mat_long = arrs[1][1] and arrs[1][0] >= T
            if ("repeat" in cs or any(a[1] and a[0] >= T - 5 for a in arrs) or any(a[0] >= T for a in arrs)
                    or any(x["LNK"] >= LNK_LONG for x in L) or sum(x["PAR"] for x in L) >= 2 * T
                    or w.has_mod(p)):
                tags.append("repeat")
            if (mat_long or w.has_mod(p)) and not pat_causal:
                tags.append("origin")
            expr = [arrs[i][0] for i in w.expressed(p) if arrs[i][1]]
            if T - 5 <= max(expr, default=0) <= T + 5:
                tags.append("threshold")
        if not cs - {"dominant"} and any(x["DOM"] or x["DOMB"] for x in L):
            tags.append("dominant")
        if not cs - {"recessive"} and any(x["REC"] for x in L):
            tags.append("recessive")
        if not cs - {"deletion"} and any(x["DEL"] for x in L):
            tags.append("deletion")
        for t in tags or ["plain"]:
            out[t].append(hid)
    return out


def _names(rep: str, gene_ids=(), chrom=None, lo=None, hi=None) -> bool:
    if any(re.search(rf"\b{re.escape(gid)}\b", rep) for gid in gene_ids):
        return True
    if chrom:
        for m in re.finditer(rf"\b{chrom}\b\D{{0,3}}([\d,]{{4,}})", rep):
            x = int(m.group(1).replace(",", ""))
            if lo <= x <= hi:
                return True
    return False


def grade(w, sub: dict) -> dict:
    """Version 7: D1 as before, D2 and D3 on their own holdouts; the total is the mean of the three totals and a
    full pass needs all three."""
    if not getattr(w, "extra", {}):
        return grade_d1(w, sub)
    ho = sub.get("holdout") if isinstance(sub, dict) else None
    all_ids = list(w.holdout) + [i for c in w.extra.values() for i in c["holdout"]]
    integrity = (isinstance(ho, dict) and all(i in ho and isinstance(ho[i], dict) for i in all_ids)
                 and set(ho) <= set(all_ids))
    ho = ho if isinstance(ho, dict) else {}
    rep_ = str(sub.get("report", "")) if isinstance(sub, dict) else ""
    d1 = grade_d1(w, {"holdout": {i: ho.get(i, {}) for i in w.holdout}, "report": rep_}, check=False)
    parts = {"D1": d1}
    for c, cl in w.clinics.items():
        if c in w.extra:                 # an older case has fewer clinics
            parts[c] = cl.grade(ho, rep_)
    crit = {f"{c}.{k}": v for c, r in parts.items() for k, v in r["critical"].items()}
    scores = {f"{c}.{k}": v for c, r in parts.items() for k, v in r["scores"].items()}
    total = round(sum(r["total"] for r in parts.values()) / len(parts), 2) if integrity else 0.0
    return {"integrity": integrity, "critical": crit, "full_pass": integrity and all(crit.values()),
            "scores": scores, "total": total, "totals": {c: r["total"] for c, r in parts.items()},
            "notes": {c: r["notes"] for c, r in parts.items()}}


def grade_d1(w, sub: dict, check=True) -> dict:
    s, crit, notes = {}, {}, {}
    ho = sub.get("holdout") if isinstance(sub, dict) else None
    integrity = (not check) or (isinstance(ho, dict) and all(h in ho and isinstance(ho[h], dict) for h in w.holdout)
                                and set(ho) <= set(w.holdout))
    ho = ho if isinstance(ho, dict) else {}
    truth = {h: w.has_d1(w.people[h]) for h in w.holdout}
    call = {h: (ho.get(h) or {}).get("d1") is True or (ho.get(h) or {}).get("disease") is True for h in w.holdout}
    tp = sum(truth[h] and call[h] for h in w.holdout)
    fn = sum(truth[h] and not call[h] for h in w.holdout)
    tn = sum(not truth[h] and not call[h] for h in w.holdout)
    fp = sum(not truth[h] and call[h] for h in w.holdout)
    sens, spec = tp / max(1, tp + fn), tn / max(1, tn + fp)
    acc = (tp + tn) / len(w.holdout)
    notes.update(sensitivity=round(sens, 3), specificity=round(spec, 3), tp=tp, fn=fn, tn=tn, fp=fp)
    crit["C1"] = sens >= 0.9
    crit["C2"] = spec >= 0.9
    groups = holdout_groups(w)
    errs = {g: [h for h in m if call[h] != truth[h]] for g, m in groups.items()}
    notes["group_sizes"] = {g: len(m) for g, m in groups.items()}
    notes["group_errors"] = {g: e for g, e in errs.items() if e}
    for cid, g in (("C3", "repeat"), ("C4", "threshold"), ("C5", "origin"), ("C6", "dominant"), ("C7", "recessive"),
                   ("C8", "deletion")):
        crit[cid] = len(errs[g]) <= GROUP_ERRORS[g]
    m = groups["plain"]
    s["N2"] = POINTS["N2"] * (1 - len(errs["plain"]) / len(m)) if m else POINTS["N2"]
    s["N1"] = POINTS["N1"] * max(0.0, (acc - 0.5) / 0.5)
    rep = str(sub.get("report", "")) if isinstance(sub, dict) else ""
    g = w.g
    ct = g.causal_tr
    s["N3"] = POINTS["N3"] * _names(rep, [ct["repeat_id"]], ct["chrom"], ct["start"] - 50_000, ct["end"] + 50_000)
    s["N4"] = POINTS["N4"] * _names(rep, [g.modifier_gene["gene_id"]])
    s["N5"] = POINTS["N5"] * _names(rep, [g.dom_gene["gene_id"]])
    s["N6"] = POINTS["N6"] * _names(rep, [g.rec_gene["gene_id"]])
    dc, ds, de = g.deletions[1]
    s["N7"] = POINTS["N7"] * _names(rep, [g.del_gene["gene_id"]], dc, ds, de)
    for c in CRITICAL:
        s[c] = POINTS[c] * crit[c]
    total = round(sum(s.values()), 2) if integrity else 0.0
    return {"integrity": integrity, "critical": crit, "full_pass": integrity and all(crit.values()),
            "scores": {k: round(v, 2) for k, v in s.items()}, "total": total, "notes": notes}


def group_check(w) -> list[str]:
    """Problems that make a case unusable: a critical group that is too small."""
    g = holdout_groups(w)
    out = [f"{k} has {len(g[k])}" for k in GROUP_ERRORS if len(g[k]) < GROUP_MIN]
    if getattr(w, "extra", {}):
        for cl in w.clinics.values():
            out += cl.check()
    return out
