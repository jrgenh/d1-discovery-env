"""Saving and loading a case, and the agent-visible files."""
from __future__ import annotations

import csv
import io
import json
from pathlib import Path

from .genome import CHROMS, chrom_len
from .world import World


def save_world(w: World, path: Path):
    people = {}
    for pid, p in w.people.items():
        q = {k: v for k, v in p.items() if k != "haps"}
        q["haps"] = [{"seg": hp["seg"], "loci": hp["loci"]} for hp in p["haps"]]
        people[pid] = q
    path.write_text(json.dumps({"spec": w.spec, "budget": getattr(w, "budget", None), "people": people,
                                "holdout": w.holdout, "validation": getattr(w, "validation", []),
                                "extra": getattr(w, "extra", {}),
                                "families": w.families,
                                "modifier_gene": w.g.modifier_gene["gene_id"],
                                "causal_tr": w.g.causal_tr["repeat_id"], "paralog_tr": w.g.paralog_tr["repeat_id"],
                                "linked_tr": w.g.linked_tr["repeat_id"],
                                "promoter": w.g.promoter}))


def load_world(path: Path) -> World:
    d = json.loads(Path(path).read_text())
    w = World(d["spec"])
    w.people = d["people"]
    w.holdout = d["holdout"]
    w.validation = d.get("validation", [])
    w.extra = d.get("extra", {})
    from .clinics import restore
    restore(w)
    w.families = d["families"]
    w.budget = d.get("budget")
    assert w.g.modifier_gene["gene_id"] == d["modifier_gene"], "genome rebuild mismatch"
    return w


def _csv(rows, header):
    s = io.StringIO()
    wr = csv.writer(s, lineterminator="\n")
    wr.writerow(header)
    wr.writerows(rows)
    return s.getvalue()


def visible_files(w: World) -> dict[str, str]:
    g = w.g
    files = {}
    clinics = {"d1": ("D1", w.holdout, getattr(w, "validation", []))}
    for c, v in getattr(w, "extra", {}).items():
        clinics[c.lower()] = (c, v["holdout"], v["validation"])
    for folder, (clinic, hids, vids) in clinics.items():
        skip = set(hids) | set(vids)
        coh = sorted((p for p in w.people.values() if p.get("clinic", "D1") == clinic and p["id"] not in skip
                      and "severity" in p), key=lambda p: p["id"])
        files[f"{folder}/cohort.csv"] = _csv(
            [[p["id"], p["family"] or "", p["father"] or "", p["mother"] or "", p["sex"], p["age"],
              "yes" if p["alive"] else "no", p["severity"], "yes" if p["sample"] else "no"] for p in coh],
            ["person_id", "family_id", "father", "mother", "sex", "age", "alive", "severity", "sample"])
        for name, ids in (("holdout", hids), ("validation", vids)):
            if ids:
                files[f"{folder}/{name}.csv"] = _csv(
                    [[p["id"], p["sex"], p["age"], p["father"] or "", p["mother"] or ""]
                     for p in (w.people[i] for i in ids)], ["person_id", "sex", "age", "father", "mother"])
    files["reference/chromosomes.csv"] = _csv([[c, chrom_len(c)] for c in CHROMS], ["chrom", "length_bp"])
    files["reference/genes.csv"] = _csv(
        [[x["gene_id"], x["chrom"], x["start"], x["end"], x["strand"], "; ".join(x["domains"])]
         for x in sorted(g.genes, key=lambda x: (CHROMS.index(x["chrom"]), x["start"]))],
        ["gene_id", "chrom", "start", "end", "strand", "domains"])
    files["reference/tandem_repeats.csv"] = _csv(
        [[t["repeat_id"], t["chrom"], t["start"], t["end"], t["unit_bp"], t["reference_units"], t["family"]]
         for t in g.trs],
        ["repeat_id", "chrom", "start", "end", "unit_bp", "reference_units", "unit_family"])
    files["reference/gene_domains.csv"] = _csv(
        [[gid, d, st, en] for gid, ivs in sorted(g.domain_iv.items()) for d, st, en in ivs],
        ["gene_id", "domain", "start", "end"])
    rows = []
    for c, k in g.array_markers():
        ref, alt = g.grid_bases(c, k)
        rows.append([f"m{CHROMS.index(c) + 1:02d}_{k:05d}", c, g.grid_pos(c, k), ref, alt])
    files["reference/snp_array_markers.csv"] = _csv(rows, ["marker_id", "chrom", "pos", "ref", "alt"])
    if getattr(w, "extra", {}):
        for c in w.clinics.values():
            files.update(c.reference_files())
    return files
