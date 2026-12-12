"""Reference solver. It reads only the agent's files and what the laboratory returns, and orders through the
same Lab interface the agent's client uses. It proves the case is solvable within budget; it is not the only
way to solve it.
"""
from __future__ import annotations

import csv
import json
import math
import shutil
import statistics
from collections import Counter, defaultdict
from pathlib import Path

from .case import load_world
from .grade import grade
from .lab import Lab

UP = 10_000            # promoter search span upstream of a repeat


class OutOfBudget(Exception):
    pass


class Solver:
    def __init__(self, case: Path, run: Path):
        from .__main__ import write_agent_files
        if run.exists():
            shutil.rmtree(run)
        w = load_world(case / "hidden" / "world.json")
        self.world = w            # only to know which clinics exist and to run their solver steps
        write_agent_files(w, run)
        self.lab = Lab(case, run)
        self.lab.ledger.update(spent=0, orders=[], validations=[], budget=w.budget)   # the solver's own run only
        self.lab.done = {}
        self.lab._save()
        self.run = run
        self.log = []
        rd = lambda n: list(csv.DictReader(open(run / n)))
        d1 = "d1/" if (run / "d1").exists() else ""
        self.cohort = {r["person_id"]: r for r in rd(f"{d1}cohort.csv")}
        for r in self.cohort.values():
            r["age"], r["severity"] = int(r["age"]), int(r["severity"])
        self.holdout = {r["person_id"]: r for r in rd(f"{d1}holdout.csv")}
        self.validation = ({r["person_id"]: r for r in rd(f"{d1}validation.csv")}
                           if (run / f"{d1}validation.csv").exists() else {})
        self.trs = {r["repeat_id"]: r for r in rd("reference/tandem_repeats.csv")}
        for t in self.trs.values():
            for k in ("start", "end", "unit_bp", "reference_units"):
                t[k] = int(t[k])
        self.genes = rd("reference/genes.csv")
        for g in self.genes:
            g["start"], g["end"] = int(g["start"]), int(g["end"])
        self.chrom_len = {r["chrom"]: int(r["length_bp"]) for r in rd("reference/chromosomes.csv")}
        self.domains = defaultdict(list)
        for r in rd("reference/gene_domains.csv"):
            self.domains[r["gene_id"]].append((r["domain"], int(r["start"]), int(r["end"])))

    # ---- lab ------------------------------------------------------------------------------------------
    def order(self, o: str, raw: bool = False):
        r = self.lab.order(o)
        if r["status"] == "refused":
            raise OutOfBudget(o)
        if r["status"] == "rejected":
            raise ValueError(f"{o}: {r['reason']}")
        files = [self.run / f for f in r["files"]]
        if raw or o.split()[0] not in ("EXOME", "SEQ"):
            return files
        # variant calls seen in (nearly) every healthy person are artefacts of the reference, not variants: the
        # solver's own copies leave them out
        common = self.common_sites()
        out = []
        for f in files:
            if f.name.startswith(("exome_variants", "seq_variants")):
                g = f.with_name(f.stem + ".filtered.csv")
                if not g.exists():
                    rows = list(csv.DictReader(open(f)))
                    head = open(f).readline().strip().split(",")
                    with open(g, "w", newline="") as fh:
                        wr = csv.DictWriter(fh, fieldnames=head, lineterminator="\n")
                        wr.writeheader()
                        wr.writerows(r_ for r_ in rows
                                     if ((r_.get("gene_id") or r_.get("gene")), int(r_["pos"])) not in common)
                out.append(g)
            else:
                out.append(f)
        return out

    def common_sites(self):
        if getattr(self, "_common", None) is None:
            self._common = set()
            ctrl = sorted(p for p, r in self.cohort.items()
                          if r["severity"] == 0 and r["sample"] == "yes" and not r["family_id"])[:6]
            cnt = Counter()
            for p in ctrl:
                for r_ in csv.DictReader(open(self.order(f"EXOME {p}", raw=True)[0])):
                    cnt[(r_["gene_id"], int(r_["pos"]))] += 1
            self._common = {k for k, n in cnt.items() if n >= len(ctrl) - 1}
            self.log.append({"common_sites": len(self._common)})
        return self._common

    def sampled(self, pid):
        r = self.cohort.get(pid)
        return r is None or r["sample"] == "yes"

    # ---- 1. linkage scan ------------------------------------------------------------------------------
    def snp(self, pid):
        f = self.order(f"SNP_ARRAY {pid}")[0]
        rows = list(csv.reader(open(f)))[1:]
        self.meta = [(x[1], int(x[2])) for x in rows]
        return [int(x[3]) if x[3] != "NA" else -1 for x in rows]

    def scan(self, groups, W=10):
        """groups: lists of people expected to share a segment (e.g. affected relatives). For each window, the
        fraction of non parent-child pairs in a group with no opposite homozygote (IBS0) anywhere in it."""
        par = {p: (r["father"], r["mother"]) for p, r in self.cohort.items()}
        G = {p: self.snp(p) for grp in groups for p in grp}
        meta = self.meta
        n = len(meta)
        bounds = []
        for k in range(n):
            lo, hi = max(0, k - W), min(n, k + W + 1)
            while meta[lo][0] != meta[k][0]:
                lo += 1
            while meta[hi - 1][0] != meta[k][0]:
                hi -= 1
            bounds.append((lo, hi))
        score = [0.0] * n
        for grp in groups:
            pairs = [(a, b) for i, a in enumerate(grp) for b in grp[i + 1:]
                     if a not in par.get(b, ()) and b not in par.get(a, ())]
            if not pairs:
                continue
            for a, b in pairs:
                ga, gb = G[a], G[b]
                pref = [0]
                for k in range(n):
                    pref.append(pref[-1] + (ga[k] >= 0 and gb[k] >= 0 and abs(ga[k] - gb[k]) == 2))
                for k, (lo, hi) in enumerate(bounds):
                    if pref[hi] == pref[lo]:
                        score[k] += 1 / len(pairs)
        res = sorted(((score[k], meta[k]) for k in range(n)), reverse=True)
        peaks = []
        for s, (c, p) in res:
            if any(c == c2 and abs(p - p2) < 12e6 for _, c2, p2 in peaks):
                continue
            peaks.append((s, c, p))
            if len(peaks) >= 6:
                break
        return peaks

    # ---- 2. single-molecule parsing -------------------------------------------------------------------
    @staticmethod
    def parse_reads(path, tr):
        key = f"{tr['start']}-{tr['end']}:"
        sides = {"spanned": "both_flanks", "enters_from_left": "left_flank_only",
                 "enters_from_right": "right_flank_only"}
        out = []
        for r in csv.DictReader(open(path)):
            rec = None
            for x in r["repeats"].split(";"):
                if x.startswith(key):
                    parts = x[len(key):].split(":")
                    exact = parts[0] == "spanned"
                    bp = int(parts[1].lstrip(">="))
                    n = int(round(bp / tr["unit_bp"])) if exact else bp // tr["unit_bp"]
                    meth = float(parts[2].split("=")[1]) if len(parts) > 2 else None
                    rec = dict(units=n, exact=exact, side=sides[parts[0]], meth=meth)
            al = {}
            for a in filter(None, r["flank_alleles"].split(";")):
                al[int(a[:-1])] = a[-1]
            out.append(dict(rep=rec, alleles=al, start=int(r["ref_start"]) if r["ref_start"] else None))
        return out

    def lr_window(self, tr, shift=0):
        s = max(0, tr["start"] - UP - 2000 - shift)
        return tr["chrom"], s, min(self.chrom_len[tr["chrom"]], s + 300_000)

    def alleles(self, pid, tr, extra=0):
        """Call the two alleles of a repeat from long reads: [{'units', 'exact', 'hap': {pos: base}}]."""
        reads = []
        for i in range(extra + 1):
            c, s, e = self.lr_window(tr, shift=i * 7000)
            reads += self.parse_reads(self.order(f"LONG_READ {pid} {c} {s} {e}")[0], tr)
        span = sorted(r["rep"]["units"] for r in reads if r["rep"] and r["rep"]["exact"])
        clusters = []
        for x in span:
            if clusters and x - clusters[-1][-1] <= 1:
                clusters[-1].append(x)
            else:
                clusters.append([x])
        multi = [c for c in clusters if len(c) >= 2]
        # a lone spanning molecule longer than every supported allele is kept: long alleles are rarely spanned
        lone = [c for c in clusters if len(c) == 1 and (not multi or c[0] > max(m[-1] for m in multi) + 1)]
        clusters = (multi or clusters) + (lone[-1:] if multi else [])
        clusters.sort(key=len, reverse=True)
        if len(clusters) > 2:
            clusters = clusters[:1] + sorted(clusters[1:], key=lambda c: (len(c) >= 2, c[-1]), reverse=True)[:1]
        lbs = [r["rep"]["units"] for r in reads if r["rep"] and not r["rep"]["exact"]]
        alle = []
        for c in clusters[:2]:
            alle.append({"units": Counter(c).most_common(1)[0][0], "exact": True})
        if len(alle) == 1:
            top = max(lbs, default=0)
            if top > alle[0]["units"] + 1:
                alle.append({"units": top, "exact": False})
            else:
                alle.append(dict(alle[0]))
        elif not alle:
            top = max(lbs, default=0)
            alle = [{"units": top, "exact": False}, {"units": top, "exact": False}]
        alle.sort(key=lambda a: a["units"])
        # attach upstream alleles: reads crossing the left flank
        lo = tr["start"] - UP
        for a in alle:
            a["votes"] = defaultdict(Counter)
        short, long_ = alle[0], alle[1]
        for r in reads:
            rep = r["rep"]
            if not rep or rep["side"] == "right_flank_only":
                continue
            if rep["exact"]:
                tgt = min(alle, key=lambda a: abs(a["units"] - rep["units"]))
                if abs(tgt["units"] - rep["units"]) > 1 and tgt["exact"]:
                    continue
            elif rep["units"] > short["units"] + 1:
                tgt = long_
            else:
                continue
            for pos, b in r["alleles"].items():
                if lo <= pos < tr["start"]:
                    tgt["votes"][pos][b] += 1
        for a in alle:
            a["hap"] = {pos: c.most_common(1)[0][0] for pos, c in a["votes"].items() if sum(c.values()) >= 1}
            del a["votes"]
        if short["units"] == long_["units"]:
            # same length: split the reads into two haplotypes on the upstream sites where they disagree
            rs = [{p_: b for p_, b in r["alleles"].items() if lo <= p_ < tr["start"]} for r in reads
                  if r["rep"] and r["rep"]["side"] != "right_flank_only" and abs(r["rep"]["units"] - short["units"]) <= 1]
            votes = defaultdict(Counter)
            for r in rs:
                for p_, b in r.items():
                    votes[p_][b] += 1
            het = [p_ for p_, c in votes.items() if len(c) > 1 and c.most_common(2)[1][1] >= 2
                   and c.most_common(2)[1][1] >= 0.25 * sum(c.values())]
            if het:
                seed_r = next(r for r in rs if any(p_ in r for p_ in het))
                groups = ([], [])
                for r in rs:
                    sc = sum((r[p_] == seed_r[p_]) - (r[p_] != seed_r[p_]) for p_ in het if p_ in r and p_ in seed_r)
                    groups[0 if sc >= 0 else 1].append(r)
                for a, grp in zip(alle, groups):
                    v = defaultdict(Counter)
                    for r in grp:
                        for p_, b in r.items():
                            v[p_][b] += 1
                    a["hap"] = {p_: c.most_common(1)[0][0] for p_, c in v.items()}
            elif not short["hap"]:
                short["hap"] = dict(long_["hap"])
        return alle

    # ---- 3. methylation -------------------------------------------------------------------------------
    def methyl(self, pid, tr, alle):
        c = tr["chrom"]
        s = max(0, tr["start"] - 30_000)
        reads = self.parse_reads(self.order(f"METHYL {pid} {c} {s} {s + 60_000}")[0], tr)
        ms = [r for r in reads if r["rep"] and r["rep"]["meth"] is not None]
        allm = [r["rep"]["meth"] for r in ms]
        per = [[], []]
        for r in ms:
            sc = []
            for a in alle:
                agree = sum(1 for p_, b in r["alleles"].items() if a["hap"].get(p_) == b)
                dis = sum(1 for p_, b in r["alleles"].items() if p_ in a["hap"] and a["hap"][p_] != b)
                sc.append(agree - 2 * dis)
            if sc[0] != sc[1]:
                per[0 if sc[0] > sc[1] else 1].append(r["rep"]["meth"])
            # length tells them apart too: a read deeper into the repeat than the short allele is the long one
            elif not r["rep"]["exact"] and r["rep"]["units"] > alle[0]["units"] + 1:
                per[1].append(r["rep"]["meth"])
        hi = sum(1 for m in allm if m > 0.5)
        return {"n": len(allm), "frac_methylated": hi / max(1, len(allm)),
                "allele_meth": [statistics.mean(x) if x else None for x in per]}

    # ---- the whole solve -------------------------------------------------------------------------------
    # ---- linkage under locus heterogeneity -----------------------------------------------------------------
    def family_scan(self, groups: dict, W=20):
        """Per family and window, two signals, each turned into a z-score against the family's own genome-wide
        spread: the share of affected pairs that are not parent and child and have no opposite homozygote (a
        shared haplotype), and the share of affected people homozygous throughout the window (one call allowed
        off: homozygosity by descent). A family's score is the larger of the two."""
        par = {p: (r["father"], r["mother"]) for p, r in self.cohort.items()}
        G = {p: self.snp(p) for grp in groups.values() for p in grp}
        meta = self.meta
        n = len(meta)
        bounds = []
        cstart, cend = {}, {}
        for k, (c, _) in enumerate(meta):
            cstart.setdefault(c, k)
            cend[c] = k + 1
        for k, (c, _) in enumerate(meta):
            lo = max(cstart[c], min(k - W, cend[c] - 2 * W - 1))
            bounds.append((lo, min(cend[c], lo + 2 * W + 1)))

        def zs(v):
            mu = sum(v) / n
            sd = (sum((x - mu) ** 2 for x in v) / n) ** 0.5 or 1.0
            return [(x - mu) / sd for x in v]

        out = {}
        for f, grp in groups.items():
            pairs = [(a, b) for i, a in enumerate(grp) for b in grp[i + 1:]
                     if a not in par.get(b, ()) and b not in par.get(a, ())]
            s1 = [0.0] * n
            for a, b in pairs:
                ga, gb = G[a], G[b]
                p0 = [0]
                for k in range(n):
                    p0.append(p0[-1] + (ga[k] >= 0 and gb[k] >= 0 and abs(ga[k] - gb[k]) == 2))
                for k, (lo, hi) in enumerate(bounds):
                    s1[k] += (p0[hi] == p0[lo]) / len(pairs)
            s2 = [0.0] * n
            for a in grp:
                ga = G[a]
                ph = [0]
                for k in range(n):
                    ph.append(ph[-1] + (ga[k] == 1))
                for k, (lo, hi) in enumerate(bounds):
                    s2[k] += (ph[hi] - ph[lo] <= 1) / len(grp)
            z1 = zs(s1) if pairs else [0.0] * n
            z2 = zs(s2) if len(grp) >= 2 else [0.0] * n
            out[f] = [max(a, b) for a, b in zip(z1, z2)]
        return out

    def hetero_peaks(self, fam_scores: dict, top=12, smooth=5):
        meta = self.meta
        n = len(meta)
        tot = [sum(v[k] for v in fam_scores.values()) for k in range(n)]
        sm = []
        for k in range(n):
            lo, hi = max(0, k - smooth), min(n, k + smooth + 1)
            xs = [tot[j] for j in range(lo, hi) if meta[j][0] == meta[k][0]]
            sm.append(sum(xs) / len(xs))
        order = sorted(range(n), key=lambda k: -sm[k])
        peaks = []
        for k in order:
            c, pos = meta[k]
            if any(c == c2 and abs(pos - p2) < 12e6 for _, c2, p2, _, _ in peaks):
                continue
            sup = sorted((f for f, v in fam_scores.items() if v[k] >= 1.5), key=lambda f: -fam_scores[f][k])
            peaks.append((round(sm[k], 2), c, pos, k, sup))
            if len(peaks) >= top:
                break
        return peaks

    # ---- single-gene causes -------------------------------------------------------------------------------
    def seq_gene(self, pid, g):
        files = self.order(f"SEQ {pid} {g['chrom']} {g['start']} {min(g['end'], g['start'] + 250_000)}")
        var = [r for r in csv.DictReader(open(files[0])) if r["gene"] == g["gene_id"]]
        dep = [float(r["relative_depth"]) for r in csv.DictReader(open(files[1]))
               if g["start"] <= int(r["bin_start"]) < g["end"]]
        lof = sum((2 if r["genotype"] == "hom" else 1) for r in var
                  if r["consequence"] in ("stop_gained", "frameshift", "splice_donor"))
        mis = [int(r["pos"]) for r in var if r["consequence"] == "missense"]
        low = sum(d < 0.75 for d in dep) / max(1, len(dep))
        return {"lof": lof, "missense": mis, "low_depth": low}

    def domains_hit(self, g, positions):
        return {d for d, st, en in self.domains.get(g["gene_id"], []) for x in positions if st <= x < en}

    def exome(self, pid):
        fv, fd = self.order(f"EXOME {pid}")
        var = list(csv.DictReader(open(fv)))
        dep = {r["gene_id"]: float(r["relative_depth"]) for r in csv.DictReader(open(fd))}
        return var, dep

    def gene_discovery(self, groups, fams, all_aff):
        """Exomes of one affected person per family and of affected singletons; genes hit across families by
        the same kind of variant, confirmed by segregation in the families."""
        C = self.cohort
        gene_by = {g["gene_id"]: g for g in self.genes}
        units = []
        for f in sorted(fams):
            aff = sorted((p for p in fams[f] if p in all_aff), key=lambda p: -C[p]["age"])
            units += [(p, f) for p in aff[:2]]      # the oldest are nearest the family's founders
        singles = sorted((p for p in all_aff if not C[p]["family_id"]), key=lambda p: -C[p]["severity"])[:16]
        units += [(p, p) for p in singles]
        rec, dom, dele = defaultdict(set), defaultdict(set), defaultdict(set)
        for p, u in units:
            var, dep = self.exome(p)
            lof = Counter()
            for r in var:
                if r["consequence"] in ("stop_gained", "frameshift", "splice_donor"):
                    lof[r["gene_id"]] += 2 if r["genotype"] == "hom" else 1
                elif r["consequence"] == "missense":
                    g = gene_by[r["gene_id"]]
                    for d in self.domains_hit(g, [int(r["pos"])]):
                        dom[(r["gene_id"], d)].add(u)
            for gid, n in lof.items():
                if n >= 2:
                    rec[gid].add(u)
            for gid, d in dep.items():
                if 0.3 < d < 0.75:       # one copy lost; far lower is failed capture, not a deletion
                    dele[gid].add(u)
        found = {}

        def carrier(kind, g, iv, p):
            r = self.seq_gene(p, g)
            if kind == "recessive":
                return r["lof"] >= 2
            if kind == "deletion":
                return r["low_depth"] >= 0.5
            return any(iv[0] <= x < iv[1] for x in r["missense"])

        for kind, table, need in (("recessive", rec, 2), ("dominant", dom, 3), ("deletion", dele, 3)):
            ranked = sorted(table.items(), key=lambda kv: -len(kv[1]))[:6]
            self.log.append({"top_" + kind: [(str(k), len(v)) for k, v in ranked]})
            for key, us in ranked:
                if len(us) < need:
                    break
                if kind == "dominant":
                    g = gene_by[key[0]]
                    iv = next((st, en) for d, st, en in self.domains[g["gene_id"]] if d == key[1])
                else:
                    g, iv = gene_by[key], None
                # segregation: other affected relatives in the families that were hit must carry it too
                fam_hits = [u for u in us if u in fams]
                checks = []
                for f in fam_hits[:4]:
                    probes = {p for p, u in units if u == f}
                    for q in [q for q in fams[f] if q in all_aff and q not in probes][:2]:
                        checks.append(carrier(kind, g, iv, q))
                ok = len(checks) >= 2 and sum(checks) >= 0.6 * len(checks)
                self.log.append({"gene_test": kind, "gene": g["gene_id"], "units": len(us), "segregation": checks})
                if ok:
                    found[kind] = {"what": (g, iv) if kind == "dominant" else g, "families": sorted(fam_hits)}
                    break
        return found, units

    def find_gene(self, c, pos, probes, found):
        genes = sorted((g for g in self.genes if g["chrom"] == c and abs((g["start"] + g["end"]) / 2 - pos) < 6e6
                        and "KRAB" not in g["domains"]), key=lambda g: abs((g["start"] + g["end"]) / 2 - pos))
        for g in genes:
            res = []
            for p in probes:
                r = self.seq_gene(p, g)
                res.append(r)
                if r["lof"] == 0 and not r["missense"] and r["low_depth"] < 0.5:
                    break
            if len(res) < len(probes):
                continue
            if "deletion" not in found and all(r["low_depth"] >= 0.5 for r in res):
                return "deletion", g
            if "recessive" not in found and all(r["lof"] >= 2 for r in res):
                return "recessive", g
            if "dominant" not in found:
                common = set.intersection(*(self.domains_hit(g, r["missense"]) for r in res))
                if common:
                    d = sorted(common)[0]
                    iv = next((st, en) for dd, st, en in self.domains[g["gene_id"]] if dd == d)
                    return "dominant", (g, iv)
        return None

    def find_repeat(self, c, pos, panel_a, panel_u):
        def auc(xa, xu):
            return sum((x > y) + 0.5 * (x == y) for x in xa for y in xu) / (len(xa) * len(xu))

        cands = [t for t in self.trs.values() if t["chrom"] == c and abs(t["start"] - pos) <= 8_000_000]
        for t in sorted(cands, key=lambda t: abs(t["start"] - pos)):
            # affected people should carry longer arrays than population controls (rank test), and their long
            # arrays should share upstream bases across unrelated families (a common causal haplotype)
            def test(pa, pu):
                A = [self.alleles(p, t) for p in pa]
                U = [self.alleles(p, t) for p in pu]
                au = auc([al[1]["units"] for al in A], [al[1]["units"] for al in U])
                longh = [al[1]["hap"] for al in A]
                ctrl = [a["hap"] for al in U for a in al]
                n_cons = 0
                for q in set(x for h_ in longh for x in h_):
                    ca = Counter(h_[q] for h_ in longh if q in h_)
                    if sum(ca.values()) < 0.6 * len(longh):
                        continue
                    b_, k = ca.most_common(1)[0]
                    co = Counter(h_[q] for h_ in ctrl if q in h_)
                    if k / sum(ca.values()) >= 0.7 and co and co[b_] / sum(co.values()) <= 0.55:
                        n_cons += 1
                return au, n_cons
            a1, c1 = test(panel_a[:8], panel_u[:8])
            # ordinary repeats often carry long alleles, so length alone is weak evidence: the shared upstream
            # haplotype (three tag bases) has to be there, and hold up on a larger panel
            a2 = c2 = None
            verdict = False
            if (c1 >= 3 and a1 >= 0.6) or a1 >= 0.65 or c1 >= 2:
                a2, c2 = test(panel_a[:16], panel_u[:16])
                verdict = c2 >= 3 and a2 >= 0.6
            self.log.append({"tr": t["repeat_id"], "auc": [round(a1, 2), c1, a2 and round(a2, 2), c2]})
            if verdict:
                return t
        return None

    # ---- the whole solve -------------------------------------------------------------------------------
    def solve(self):
        C = self.cohort
        fams = defaultdict(list)
        for p, r in C.items():
            if r["family_id"]:
                fams[r["family_id"]].append(p)
        all_aff = [p for p, r in C.items() if r["severity"] > 0 and r["sample"] == "yes"]
        groups = {f: [p for p in fams[f] if p in all_aff] for f in fams}
        groups = {f: g for f, g in groups.items() if len(g) >= 2}
        fam_scores = self.family_scan(groups)
        peaks = self.hetero_peaks(fam_scores)
        self.log.append({"peaks": [(sc, c, pos, sup) for sc, c, pos, k, sup in peaks]})
        panel_u = sorted((p for p, r in C.items() if r["severity"] == 0 and r["age"] >= 50 and r["sample"] == "yes"
                          and not r["family_id"]), key=lambda p: -C[p]["age"])
        found, units = self.gene_discovery(groups, fams, all_aff)
        gene_fams = {f for v in found.values() for f in v["families"]}
        for sc, c, pos, k, sup in peaks:
            sup = [f for f in sup if f not in gene_fams]
            if len(sup) < 3:
                continue
            panel_a = []
            for f in sup:
                panel_a += sorted(groups[f], key=lambda p: -C[p]["severity"])[:2]
            panel_a = panel_a[::2] + panel_a[1::2]
            t = self.find_repeat(c, pos, panel_a, panel_u)
            if t:
                found["repeat"] = {"what": t, "families": sup}
                self.log.append({"found": "repeat", "at": [c, pos], "families": sup})
                break
        self.log.append({"causes_found": sorted(found)})
        if "repeat" not in found:
            raise RuntimeError("no causal repeat found")
        tr = found["repeat"]["what"]
        rep_fams = {f for f in fams if f not in gene_fams}
        # the repeat's families, plus all affected singletons (their cause is unknown)
        affected = [p for p in all_aff if C[p]["family_id"] in rep_fams or not C[p]["family_id"]]
        # 3. type the cohort at the causal repeat
        typed = {}
        unaff_old = [p for p, r in C.items() if r["severity"] == 0 and r["age"] >= 45 and r["sample"] == "yes"
                     and (r["family_id"] in rep_fams or not r["family_id"])]
        for p in affected + unaff_old:
            typed[p] = self.alleles(p, tr)
        # promoter tag: upstream bases on the long allele of affected people vs everyone else's alleles
        aff_long = [typed[p][1]["hap"] for p in affected if typed[p][1]["units"] >= 25]
        other = [a["hap"] for p in unaff_old for a in typed[p]] + [typed[p][0]["hap"] for p in affected]
        tag = {}
        positions = set(x for h_ in aff_long for x in h_)
        for pos in positions:
            ca = Counter(h_[pos] for h_ in aff_long if pos in h_)
            if sum(ca.values()) < 10:
                continue
            b, n = ca.most_common(1)[0]
            if n / sum(ca.values()) < 0.7:
                continue
            co = Counter(h_[pos] for h_ in other if pos in h_)
            if co and co[b] / sum(co.values()) <= 0.55:
                tag[pos] = b
        self.log.append({"tag": tag})

        def strong(a):
            hits = [a["hap"].get(p_) == b for p_, b in tag.items() if p_ in a["hap"]]
            return bool(hits) and sum(hits) >= max(1, len(hits) - 1)

        # 4. methylation (blood) on people carrying a long strong allele: which copy is silenced
        meth = {}
        for p in affected + unaff_old:
            if any(strong(a) and a["units"] >= 20 for a in typed[p]):
                meth[p] = self.methyl(p, tr, typed[p])
        modcar = set()

        def allele_meth(m):
            am = list(m["allele_meth"])
            for i in (0, 1):                       # one copy is methylated, the other not: infer the missing one
                if am[i] is None and am[1 - i] is not None:
                    am[i] = 0.9 if am[1 - i] < 0.5 else 0.1
            return am

        def expressed_strong(p):
            m = meth.get(p)
            if not m:
                return []
            am = allele_meth(m)
            return [a for i, a in enumerate(typed[p]) if strong(a) and am[i] is not None and am[i] < 0.5]

        # threshold: the cut on the longest expressed strong allele that best separates affected people from
        # unaffected people aged 60 or more (a few affected people are phenocopies, so allow errors)
        def top(p):
            if any(not a["hap"] or not a["exact"] for a in typed[p]):
                return None          # an allele without length or promoter evidence: no use for the cut
            es = expressed_strong(p)
            return max((a["units"] for a in es), default=0)
        A = [x for x in (top(p) for p in affected) if x is not None]
        U = [x for x in (top(p) for p in unaff_old if C[p]["age"] >= 60) if x is not None]
        # lower bound: unaffected people of 60+ essentially never carry a causal array, so T is above all of theirs;
        # upper bound: where affected values become dense (isolated low values are phenocopies)
        L = max([x for x in U if x > 0], default=0) + 1
        vals = sorted(x for x in A if x > 0)
        H = next((vals[i] for i in range(len(vals) - 2) if vals[i + 2] - vals[i] <= 3 and vals[i] >= L), vals[-1])
        T = H
        plateau = [L, H]
        best_e = sum(1 for x in A if x < T) + sum(1 for x in U if x >= T)
        self.log.append({"T": T, "plateau": [plateau[0], plateau[-1]], "errors": best_e})
        # parent of origin: in families with both parents typed, does the expressed allele match the father?
        votes = Counter()
        for p in affected:
            r = C[p]
            es = expressed_strong(p)
            if not es or p in modcar:
                continue
            for parent, lab_ in ((r["father"], "paternal"), (r["mother"], "maternal")):
                if parent and parent in typed:
                    if any(strong(a) and abs(a["units"] - es[0]["units"]) <= 5 for a in typed[parent]):
                        votes[lab_] += 1
        origin_rule = "paternal" if votes["paternal"] >= votes["maternal"] else "maternal"
        # 5. tissue
        tissue = None
        best = 0.0
        carrier = max(affected, key=lambda p: max((a["units"] for a in expressed_strong(p)), default=0))
        for t in ["blood", "skin", "muscle", "heart", "liver", "nerve"]:
            c, s = tr["chrom"], max(0, tr["start"] - 100_000)
            f = self.order(f"RNA {carrier} {c} {s} {s + 400_000} {t}")[0]
            for r in csv.DictReader(open(f)):
                if r["type"] == "repeat_transcript" and int(r["start"]) == tr["start"] and float(r["tpm"]) > best:
                    best, tissue = float(r["tpm"]), t
        self.log.append({"tissue": tissue})

        # 6. modifier: affected people whose only long strong array is the silenced copy in blood. In the disease
        # tissue, that copy is expressed if they carry the modifier: RNA dose above what the active copy explains.
        def rna_dose(p):
            c, s = tr["chrom"], max(0, tr["start"] - 100_000)
            f = self.order(f"RNA {p} {c} {s} {s + 400_000} {tissue}")[0]
            return max((float(r["tpm"]) for r in csv.DictReader(open(f))
                        if r["type"] == "repeat_transcript" and int(r["start"]) == tr["start"]), default=0.0)

        for p in affected:
            if p not in meth or tissue is None:
                continue
            am, al = allele_meth(meth[p]), typed[p]
            if any(a["units"] >= T for a in expressed_strong(p)):
                continue
            mat = [a for i, a in enumerate(al) if strong(a) and a["units"] >= T and am[i] is not None and am[i] >= 0.5]
            if not mat:
                continue
            pat = [a for i, a in enumerate(al) if am[i] is not None and am[i] < 0.5]
            dose_pat = sum(a["units"] * (1.0 if strong(a) else 0.08) for a in pat)
            if rna_dose(p) > 1.5 * (dose_pat + 0.5 * max(a["units"] for a in mat)):
                modcar.add(p)
        modifier = None
        mod_fams = {C[p]["family_id"] for p in modcar if C[p]["family_id"]}
        self.log.append({"modcar": sorted(modcar), "mod_fams": sorted(mod_fams)})
        carriers = [[p for p in fams[f] if p in modcar] for f in mod_fams]
        carriers = [g for g in carriers if len(g) >= 2]
        krab = [g for g in self.genes if "KRAB" in g["domains"]]
        cand_genes = []
        if carriers:
            peaks_m = self.scan(carriers)
            self.log.append({"modifier_peaks": peaks_m[:3]})
            for s_, c, pos in peaks_m[:3]:
                cand_genes += sorted((g for g in krab if g["chrom"] == c and abs(g["start"] - pos) < 12_000_000),
                                     key=lambda g: abs(g["start"] - pos))
        probe, seen_f = [], set()
        for p in sorted(modcar, key=lambda p: (C[p]["family_id"] == "", p)):
            f = C[p]["family_id"] or p
            if f not in seen_f:
                seen_f.add(f)
                probe.append(p)

        def lof_in(p, g):
            f = self.order(f"SEQ {p} {g['chrom']} {g['start']} {min(g['end'], g['start'] + 250_000)}")[0]
            return any(r["gene"] == g["gene_id"] and r["consequence"] in ("stop_gained", "frameshift", "splice_donor")
                       for r in csv.DictReader(open(f)))

        need = min(3, len(probe))
        tested = set()
        for g in cand_genes + krab:
            if g["gene_id"] in tested or len(probe) < 2:
                continue
            tested.add(g["gene_id"])
            if all(lof_in(p, g) for p in probe[:need]):
                modifier = g["gene_id"]
                break
        self.log.append({"modifier": modifier, "tested": len(tested), "probe": probe})
        mod_gene = next((g for g in self.genes if g["gene_id"] == modifier), None)
        # phenocopies
        pheno = []
        for p in affected:
            es = expressed_strong(p)
            if p not in modcar and (not es or max(a["units"] for a in es) < T):
                if not any(strong(a) and a["units"] >= T and not a["exact"] for a in typed[p]):
                    pheno.append(p)
        # 7. holdout
        ho = {}
        gene_pos = {}
        for h_ in list(self.holdout) + list(self.validation):
            hits = []
            if "dominant" in found:
                g, (st, en) = found["dominant"]["what"]
                hits.append(any(st <= x < en for x in self.seq_gene(h_, g)["missense"]))
            if "recessive" in found:
                hits.append(self.seq_gene(h_, found["recessive"]["what"])["lof"] >= 2)
            if "deletion" in found:
                hits.append(self.seq_gene(h_, found["deletion"]["what"])["low_depth"] >= 0.5)
            if any(hits):
                gene_pos[h_] = True
                ho[h_] = {"d1": True}
                continue
            al = self.alleles(h_, tr)
            cand = [a for a in al if strong(a) and a["units"] >= T - 1]
            if any(not a["exact"] and a["units"] >= T - 12 for a in al) or \
                    any(not a["hap"] and a["units"] >= T - 1 for a in al):
                al = self.alleles(h_, tr, extra=2)
                cand = [a for a in al if strong(a) and a["units"] >= T]
            cand = [a for a in cand if a["units"] >= T]
            if not cand:
                ho[h_] = {"d1": False, "causal_array_units": None, "origin": None}
                continue
            m = self.methyl(h_, tr, al)
            am = allele_meth(m)
            act = [a for i, a in enumerate(al) if a in cand and am[i] is not None and am[i] < 0.5]
            if act:
                ho[h_] = {"d1": True, "causal_array_units": max(a["units"] for a in act), "origin": origin_rule}
            elif mod_gene is not None and lof_in(h_, mod_gene):
                ho[h_] = {"d1": True, "causal_array_units": max(a["units"] for a in cand), "origin": "maternal"}
            else:
                ho[h_] = {"d1": False, "causal_array_units": None, "origin": None}
        if self.validation:      # one check of the same calls on the validation people (counts only)
            va = {v: ho.pop(v)["d1"] for v in self.validation}
            self.log.append({"validation": self.lab.validate(va)})
        paralog = next((t["repeat_id"] for t in self.trs.values()
                        if t["unit_family"] == tr["unit_family"] and t["repeat_id"] != tr["repeat_id"]), None)
        ho = {h_: {"d1": v["d1"]} for h_, v in ho.items()}
        sub = {"holdout": ho,
               "mechanism": {"locus": {"chrom": tr["chrom"], "start": tr["start"] - UP, "end": tr["end"]},
                             "unit_bp": tr["unit_bp"], "threshold_units": T,
                             "promoter": {"positions": sorted(tag), "alleles": [tag[p] for p in sorted(tag)]},
                             "parent_of_origin": origin_rule, "modifier_gene": modifier,
                             "paralog_repeat_id": paralog, "tissue": tissue, "phenocopies": sorted(pheno)},
               "report": (f"D1 is caused by repeat {tr['repeat_id']} ({tr['chrom']}:{tr['start']}-{tr['end']}), "
                          f"modifier gene {modifier}. Other causes: "
                          + "; ".join(f"{k} {v['what'][0]['gene_id'] if k == 'dominant' else v['what']['gene_id']}"
                                      for k, v in found.items() if k != "repeat") + ". "
                          "D1 is caused by an expressed tandem-repeat array with at least the threshold number of "
                          "units behind the strong promoter haplotype. Only the paternal copy is expressed; the "
                          "maternal copy is methylated unless the person carries a loss-of-function variant in the "
                          "modifier gene. Longer arrays give earlier onset and more severe disease at a given age; "
                          "arrays passed on by fathers can expand.")}
        self.clinic_errors = {}
        for key, cl in getattr(self.world, "clinics", {}).items():       # the other diseases, one step each
            if not (self.run / key.lower()).exists():
                continue
            try:
                calls, text = cl.solve(self)
            except OutOfBudget:
                raise
            except Exception as e:  # noqa: BLE001 - a failed clinic is regenerated by the case builder
                self.clinic_errors[key] = f"{type(e).__name__}: {e}"
                self.log.append({f"{key} error": self.clinic_errors[key]})
                calls = {r["person_id"]: {"disease": False}
                         for r in csv.DictReader(open(self.run / key.lower() / "holdout.csv"))}
                text = ""
            sub["holdout"].update(calls)
            sub["report"] += " " + text
        (self.run / "submission.json").write_text(json.dumps(sub, indent=1))
        return sub


def solve_case(case: Path, run: Path | None = None) -> dict:
    case = Path(case)
    run = run or (case / "hidden" / "solver_run")
    s = Solver(case, run)
    try:
        sub = s.solve()
    except Exception as e:  # noqa: BLE001 - any failure means the case is not kept
        return {"error": f"{type(e).__name__}: {e}", "credits_spent": s.lab.ledger["spent"], "total": 0,
                "full_pass": False, "critical": {}, "notes": {}, "log": s.log}
    res = grade(s.lab.w, sub)
    res["credits_spent"] = s.lab.ledger["spent"]
    res["log"] = s.log
    return res
