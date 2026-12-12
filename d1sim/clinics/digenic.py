"""Digenic and allelic interactions around gene A.

Disease with a loss-of-function allele in gene A together with
* a loss-of-function allele in gene B, or one in gene C (two partner genes); or
* a second loss-of-function allele in A; or
* a hypomorphic missense allele in A's first protein domain, on the other copy.
Harmless: one allele in any one gene; B together with C; hypomorphic missense with B or C, or on both copies;
missense in A outside that domain (common); loss of function in a paralog of A (same domains), alone or with B.
Within families each gene alone looks like a dominant gene with frequent non-penetrance, which the clinicians'
statement ("no exceptions") rules out.
"""
from __future__ import annotations

import csv
import random
from collections import Counter, defaultdict
from itertools import combinations

from ..rng import h, sid
from .base import LOF, Clinic, lof_variant, make_paralog, missense_variant, pick_gene


def _rows(path):
    return list(csv.DictReader(open(path)))


class DigenicClinic(Clinic):
    title = "digenic and allelic interactions (three genes, a hypomorphic missense class)"
    LOCI = ("DGA", "DGM", "DGO", "DGB", "DGC", "DGP")
    HOLDOUT = {"ab": 3, "ac": 3, "bc": 3, "aa": 2, "a_mis_lof": 3, "mis_mis": 2, "out_lof": 2, "mis_b": 4,
               "decoy": 4, "a_only": 3, "single_bc": 2, "other": 1}
    VALID = {"ab": 2, "ac": 1, "bc": 1, "aa": 1, "a_mis_lof": 2, "mis_mis": 1, "out_lof": 1, "mis_b": 2,
             "decoy": 2, "a_only": 1, "single_bc": 1, "other": 1}
    GROUP_ERRORS = {"pairs": 1, "allelic": 1, "mis_partner": 1, "decoy": 1, "single": 1}
    MAX_RELATED = (10, 5)

    def setup(self):
        rng = self.grng
        w = self.w
        self.A = pick_gene(w, rng, minlen=40_000, maxlen=110_000)
        self.B = pick_gene(w, rng, minlen=30_000, maxlen=110_000, not_chroms=(self.A["chrom"],))
        self.C = pick_gene(w, rng, minlen=30_000, maxlen=110_000, not_chroms=(self.A["chrom"], self.B["chrom"]))
        self.P = pick_gene(w, rng, minlen=30_000, maxlen=110_000,
                           not_chroms=(self.A["chrom"], self.B["chrom"], self.C["chrom"]))
        make_paralog(w, self.A, self.P)
        ivs = sorted(w.g.domain_iv[self.A["gene_id"]], key=lambda x: x[1])
        self.dom = ivs[0]                                          # the hypomorphic domain

    def loci_positions(self):
        a = self.A
        return [("DGA", a["chrom"], a["start"]), ("DGM", a["chrom"], a["start"]), ("DGO", a["chrom"], a["start"]),
                ("DGB", self.B["chrom"], self.B["start"]), ("DGC", self.C["chrom"], self.C["start"]),
                ("DGP", self.P["chrom"], self.P["start"])]

    def decorate_founder(self, hap):
        rng, nf = self.w.rng, self.w.n_founder
        L = hap["loci"]
        for key, rate, base in (("DGA", 0.012, 100_000), ("DGB", 0.03, 200_000), ("DGC", 0.03, 300_000),
                                ("DGP", 0.06, 400_000), ("DGM", 0.02, 0), ("DGO", 0.08, 0)):
            if rng.random() < rate:
                L[key] = (nf + base) if base else rng.randrange(1, 9) + (0 if key == "DGM" else 100)

    # ---- status ------------------------------------------------------------------------------------------
    def counts(self, p):
        L = [hp["loci"] for hp in p["haps"]]
        aL = [bool(x.get("DGA")) for x in L]
        aM = [bool(x.get("DGM")) for x in L]
        return {"aL": sum(aL), "aM": sum(aM), "adef": sum(a or m for a, m in zip(aL, aM)),
                "b": sum(bool(x.get("DGB")) for x in L), "c": sum(bool(x.get("DGC")) for x in L),
                "p": sum(bool(x.get("DGP")) for x in L), "o": sum(bool(x.get("DGO")) for x in L)}

    def has(self, p):
        k = self.counts(p)
        return (k["aL"] >= 1 and (k["b"] >= 1 or k["c"] >= 1)) or (k["adef"] == 2 and k["aL"] >= 1)

    def onset(self, p, r):
        return 28 + 7 * r.gauss(0, 1)

    def category(self, p):
        k = self.counts(p)
        if k["aL"] and k["b"]:
            return "ab"
        if k["aL"] and k["c"]:
            return "ac"
        if k["aL"] == 2:
            return "aa"
        if k["aL"] == 1 and k["adef"] == 2:
            return "a_mis_lof"
        if k["p"]:
            return "decoy"
        if k["aM"] and (k["b"] or k["c"]):
            return "mis_b"
        if k["aM"] == 2:
            return "mis_mis"
        if k["b"] and k["c"]:
            return "bc"
        if k["aL"] == 1 and k["o"]:
            return "out_lof"
        if k["aL"] == 1:
            return "a_only"
        if k["b"] or k["c"]:
            return "single_bc"
        return "other"

    # ---- people ------------------------------------------------------------------------------------------
    def build_cohort(self):
        rng = self.w.rng
        P = self.prefix
        members = []
        nid = [self.fid0 + 10_000]

        def new():
            nid[0] += 1
            return nid[0]

        def put(hap_pair, key, value=None):
            hap_pair[rng.randrange(2)]["loci"][key] = value if value is not None else new()

        def fam(fi, setup, test):
            for _ in range(100):
                fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
                for hp in fh + mh:          # keep the families' own design clean
                    for key in self.LOCI:
                        hp["loci"].pop(key, None)
                setup(fh, mh)
                start = self.counter
                f, m, mem = self.family(f"{P}F{fi + 1:02d}", fh, mh)
                kids = [x for x in mem if x["father"] == f["id"]]
                if sum(test(x) for x in kids) >= 2:
                    return mem
                for x in mem:
                    self.w.people.pop(x["id"])
                self.counter = start
            return mem

        cat = self.category
        designs = [
            (lambda f, m: (put(f, "DGA"), put(m, "DGB")), lambda x: cat(x) == "ab"),
            (lambda f, m: (put(m, "DGA"), put(f, "DGB")), lambda x: cat(x) == "ab"),
            (lambda f, m: (put(f, "DGA"), put(m, "DGC")), lambda x: cat(x) == "ac"),
            (lambda f, m: (put(m, "DGA"), put(f, "DGC")), lambda x: cat(x) == "ac"),
            (lambda f, m: (put(f, "DGB"), put(m, "DGC")), lambda x: cat(x) == "bc"),
            (lambda f, m: (put(f, "DGA"), put(m, "DGA")), lambda x: cat(x) == "aa"),
            (lambda f, m: (put(f, "DGA"), put(m, "DGM", rng.randrange(1, 9))), lambda x: cat(x) == "a_mis_lof"),
            (lambda f, m: (put(m, "DGA"), put(f, "DGM", rng.randrange(1, 9))), lambda x: cat(x) == "a_mis_lof"),
            (lambda f, m: (put(f, "DGM", rng.randrange(1, 9)), put(m, "DGM", rng.randrange(1, 9))),
             lambda x: cat(x) == "mis_mis"),
            (lambda f, m: (put(f, "DGA"), put(m, "DGO", 100 + rng.randrange(1, 9))), lambda x: cat(x) == "out_lof"),
            (lambda f, m: (put(f, "DGM", rng.randrange(1, 9)), put(m, "DGB")), lambda x: cat(x) == "mis_b"),
        ]
        for fi, (setup, test) in enumerate(designs):
            members += fam(fi, setup, test)
        for _ in range(15):
            members.append(self.add(rng.choice("MF"), rng.randrange(20, 85), [self.founder(), self.founder()]))
        return members

    def related_ok(self, cat):
        # decoys, A-only and outside-missense people are never cohort relatives: a relative would carry a cohort
        # allele already seen in unaffected carriers, so "A dominant except those alleles" would pass
        return cat not in ("decoy", "a_only", "out_lof")

    def pools(self, which):
        return {"decoy_b": 3 if which == "H" else 1}

    def forced(self, cat, which, pools):
        rng = self.w.rng
        p = self.plain_person()
        H = p["haps"]
        base = self.fid0 + 500_000 + rng.randrange(100_000) * 8

        def put(key, value=None, side=None):
            H[rng.randrange(2) if side is None else side]["loci"][key] = (
                value if value is not None else base + len(key) + rng.randrange(7))

        mis = lambda: rng.randrange(1, 9)
        if cat == "ab":
            put("DGA"); put("DGB")
        elif cat == "ac":
            put("DGA"); put("DGC")
        elif cat == "bc":
            put("DGB"); put("DGC")
        elif cat == "aa":
            put("DGA", side=0); put("DGA", base + 1, side=1)
        elif cat == "a_mis_lof":
            put("DGA", side=0); put("DGM", mis(), side=1)
        elif cat == "mis_mis":
            put("DGM", mis(), side=0); put("DGM", mis(), side=1)
        elif cat == "out_lof":
            put("DGA", side=0); put("DGO", 100 + mis(), side=1)
        elif cat == "mis_b":
            put("DGM", mis()); put("DGB" if rng.random() < 0.6 else "DGC")
        elif cat == "decoy":
            put("DGP")
            if pools["decoy_b"] > 0:            # most decoys also carry an allele in B: harmless, unlike A with B
                put("DGB")
                pools["decoy_b"] -= 1
        elif cat == "a_only":
            put("DGA")
        elif cat == "single_bc":
            put("DGB" if rng.random() < 0.5 else "DGC")
        return p

    # ---- assays ------------------------------------------------------------------------------------------
    def hap_variants(self, hap, c, start, end):
        out = []
        L = hap["loci"]
        for key, g in (("DGA", self.A), ("DGB", self.B), ("DGC", self.C), ("DGP", self.P)):
            i = L.get(key, 0)
            if i and c == g["chrom"] and start < g["end"] and end > g["start"]:
                out.append(lof_variant(self.w, g, i, key))
        g = self.A
        if c == g["chrom"] and start < g["end"] and end > g["start"]:
            if L.get("DGM"):
                out.append(missense_variant(self.w, g, L["DGM"], "DGM", self.dom[1], self.dom[2]))
            if L.get("DGO"):
                out.append(self._outside_missense(L["DGO"]))
        return [v for v in out if start <= v[0] < end]

    def _outside_missense(self, vid):
        r = random.Random(h(self.w.seed, 822, sid("DGO"), vid))
        ivs = self.w.g.domain_iv[self.A["gene_id"]]
        while True:
            pos = r.randrange(self.A["start"] + 300, self.A["end"] - 300)
            if not any(a <= pos < b for _, a, b in ivs):
                break
        ref = r.choice("ACGT")
        return pos, ref, r.choice([x for x in "ACGT" if x != ref]), self.A["gene_id"], "missense"

    # ---- grading -----------------------------------------------------------------------------------------
    def groups(self, ids):
        out = {"pairs": [], "allelic": [], "mis_partner": [], "decoy": [], "single": []}
        where = {"ab": "pairs", "ac": "pairs", "bc": "pairs", "aa": "allelic", "a_mis_lof": "allelic",
                 "mis_mis": "allelic", "out_lof": "allelic", "mis_b": "mis_partner", "decoy": "decoy",
                 "a_only": "single", "single_bc": "single"}
        for i in ids:
            g = where.get(self.category(self.w.people[i]))
            if g:
                out[g].append(i)
        return out

    def report_points(self, report):
        return {"N2": (self.named(report, self.A["gene_id"]), 3), "N3": (self.named(report, self.B["gene_id"]), 2),
                "N4": (self.named(report, self.C["gene_id"]), 2)}

    def report_tokens(self):
        return [self.A["gene_id"], self.B["gene_id"], self.C["gene_id"]]

    def exploits(self):
        k = self.counts
        return {
            "either gene alone is dominant": lambda p: k(p)["aL"] + k(p)["b"] + k(p)["c"] >= 1,
            "gene A dominant": lambda p: k(p)["aL"] >= 1,
            "any two of A, B and C": lambda p: (min(1, k(p)["aL"]) + min(1, k(p)["b"]) + min(1, k(p)["c"]) >= 2)
                                               or k(p)["aL"] == 2,
            "B is A's only partner": lambda p: (k(p)["aL"] and k(p)["b"]) or (k(p)["adef"] == 2 and k(p)["aL"] >= 1),
            "any missense in A counts as a hit": lambda p: self.has(p) or (k(p)["aL"] and k(p)["o"]),
            "hypomorphic missense counts like loss of function": lambda p: (k(p)["adef"] >= 1 and (k(p)["b"] or k(p)["c"]))
                                                                         or k(p)["adef"] == 2,
            "the paralog counts as gene A": lambda p: self.has(p) or (k(p)["p"] and (k(p)["b"] or k(p)["c"])),
            "A dominant except alleles seen in unaffected adults": lambda p: any(
                hp["loci"].get("DGA") and hp["loci"]["DGA"] not in self._seen_unaffected() for hp in p["haps"]),
            "loss of function in A only (no missense route)": lambda p: (k(p)["aL"] and (k(p)["b"] or k(p)["c"]))
                                                                       or k(p)["aL"] == 2,
        }

    def _seen_unaffected(self):
        if not hasattr(self, "_unaff_a"):
            self._unaff_a = {hp["loci"]["DGA"] for p in self.w.people.values()
                             if p.get("clinic") == self.key and p.get("severity") == 0 and p["age"] >= 40
                             and p["id"][len(self.prefix)] not in "HV" for hp in p["haps"] if hp["loci"].get("DGA")}
        return self._unaff_a

    # ---- reference solver --------------------------------------------------------------------------------
    def solve(self, s):
        from ..solver_extra import load_clinic
        coh, ho, va = load_clinic(s, self.key.lower())
        fams = defaultdict(list)
        for p, r in coh.items():
            if r["family_id"]:
                fams[r["family_id"]].append(p)
        aff = [p for p, r in coh.items() if r["severity"] > 0 and r["sample"] == "yes"]
        old_u = [p for p, r in coh.items() if r["severity"] == 0 and r["age"] >= 60 and r["sample"] == "yes"]
        people = []
        for f in sorted(fams):
            people += sorted((p for p in fams[f] if p in aff), key=lambda x: -coh[x]["severity"])[:3]
            people += sorted((p for p in fams[f] if p in old_u), key=lambda x: -coh[x]["age"])[:4]
        gene_by = {g["gene_id"]: g for g in s.genes}
        dom = defaultdict(list)
        for r in _rows(s.run / "reference" / "gene_domains.csv"):
            dom[r["gene_id"]].append((int(r["start"]), int(r["end"])))

        def features(rows, only=None):
            lof, mis = Counter(), defaultdict(Counter)
            for r in rows:
                g = r.get("gene_id") or r.get("gene")
                if only is not None and g not in only:
                    continue
                n = 2 if r["genotype"] == "hom" else 1
                if r["consequence"] in LOF:
                    lof[g] += n
                elif r["consequence"] == "missense":
                    for j, (a, b) in enumerate(dom[g]):
                        if a <= int(r["pos"]) < b:
                            mis[g][j] += n
            return lof, mis

        feats = {p: features(_rows(s.order(f"EXOME {p}")[0])) for p in people}
        rec = Counter(g for p in people if p in aff for g in feats[p][0])
        cands = [g for g, n in rec.most_common(8) if n >= 3]
        labelled = [(p, p in aff) for p in people]

        def rule(A, S, hd):
            def f(lof, mis):
                a = lof[A]
                return (a >= 1 and any(lof[x] >= 1 for x in S)) or a >= 2 or (hd is not None and a == 1 and mis[A][hd] >= 1)
            return f

        best = None
        for A in cands:
            others = [g for g in cands if g != A]
            for size in (1, 2):
                for S in combinations(others, size):
                    for hd in [None] + list(range(len(dom[A]))):
                        f = rule(A, S, hd)
                        err = sum(f(*feats[p]) != a for p, a in labelled)
                        key = (err, size + (hd is not None))
                        if best is None or key < best[0]:
                            best = (key, A, S, hd)
        if best is None:
            raise RuntimeError("digenic: no candidate genes")
        (err, _), A, S, hd = best
        f = rule(A, S, hd)
        calls = {}
        for pid in list(ho) + list(va):
            rows = []
            for g in (A,) + tuple(S):
                gg = gene_by[g]
                rows += _rows(s.order(f"SEQ {pid} {gg['chrom']} {gg['start']} {min(gg['end'], gg['start'] + 250_000)}")[0])
            calls[pid] = bool(f(*features(rows, only={A, *S})))
        s.log.append({self.key: {"A": A, "partners": S, "hypomorph_domain": hd, "errors": err, "people": len(people)}})
        s.log.append({f"{self.key} validation": s.lab.validate({v: calls[v] for v in va})})
        report = (f"{self.key}: disease with a loss-of-function allele in {A} together with one in "
                  f"{' or '.join(S)}, or two in {A}"
                  + (f", or one opposite a missense allele in {A}'s domain {hd + 1}" if hd is not None else "")
                  + ". One allele in a single gene, the partners together, and missense elsewhere are harmless.")
        return {p: {"disease": calls[p]} for p in ho}, report
