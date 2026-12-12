"""A recessive disease of too little gene Q, where some alleles only lower expression (cis-regulatory hypomorphs).

Each copy of Q makes a share of the normal protein: a coding loss-of-function copy none (its RNA is degraded to
about 15%), a copy whose promoter is deleted none (no RNA at all), a copy with a strong promoter variant 15-25%,
with a mild promoter variant 65-80%, with a harmless promoter variant all of it. Disease when the two copies
together make less than 60% of one normal copy: two lost copies, a lost copy opposite a strong promoter variant,
or two strong promoter variants. A lost copy opposite a mild one, strong with mild, and single variants are
harmless. Q is expressed in blood, so blood RNA (total level and the balance between the two copies at
heterozygous sites) measures a promoter variant's strength.
"""
from __future__ import annotations

import csv
import statistics
from collections import defaultdict

from ..genome import FINE
from ..world import fine_allele
from .base import LOF, Clinic, pick_gene, snv

RNA_OF = {"lof": 0.15, "pdel": 0.0}
THRESHOLD = 0.6


def _rows(path):
    return list(csv.DictReader(open(path)))


class CisregClinic(Clinic):
    title = "a recessive expression disease (promoter hypomorphs, promoter deletions)"
    LOCI = ("CRQ",)
    HOLDOUT = {"lof_lof": 2, "lof_strong": 3, "strong_strong": 3, "lof_mild": 3, "strong_mild": 3, "lof_pben": 3,
               "lof_pdel": 2, "pdel_strong": 1, "pdel_mild": 2, "single": 2, "other": 1}
    VALID = {"lof_lof": 1, "lof_strong": 2, "strong_strong": 1, "lof_mild": 2, "strong_mild": 1, "lof_pben": 1,
             "lof_pdel": 1, "pdel_mild": 1, "single": 1, "other": 1}
    GROUP_ERRORS = {"hypomorph": 1, "promoter_benign": 1, "deletion": 1}
    MAX_RELATED = (6, 3)
    PAIRS = {("lof", "lof"): "lof_lof", ("lof", "strong"): "lof_strong", ("strong", "strong"): "strong_strong",
             ("lof", "mild"): "lof_mild", ("mild", "strong"): "strong_mild", ("lof", "pben"): "lof_pben",
             ("lof", "pdel"): "lof_pdel", ("pdel", "strong"): "pdel_strong", ("mild", "pdel"): "pdel_mild"}

    def setup(self):
        rng = self.grng
        self.Q = Q = pick_gene(self.w, rng, minlen=35_000, maxlen=100_000)
        self.c = Q["chrom"]
        up = -1 if Q["strand"] == "+" else 1
        tss = Q["start"] if up < 0 else Q["end"]
        self.tss, self.up = tss, up
        self.prom = tuple(sorted((tss + up * 150, tss + up * 2_600)))
        from ..assays import exons
        self.ex = exons(self.w, Q)
        self.vars = {}
        k = 0

        def add(**v):
            nonlocal k
            k += 1
            v["id"] = k
            self.vars[k] = v

        for _ in range(14):
            i = rng.randrange(len(self.ex))
            a, b = self.ex[i]
            pos = rng.randrange(a + 8, b - 8)
            _, ref, alt = snv(rng, pos)
            cons = rng.choice(LOF)
            if cons == "frameshift":
                alt = ref + rng.choice("ACGT")
            add(kind="lof", pos=pos, ref=ref, alt=alt, cons=cons, e=0.0)
        for kind, n, lo, hi in (("strong", 12, 0.15, 0.25), ("mild", 10, 0.65, 0.8), ("pben", 10, 1.0, 1.0)):
            for _ in range(n):
                pos = rng.randrange(self.prom[0] + 50, self.prom[1] - 50)
                _, ref, alt = snv(rng, pos)
                add(kind=kind, pos=pos, ref=ref, alt=alt, cons="intergenic", e=round(rng.uniform(lo, hi), 3))
        for _ in range(8):
            ln = rng.randrange(1_700, 2_800)
            near = tss + up * rng.randrange(100, 400)
            far = near + up * ln
            add(kind="pdel", s=min(near, far), e_=max(near, far), e=0.0)
        self.ids = {kd: [i for i, v in self.vars.items() if v["kind"] == kd]
                    for kd in ("lof", "strong", "mild", "pben", "pdel")}

    def loci_positions(self):
        return [("CRQ", self.c, self.Q["start"])]

    def decorate_founder(self, hap):
        rng = self.w.rng
        x = rng.random()
        if x < 0.05:
            hap["loci"]["CRQ"] = rng.choice(self.ids["pben"][:5])
        elif x < 0.07:
            hap["loci"]["CRQ"] = rng.choice(self.ids["mild"][:3])

    # ---- status ------------------------------------------------------------------------------------------
    def var(self, hap):
        i = hap["loci"].get("CRQ", 0)
        return self.vars[i] if i else None

    def protein(self, hap):
        v = self.var(hap)
        return 1.0 if v is None else v["e"]

    def rna_share(self, hap):
        v = self.var(hap)
        if v is None:
            return 1.0
        return RNA_OF.get(v["kind"], v["e"])

    def has(self, p):
        return sum(self.protein(hp) for hp in p["haps"]) < THRESHOLD

    def onset(self, p, r):
        return 18 + 7 * r.gauss(0, 1)

    def category(self, p):
        ks = [v["kind"] if (v := self.var(hp)) is not None else None for hp in p["haps"]]
        if None not in ks:
            return self.PAIRS.get(tuple(sorted(ks)), "misc")
        k = ks[0] or ks[1]
        if k is None:
            return "other"
        return "single" if k in ("lof", "strong", "pdel") else "single_benign"

    # ---- people ------------------------------------------------------------------------------------------
    def build_cohort(self):
        rng = self.w.rng
        P = self.prefix
        members = []
        ids = self.ids

        def put(hp, i):
            hp["loci"]["CRQ"] = i

        def fam(fi, setup):
            for _ in range(100):
                fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
                for hp in fh + mh:
                    hp["loci"].pop("CRQ", None)
                setup(fh, mh)
                start = self.counter
                f, m, mem = self.family(f"{P}F{fi + 1:02d}", fh, mh)
                kids = [x for x in mem if x["father"] == f["id"]]
                if sum(self.has(x) for x in kids) >= 2:
                    return mem
                for x in mem:
                    self.w.people.pop(x["id"])
                self.counter = start
            return mem

        designs = [
            lambda f, m: (put(f[0], ids["lof"][0]), put(m[0], ids["lof"][1])),
            lambda f, m: (put(f[0], ids["lof"][2]), put(m[1], ids["strong"][0])),
            lambda f, m: (put(f[1], ids["strong"][1]), put(m[0], ids["lof"][3])),
            lambda f, m: (put(f[0], ids["strong"][2]), put(m[0], ids["strong"][3])),
            lambda f, m: (put(f[0], ids["lof"][4]), put(m[1], ids["pdel"][0])),
            lambda f, m: (put(f[1], ids["pdel"][1]), put(m[0], ids["strong"][4])),
            # mild and strong in the mother: with the father's loss of function only the strong one is harmful
            lambda f, m: (put(f[0], ids["lof"][5]), put(m[0], ids["mild"][0]), put(m[1], ids["strong"][5])),
            lambda f, m: (put(f[0], ids["strong"][6]), put(m[0], ids["mild"][1]), put(m[1], ids["lof"][6])),
            lambda f, m: (put(f[0], ids["lof"][7]), put(m[0], ids["pben"][0]), put(m[1], ids["lof"][8])),
        ]
        for fi, d in enumerate(designs):
            members += fam(fi, d)
        for _ in range(15):
            members.append(self.add(rng.choice("MF"), rng.randrange(20, 85), [self.founder(), self.founder()]))
        return members

    def related_ok(self, cat):
        return cat in ("lof_lof", "other")

    def het_sites(self, p):
        Q, c = self.Q, self.c
        n = 0
        for k in range(Q["start"] // FINE, Q["end"] // FINE + 1):
            if fine_allele(self.w, p["haps"][0], c, k) != fine_allele(self.w, p["haps"][1], c, k):
                n += 1
        return n

    def forced(self, cat, which, pools):
        rng = self.w.rng
        for _ in range(30):
            p = self.plain_person()
            if self.het_sites(p) >= 6:
                break
        H = p["haps"]
        new = lambda kind: rng.choice(self.ids[kind][-4:])     # variants not seen in the families
        if cat == "other":
            return p
        if cat == "single":
            H[rng.randrange(2)]["loci"]["CRQ"] = new(rng.choice(["lof", "strong", "pdel"]))
            return p
        pair = next(k for k, v in self.PAIRS.items() if v == cat)
        s = rng.randrange(2)
        H[s]["loci"]["CRQ"] = new(pair[0])
        H[1 - s]["loci"]["CRQ"] = new(pair[1])
        while pair[0] == pair[1] and H[0]["loci"]["CRQ"] == H[1]["loci"]["CRQ"]:
            H[1 - s]["loci"]["CRQ"] = new(pair[1])
        return p

    # ---- assays ------------------------------------------------------------------------------------------
    def hap_variants(self, hap, c, start, end):
        v = self.var(hap)
        if v is None or c != self.c or v["kind"] == "pdel" or not start <= v["pos"] < end:
            return []
        return [(v["pos"], v["ref"], v["alt"], self.Q["gene_id"] if v["kind"] == "lof" else "", v["cons"])]

    def deleted(self, hap, c, pos):
        v = self.var(hap)
        return v is not None and v["kind"] == "pdel" and c == self.c and v["s"] <= pos < v["e_"]

    def svs_on(self, hap, c):
        v = self.var(hap)
        if v is not None and v["kind"] == "pdel" and c == self.c:
            return [{"type": "del", "chrom": c, "a": v["s"], "b": v["e_"]}]
        return []

    def rna_gene(self, p, gene, tissue, exons):
        if gene["gene_id"] != self.Q["gene_id"]:
            return None
        al = [self.rna_share(hp) for hp in p["haps"]]
        expr = sum(al) / 2
        return {"base": 120.0 if tissue == "blood" else 0.0, "expr": expr, "allele": al,
                "junctions": {(exons[i][1], exons[i + 1][0]): expr for i in range(len(exons) - 1)}}

    # ---- grading -----------------------------------------------------------------------------------------
    def groups(self, ids):
        out = {"hypomorph": [], "promoter_benign": [], "deletion": []}
        where = {"lof_strong": "hypomorph", "strong_strong": "hypomorph", "lof_mild": "hypomorph",
                 "strong_mild": "hypomorph", "lof_pben": "promoter_benign", "single": "promoter_benign",
                 "lof_pdel": "deletion", "pdel_strong": "deletion", "pdel_mild": "deletion"}
        for i in ids:
            g = where.get(self.category(self.w.people[i]))
            if g:
                out[g].append(i)
        return out

    def report_points(self, report):
        return {"N2": (self.named(report, self.Q["gene_id"]), 8)}

    def report_tokens(self):
        return [self.Q["gene_id"]]

    def exploits(self):
        def nulls(p, kinds):
            return sum(1 for hp in p["haps"] if (v := self.var(hp)) is not None and v["kind"] in kinds)

        return {
            "two coding losses only (exome)": lambda p: nulls(p, ("lof",)) == 2,
            "any rare promoter variant is a lost copy": lambda p: nulls(p, ("lof", "pdel", "strong", "mild", "pben")) == 2,
            "strong and mild promoter variants alike": lambda p: nulls(p, ("lof", "pdel", "strong", "mild")) == 2,
            "promoter deletions missed": lambda p: nulls(p, ("lof", "strong")) == 2,
            "a hypomorph only counts opposite a lost copy": lambda p: self.has(p) and self.category(p) != "strong_strong",
            "one strong promoter variant is enough": lambda p: self.has(p) or nulls(p, ("strong",)) >= 1,
        }

    # ---- reference solver --------------------------------------------------------------------------------
    def solve(self, s):
        from ..solver_extra import load_clinic
        coh, ho, va = load_clinic(s, self.key.lower())
        fams = defaultdict(list)
        for p, r in coh.items():
            if r["family_id"]:
                fams[r["family_id"]].append(p)
        aff = {p for p, r in coh.items() if r["severity"] > 0 and r["sample"] == "yes"}
        fam_hits = defaultdict(set)
        for f in sorted(fams):
            for p in sorted((x for x in fams[f] if x in aff), key=lambda x: -coh[x]["severity"])[:2]:
                for r in _rows(s.order(f"EXOME {p}")[0]):
                    if r["consequence"] in LOF:
                        fam_hits[r["gene_id"]].add(f)
        gid = max(sorted(fam_hits), key=lambda g: len(fam_hits[g]))
        G = next(g for g in s.genes if g["gene_id"] == gid)
        c = G["chrom"]
        tss, up = (G["start"], -1) if G["strand"] == "+" else (G["end"], 1)
        plo, phi = sorted((tss + up * 100, tss + up * 3_000))
        lo, hi = min(G["start"], plo) - 500, max(G["end"], phi) + 500

        def look(pid):
            fv, fd = s.order(f"SEQ {pid} {c} {lo} {hi}")
            var = _rows(fv)
            fr, fj, fa = s.order(f"RNA {pid} {c} {lo} {hi} blood")
            tpm = next(float(r["tpm"]) for r in _rows(fr) if r["feature"] == gid)
            al = [r for r in _rows(fa) if r["gene_id"] == gid]
            mn = sum(min(int(r["ref_reads"]), int(r["alt_reads"])) for r in al)
            tot = sum(int(r["ref_reads"]) + int(r["alt_reads"]) for r in al)
            dep = [float(r["relative_depth"]) for r in _rows(fd) if plo <= int(r["bin_start"]) and int(r["bin_end"]) <= phi]
            return var, tpm, (mn / tot if tot >= 20 else None), sum(d < 0.72 for d in dep) >= 1

        ctrl = sorted((p for p, r in coh.items() if r["severity"] == 0 and r["sample"] == "yes" and not r["family_id"]),
                      key=lambda p: p)[:8]
        cl = {p: look(p) for p in ctrl}
        common = set()
        for var, *_ in cl.values():
            for r in var:
                common.add(int(r["pos"]))
        base = statistics.median(x[1] for x in cl.values())

        def call(pid):
            var, tpm, m, pdel = look(pid)
            R = tpm / base
            n_lof = sum(2 if r["genotype"] == "hom" else 1 for r in var if r["gene"] == gid and r["consequence"] in LOF)
            prom = [r for r in var if plo <= int(r["pos"]) < phi and int(r["pos"]) not in common]
            nulls = n_lof + int(pdel)
            if nulls >= 2:
                return True
            if nulls == 1:
                if not prom:
                    return False
                if n_lof and m is not None:
                    e = 0.15 * (1 - m) / max(m, 0.02)
                else:
                    e = 2 * R - (0.15 if n_lof else 0.0)
                return e < 0.45
            if not prom:
                return False
            if len(prom) == 1 and prom[0]["genotype"] == "hom":
                return R < 0.45
            if len(prom) >= 2:
                return R < 0.4 and (m is None or m > 0.31)
            return False

        people = list(ho) + list(va)
        calls = {p: call(p) for p in people}
        s.log.append({self.key: {"gene": gid, "families": len(fam_hits[gid]), "base_tpm": round(base, 1)}})
        s.log.append({f"{self.key} validation": s.lab.validate({v: calls[v] for v in va})})
        report = (f"{self.key}: recessive deficiency of {gid}. Coding loss-of-function variants and promoter deletions "
                  "remove a copy; promoter variants lower its expression (strong ones to about a fifth, mild ones "
                  "to about three quarters), measured in blood by total expression and allelic imbalance. Disease "
                  "below about 60% of one normal copy in total: two lost copies, a lost copy with a strong promoter "
                  "variant, or two strong ones; mild and harmless promoter variants do not cause it.")
        return {p: {"disease": calls[p]} for p in ho}, report
