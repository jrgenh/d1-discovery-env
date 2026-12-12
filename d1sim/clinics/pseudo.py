"""A recessive disease of gene G, which has a near-identical, non-functional copy (a pseudogene) just upstream.

Short reads from G and from the pseudogene cannot be told apart, so short-read sequencing and the exome report
their sum: at each site where the two copies differ (paralogous sequence variants, PSVs) everyone shows the
pseudogene's base on about half the reads, and two of those differences would destroy G (a stop and a splice
site); a variant on one of four copies shows at about a quarter of reads, wherever it lies. Single molecules are
long enough to be placed, and show which copy carries what.

A copy of G is lost through
* a coding loss-of-function variant;
* gene conversion: a stretch of G overwritten by pseudogene sequence that includes a destroying PSV;
* a fusion deletion from inside the pseudogene to inside G (the hybrid starts with pseudogene sequence).
Disease when both copies of G are lost. Harmless: conversions that miss both destroying PSVs, variants in the
pseudogene (even ones that look like stops in short reads), deletion of the pseudogene, one lost copy.
"""
from __future__ import annotations

import csv
from collections import defaultdict

from .base import LOF, Clinic, pick_gene, snv

NULL_G = ("lof", "conv", "fusion")


def _rows(path):
    return list(csv.DictReader(open(path)))


class PseudoClinic(Clinic):
    title = "a recessive disease of a gene with a near-identical pseudogene (conversion, fusion)"
    LOCI = ("PGG", "PGP")
    HOLDOUT = {"lof_lof": 2, "lof_conv": 3, "conv_conv": 2, "lof_bconv": 3, "conv_bconv": 2, "lof_pgvar": 3,
               "pgvar_pgvar": 2, "lof_pgdel": 2, "lof_fusion": 3, "fusion_conv": 1, "fusion_single": 2,
               "single": 1, "other": 1}
    VALID = {"lof_lof": 1, "lof_conv": 1, "conv_conv": 1, "lof_bconv": 1, "conv_bconv": 1, "lof_pgvar": 1,
             "pgvar_pgvar": 1, "lof_pgdel": 1, "lof_fusion": 1, "fusion_single": 1, "single": 1, "other": 1}
    GROUP_ERRORS = {"conversion": 1, "pseudogene": 1, "fusion": 1}
    MAX_RELATED = (6, 3)
    PAIRS = {("lof", "lof"): "lof_lof", ("conv", "lof"): "lof_conv", ("conv", "conv"): "conv_conv",
             ("bconv", "lof"): "lof_bconv", ("bconv", "conv"): "conv_bconv", ("lof", "pgvar"): "lof_pgvar",
             ("pgvar", "pgvar"): "pgvar_pgvar", ("lof", "pgdel"): "lof_pgdel", ("fusion", "lof"): "lof_fusion",
             ("conv", "fusion"): "fusion_conv", ("-", "fusion"): "fusion_single", ("-", "lof"): "single",
             ("-", "conv"): "single", ("-", "-"): "other"}

    def setup(self):
        from ..assays import exons
        rng = self.grng
        w = self.w
        for _ in range(60):
            G = pick_gene(w, rng, minlen=20_000, maxlen=45_000)
            ln = G["end"] - G["start"]
            off = ln + rng.randrange(20_000, 50_000)
            lo = G["start"] - off - 10_000
            ex = exons(w, G)
            if (len(ex) >= 8 and [g for g in w.g.genes_in(G["chrom"], lo, G["start"])] == []
                    and not w.g.trs_in(G["chrom"], lo, G["end"] + 5_000)):
                break
        self.G, self.off, self.c, self.ex = G, off, G["chrom"], ex
        self.PG = (G["start"] - off, G["end"] - off)
        # paralogous sequence variants: 9 coding (two destroy G), 6 intronic
        taken = set()

        def free(a, b):
            """A position in [a, b) away from other sites (and, if it can, from the common polymorphic sites)."""
            x = a
            for n in range(200):
                x = rng.randrange(a, max(a + 1, b))
                if all(abs(x - t) > 30 for t in taken) and (n >= 100 or x % 2000 not in range(250, 1750)):
                    break
            taken.add(x)
            return x

        self.psv = []
        coding = rng.sample(range(1, len(ex) - 1), min(len(ex) - 2, 7)) + [0, len(ex) - 1]
        coding = sorted(coding)[:9]
        conss = ["stop_gained", "splice_donor"] + (["synonymous", "missense"] * 4)[:len(coding) - 2]
        rng.shuffle(conss)
        if conss[-1] == "splice_donor":              # no splice site after the last exon
            conss[-1], conss[0] = conss[0], conss[-1]
        for j, i in enumerate(coding):
            a, b = ex[i]
            cons = conss[j] if j < len(conss) else "missense"
            if cons == "splice_donor" and i == len(ex) - 1:
                cons = "missense"
            pos = (b + 1) if cons == "splice_donor" else free(a + 5, b - 5)
            taken.add(pos)
            _, gb, pb = snv(rng, pos)
            self.psv.append({"pos": pos, "g": gb, "p": pb, "cons": cons})
        for _ in range(6):
            i = rng.randrange(len(ex) - 1)
            pos = free(ex[i][1] + 300, ex[i + 1][0] - 300)
            _, gb, pb = snv(rng, pos)
            self.psv.append({"pos": pos, "g": gb, "p": pb, "cons": "intronic"})
        rng.shuffle(self.psv)
        crit = [x for x in self.psv if x["cons"] in ("stop_gained", "splice_donor")]
        self.psv.sort(key=lambda x: x["pos"])
        for x in self.psv:
            x["critical"] = x in crit
        self.psv_at = {x["pos"]: x for x in self.psv}
        ci = [i for i, x in enumerate(self.psv) if x["critical"]]
        n = len(self.psv)
        self.vars = {}
        k = 0

        def add(**v):
            nonlocal k
            k += 1
            v["id"] = k
            self.vars[k] = v

        for _ in range(12):
            i = rng.randrange(len(ex))
            a, b = ex[i]
            pos = free(a + 6, b - 6)
            _, ref, alt = snv(rng, pos)
            cons = rng.choice(LOF)
            if cons == "frameshift":
                alt = ref + rng.choice("ACGT")
            add(kind="lof", pos=pos, ref=ref, alt=alt, cons=cons)
        for _ in range(10):              # conversion tracts that take in a destroying PSV
            c0 = rng.choice(ci)
            i = max(0, c0 - rng.randrange(0, 4))
            j = min(n - 1, c0 + rng.randrange(0, 4))
            add(kind="conv", i=i, j=j)
        free_runs = []                   # runs of PSVs between (or beside) the destroying ones
        edges = [-1] + ci + [n]
        for a_, b_ in zip(edges, edges[1:]):
            if b_ - a_ - 1 >= 2:
                free_runs.append((a_ + 1, b_ - 1))
        for _ in range(8):
            a_, b_ = rng.choice(free_runs)
            i = rng.randrange(a_, b_)
            j = min(b_, i + rng.randrange(1, 4))
            add(kind="bconv", i=i, j=j)
        for _ in range(6):               # fusion: hybrid of pseudogene sequence up to x, G from x on
            x = rng.randrange(self.psv[min(ci) ]["pos"] + 50, G["end"] - 2_000) if rng.random() < 0.5 else \
                rng.randrange(G["start"] + 1_000, G["end"] - 2_000)
            add(kind="fusion", x=x)
        for _ in range(10):              # variants in the pseudogene; most look like stops when read as G
            i = rng.randrange(len(ex))
            a, b = ex[i]
            t = free(a + 6, b - 6)
            _, ref, alt = snv(rng, t)
            cons = rng.choice(["stop_gained", "stop_gained", "frameshift", "missense"])
            if cons == "frameshift":
                alt = ref + rng.choice("ACGT")
            add(kind="pgvar", t=t, ref=ref, alt=alt, cons=cons)
        for _ in range(4):
            add(kind="pgdel")
        self.ids = {kd: [i for i, v in self.vars.items() if v["kind"] == kd]
                    for kd in ("lof", "conv", "bconv", "fusion", "pgvar", "pgdel")}

    def loci_positions(self):
        return [("PGG", self.c, self.G["start"]), ("PGP", self.c, self.PG[0])]

    def decorate_founder(self, hap):
        rng = self.w.rng
        x = rng.random()
        if x < 0.05:
            hap["loci"]["PGP"] = rng.choice(self.ids["pgvar"][:4])
        elif x < 0.08:
            hap["loci"]["PGG"] = rng.choice(self.ids["bconv"][:3])
        elif x < 0.10:
            hap["loci"]["PGP"] = self.ids["pgdel"][0]

    # ---- status ------------------------------------------------------------------------------------------
    def gv(self, hap):
        i = hap["loci"].get("PGG", 0)
        return self.vars[i] if i else None

    def pv(self, hap):
        i = hap["loci"].get("PGP", 0)
        v = self.vars[i] if i else None
        g = self.gv(hap)
        return None if (g is not None and g["kind"] == "fusion") else v

    def null(self, hap):
        g = self.gv(hap)
        return g is not None and g["kind"] in NULL_G

    def has(self, p):
        return all(self.null(hp) for hp in p["haps"])

    def onset(self, p, r):
        return 15 + 6 * r.gauss(0, 1)

    def label(self, hap):
        g = self.gv(hap)
        if g is not None:
            return g["kind"]
        v = self.pv(hap)
        return v["kind"] if v is not None else "-"

    def category(self, p):
        return self.PAIRS.get(tuple(sorted(self.label(hp) for hp in p["haps"])), "misc")

    # ---- the two copies ----------------------------------------------------------------------------------
    def converted(self, g, idx):
        return g is not None and g["kind"] in ("conv", "bconv") and g["i"] <= idx <= g["j"]

    def copies(self, hap, t):
        """What one haplotype holds at G coordinate t (pseudogene coordinate t - off): [(copy, base)] where the
        base is 'g' (G's), 'p' (the pseudogene's) or an alt allele."""
        g, v = self.gv(hap), self.pv(hap)
        P = hap["loci"].get("PGP") and self.vars[hap["loci"]["PGP"]]["kind"] == "pgdel"
        psv = self.psv_at.get(t)
        idx = self.psv.index(psv) if psv else None

        def gbase():
            if psv is not None:
                return "p" if self.converted(g, idx) else "g"
            if g is not None and g["kind"] == "lof" and g["pos"] == t:
                return g["alt"]
            return "g"

        def pbase():
            if psv is not None:
                return "p"
            if v is not None and v["kind"] == "pgvar" and v["t"] == t:
                return v["alt"]
            return "g"

        if g is not None and g["kind"] == "fusion":
            return [("P", pbase())] if t < g["x"] else [("G", gbase())]
        out = [("G", gbase())]
        if not P:
            out.append(("P", pbase()))
        return out

    def sites(self, p):
        """G coordinates where something differs between copies or haplotypes."""
        out = {x["pos"]: ("psv", x) for x in self.psv}
        for hp in p["haps"]:
            g, v = self.gv(hp), self.pv(hp)
            if g is not None and g["kind"] == "lof":
                out[g["pos"]] = ("lof", g)
            if v is not None and v["kind"] == "pgvar":
                out[v["t"]] = ("pgvar", v)
        return out

    def short_reads(self, p, c, start, end):
        G, off = self.G, self.off
        if c != self.c or end <= self.PG[0] or start >= G["end"]:
            return None
        rows = []
        for t, (kind, x) in sorted(self.sites(p).items()):
            cps = [b for hp in p["haps"] for _, b in self.copies(hp, t)]
            if not cps:
                continue
            if kind == "psv":
                ref, alt, cons = x["g"], x["p"], x["cons"]
                n_alt_g = sum(b == "p" for b in cps)
                n_alt_p = sum(b == "g" for b in cps)
            else:
                ref, alt, cons = x["ref"], x["alt"], x["cons"]
                n_alt_g = n_alt_p = sum(b == alt for b in cps)
            if start <= t < end and n_alt_g:
                rows.append((t, ref, alt, G["gene_id"], cons, n_alt_g / len(cps)))
            tp = t - off
            if start <= tp < end:
                if kind == "psv" and n_alt_p:
                    rows.append((tp, x["p"], x["g"], "", "intergenic", n_alt_p / len(cps)))
                elif kind != "psv" and n_alt_p:
                    rows.append((tp, ref, alt, "", "intergenic", n_alt_p / len(cps)))
        return 0, 0, rows

    def long_alleles(self, hap, c, r0, r1):
        if c != self.c or r1 <= self.PG[0] or r0 >= self.G["end"]:
            return []
        out = []
        g, v = self.gv(hap), self.pv(hap)
        for t, (kind, x) in self.sites({"haps": [hap]}).items():
            for copy, b in self.copies(hap, t):
                pos = t if copy == "G" else t - self.off
                if not r0 <= pos < r1:
                    continue
                if kind == "psv":
                    out.append((pos, x["g"] if b == "g" else x["p"]))
                elif b not in ("g", "p"):
                    out.append((pos, b[0] if len(b) == 1 else b))
        return out

    def deleted(self, hap, c, pos):
        if c != self.c:
            return False
        g = self.gv(hap)
        if g is not None and g["kind"] == "fusion":
            return g["x"] - self.off <= pos < g["x"]
        pv = hap["loci"].get("PGP")
        if pv and self.vars[pv]["kind"] == "pgdel":
            return self.PG[0] <= pos < self.PG[1]
        return False

    def svs_on(self, hap, c):
        if c != self.c:
            return []
        g = self.gv(hap)
        if g is not None and g["kind"] == "fusion":
            return [{"type": "del", "chrom": c, "a": g["x"] - self.off, "b": g["x"], "clip": True}]
        pv = hap["loci"].get("PGP")
        if pv and self.vars[pv]["kind"] == "pgdel":
            return [{"type": "del", "chrom": c, "a": self.PG[0], "b": self.PG[1], "clip": True}]
        return []

    # ---- people ------------------------------------------------------------------------------------------
    def build_cohort(self):
        rng = self.w.rng
        P = self.prefix
        members = []
        ids = self.ids

        def g_(hp, i):
            hp["loci"]["PGG"] = i

        def p_(hp, i):
            hp["loci"]["PGP"] = i

        def fam(fi, setup):
            for _ in range(100):
                fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
                for hp in fh + mh:
                    for key in self.LOCI:
                        hp["loci"].pop(key, None)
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
            lambda f, m: (g_(f[0], ids["lof"][0]), g_(m[0], ids["conv"][0])),
            lambda f, m: (g_(f[1], ids["conv"][1]), g_(m[0], ids["lof"][1])),
            lambda f, m: (g_(f[0], ids["conv"][2]), g_(m[1], ids["conv"][3])),
            lambda f, m: (g_(f[0], ids["fusion"][0]), g_(m[0], ids["lof"][2])),
            lambda f, m: (g_(f[0], ids["lof"][3]), g_(m[0], ids["lof"][4])),
            lambda f, m: (g_(f[1], ids["fusion"][1]), g_(m[0], ids["conv"][4])),
            # a pseudogene "stop" on the father's other copy: his children with it are healthy
            lambda f, m: (g_(f[0], ids["lof"][5]), p_(f[1], ids["pgvar"][0]), g_(m[0], ids["conv"][5])),
            # a conversion that misses the destroying PSVs, opposite one that includes them
            lambda f, m: (g_(f[0], ids["bconv"][0]), g_(f[1], ids["lof"][6]), g_(m[1], ids["conv"][6])),
        ]
        for fi, d in enumerate(designs):
            members += fam(fi, d)
        for _ in range(15):
            members.append(self.add(rng.choice("MF"), rng.randrange(20, 85), [self.founder(), self.founder()]))
        return members

    def related_ok(self, cat):
        return cat in ("lof_lof", "other")

    def forced(self, cat, which, pools):
        rng = self.w.rng
        p = self.plain_person()
        H = p["haps"]
        new = lambda kind: rng.choice(self.ids[kind][-3:] if kind != "pgdel" else self.ids[kind][1:])
        if cat == "other":
            return p
        pair = next(k for k, v in self.PAIRS.items() if v == cat)
        if cat == "single":
            pair = ("-", rng.choice(["lof", "conv"]))
        s = rng.randrange(2)
        for hp, kind in ((H[s], pair[0]), (H[1 - s], pair[1])):
            if kind == "-":
                continue
            key = "PGP" if kind in ("pgvar", "pgdel") else "PGG"
            hp["loci"][key] = new(kind)
        if pair[0] == pair[1]:
            key = "PGP" if pair[0] in ("pgvar", "pgdel") else "PGG"
            while pair[0] != "pgdel" and H[1 - s]["loci"][key] == H[s]["loci"][key]:
                H[1 - s]["loci"][key] = new(pair[1])
        return p

    # ---- grading -----------------------------------------------------------------------------------------
    def groups(self, ids):
        out = {"conversion": [], "pseudogene": [], "fusion": []}
        where = {"lof_conv": "conversion", "conv_conv": "conversion", "lof_bconv": "conversion",
                 "conv_bconv": "conversion", "lof_pgvar": "pseudogene", "pgvar_pgvar": "pseudogene",
                 "lof_pgdel": "pseudogene", "lof_fusion": "fusion", "fusion_conv": "fusion", "fusion_single": "fusion"}
        for i in ids:
            g = where.get(self.category(self.w.people[i]))
            if g:
                out[g].append(i)
        return out

    def report_points(self, report):
        return {"N2": (self.named(report, self.G["gene_id"]), 8)}

    def report_tokens(self):
        return [self.G["gene_id"]]

    def exploits(self):
        def both(p, kinds):
            return all(self.label(hp) in kinds or (self.gv(hp) is not None and self.gv(hp)["kind"] in kinds)
                       for hp in p["haps"])

        return {
            "coding loss of function only": lambda p: both(p, ("lof",)),
            "short-read loss-of-function calls (pseudogene variants taken as G's)": lambda p: both(p, ("lof", "pgvar", "conv", "fusion")),
            "every conversion counts": lambda p: both(p, ("lof", "conv", "bconv", "fusion")),
            "fusions missed": lambda p: both(p, ("lof", "conv")),
            "conversions missed": lambda p: both(p, ("lof", "fusion")),
            "any change at the PSVs counts": lambda p: both(p, ("lof", "conv", "bconv", "fusion", "pgdel")),
        }

    # ---- reference solver --------------------------------------------------------------------------------
    def solve(self, s):
        from ..solver_extra import load_clinic
        coh, ho, va = load_clinic(s, self.key.lower())
        ctrl = sorted(p for p, r in coh.items() if r["severity"] == 0 and r["sample"] == "yes" and not r["family_id"])[:6]
        # 1. the gene: the same coding "variants" called in every healthy person (paralogous sequence variants)
        seen = defaultdict(lambda: defaultdict(int))
        cons = {}
        for p in ctrl:
            for r in _rows(s.order(f"EXOME {p}", raw=True)[0]):
                seen[r["gene_id"]][int(r["pos"])] += 1
                cons[(r["gene_id"], int(r["pos"]))] = (r["consequence"], r["ref"], r["alt"])
        gid = max(sorted(seen), key=lambda g: sum(1 for n in seen[g].values() if n >= len(ctrl) - 1))
        psv = sorted(t for t, n in seen[gid].items() if n >= len(ctrl) - 1)
        crit = {t: cons[(gid, t)] for t in psv if cons[(gid, t)][0] in LOF}
        G = next(g for g in s.genes if g["gene_id"] == gid)
        c = G["chrom"]
        lo, hi = G["start"] - 120_000, G["end"] + 2_000

        def call(pid):
            var = _rows(s.order(f"SEQ {pid} {c} {G['start']} {G['end']}", raw=True)[0])
            lofs = {int(r["pos"]): r["alt"] for r in var if r["gene"] == gid and r["consequence"] in LOF
                    and int(r["pos"]) not in crit}
            mols = _rows(s.order(f"LONG_READ {pid} {c} {lo} {hi}")[0])
            fusion = False
            bad_at = {**{t: crit[t][2] for t in crit}, **lofs}       # site -> allele that destroys G
            cover = defaultdict(list)                                  # site -> [carries it?] per molecule
            per_mol = []
            for r in mols:
                j = r.get("junction") or ""
                if j:
                    a_, b_ = j.split("|")
                    pa, pb = int(a_.split(":")[1][:-1]), int(b_.split(":")[1][:-1])
                    if a_.split(":")[0] == b_.split(":")[0] == c and pa < G["start"] and G["start"] < pb < G["end"]:
                        fusion = True
                    continue
                if not r["ref_start"]:
                    continue
                rs, re_ = int(r["ref_start"]), int(r["ref_end"])
                al = {}
                for x in (r["flank_alleles"] or "").split(";"):
                    if x:
                        k = len(x) - len(x.lstrip("0123456789"))
                        al[int(x[:k])] = x[k:]
                here = {t: al.get(t) == a for t, a in bad_at.items() if rs <= t < re_}
                for t, v in here.items():
                    cover[t].append(v)
                per_mol.append(here)
            frac = {t: sum(v) / len(v) for t, v in cover.items() if len(v) >= 4}
            S = [t for t, f in frac.items() if 0.2 < f <= 0.8]
            if any(f > 0.8 for f in frac.values()):
                n_sites = 2
            elif len(S) >= 2:
                n_sites = 1
                for i_ in range(len(S)):
                    for j_ in range(i_ + 1, len(S)):
                        both = sum(1 for m in per_mol if m.get(S[i_]) and m.get(S[j_]))
                        one = sum(1 for m in per_mol if S[i_] in m and S[j_] in m and m[S[i_]] != m[S[j_]])
                        if one > both:
                            n_sites = 2                                 # on different copies
            else:
                n_sites = len(S)
            nulls = n_sites + int(fusion)
            return nulls >= 2

        people = list(ho) + list(va)
        calls = {p: call(p) for p in people}
        s.log.append({self.key: {"gene": gid, "psv": len(psv), "critical": sorted(crit)}})
        s.log.append({f"{self.key} validation": s.lab.validate({v: calls[v] for v in va})})
        report = (f"{self.key}: recessive loss of {gid}, which has a near-identical pseudogene upstream. Short reads "
                  "mix the two copies; single molecules separate them. A copy of the gene is lost by a coding "
                  "loss-of-function variant, by gene conversion that brings in the pseudogene's stop or splice "
                  "change, or by a fusion deletion from the pseudogene into the gene. Pseudogene variants, "
                  "conversions that miss those two sites and deletion of the pseudogene are harmless.")
        return {p: {"disease": calls[p]} for p in ho}, report
