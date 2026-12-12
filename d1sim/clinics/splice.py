"""A recessive disease of one gene, most of whose alleles act through RNA splicing.

Disease when neither copy of gene S makes normal transcript. A copy is lost through
* a coding loss-of-function variant (seen by the exome; its transcripts are degraded);
* a deep intronic variant that creates a pseudo-exon: most transcripts of that copy include it and are degraded
  (seen as new splice junctions in RNA; the exome sees nothing, sequencing calls it "intronic");
* a synonymous variant at the end of an exon that makes most transcripts skip that exon (the exome calls it
  "synonymous"; RNA shows the exon-skipping junction).
Harmless: deep intronic variants with no effect, weak pseudo-exons included in a few percent of transcripts,
synonymous variants elsewhere, one lost copy, and two lost-copy variants on the same copy (in cis).
Gene S is expressed in blood, so the holdout can be tested on blood RNA.
"""
from __future__ import annotations

import csv
import statistics
from collections import Counter, defaultdict

from ..rng import h
from .base import LOF, Clinic, pick_gene, snv

NMD = 0.2          # share of a copy's transcripts left when they carry a premature stop


def _rows(path):
    return list(csv.DictReader(open(path)))


class SpliceClinic(Clinic):
    title = "a recessive splicing disease (pseudo-exons, exon-skipping synonymous variants)"
    LOCI = ("SPL", "SPC")
    HOLDOUT = {"lof_lof": 2, "lof_pe": 3, "pe_pe": 2, "lof_syn": 3, "lof_weak": 3, "lof_ib": 2, "lof_sb": 3,
               "cis": 4, "single": 2, "other": 1}
    VALID = {"lof_lof": 1, "lof_pe": 2, "pe_pe": 1, "lof_syn": 1, "lof_weak": 2, "lof_ib": 1, "lof_sb": 1,
             "cis": 2, "single": 1, "other": 1}
    GROUP_ERRORS = {"intronic": 1, "synonymous": 1, "phase": 1}
    MAX_RELATED = (8, 4)
    NULL = ("lof", "pe", "syn")

    def setup(self):
        from ..assays import exons
        rng = self.grng
        for _ in range(30):
            g = pick_gene(self.w, rng, minlen=45_000, maxlen=115_000)
            ex = exons(self.w, g)
            introns = [i for i in range(len(ex) - 1) if ex[i + 1][0] - ex[i][1] >= 4_000]
            if len(ex) >= 6 and len(introns) >= 3:
                break
        self.S, self.ex = g, ex
        self.vars = {}
        k = 0

        def add(**v):
            nonlocal k
            k += 1
            v["id"] = k
            self.vars[k] = v

        def in_exon(lo_pad=8, hi_pad=8, which=None):
            i = which if which is not None else rng.randrange(len(ex))
            a, b = ex[i]
            return i, rng.randrange(a + lo_pad, b - hi_pad)

        for _ in range(16):
            _, pos = in_exon()
            p_, ref, alt = snv(rng, pos)
            cons = rng.choice(LOF)
            if cons == "frameshift":
                alt = ref + rng.choice("ACGT")
            add(kind="lof", pos=pos, ref=ref, alt=alt, cons=cons)
        for kind, n, qlo, qhi in (("pe", 12, 0.85, 0.95), ("weak", 10, 0.04, 0.09), ("ib", 10, 0.0, 0.0)):
            for _ in range(n):
                i = rng.choice(introns)
                pos = rng.randrange(ex[i][1] + 1_200, ex[i + 1][0] - 1_200)
                p_, ref, alt = snv(rng, pos)
                add(kind=kind, pos=pos, ref=ref, alt=alt, cons="intronic", intron=i, q=round(rng.uniform(qlo, qhi), 3),
                    pe=(pos - rng.randrange(40, 95), pos + rng.randrange(30, 85)))
        for _ in range(10):
            kx = 1 + rng.randrange(len(ex) - 2)
            pos = ex[kx][1] - rng.randrange(1, 4)
            p_, ref, alt = snv(rng, pos)
            add(kind="syn", pos=pos, ref=ref, alt=alt, cons="synonymous", exon=kx, q=round(rng.uniform(0.9, 0.98), 3))
        for _ in range(10):
            _, pos = in_exon(15, 15)
            p_, ref, alt = snv(rng, pos)
            add(kind="sb", pos=pos, ref=ref, alt=alt, cons="synonymous")
        self.ids = {kd: [i for i, v in self.vars.items() if v["kind"] == kd]
                    for kd in ("lof", "pe", "weak", "ib", "syn", "sb")}

    def loci_positions(self):
        return [("SPL", self.S["chrom"], self.S["start"]), ("SPC", self.S["chrom"], self.S["start"])]

    def decorate_founder(self, hap):
        rng = self.w.rng
        x = rng.random()
        if x < 0.04:
            hap["loci"]["SPL"] = rng.choice(self.ids["ib"][:5])
        elif x < 0.08:
            hap["loci"]["SPL"] = rng.choice(self.ids["sb"][:5])
        elif x < 0.10:
            hap["loci"]["SPL"] = rng.choice(self.ids["weak"][:4])

    # ---- status ------------------------------------------------------------------------------------------
    def kinds(self, hap):
        return [self.vars[v]["kind"] for v in (hap["loci"].get("SPL"), hap["loci"].get("SPC")) if v]

    def null(self, hap):
        return any(k in self.NULL for k in self.kinds(hap))

    def has(self, p):
        return all(self.null(hp) for hp in p["haps"])

    def onset(self, p, r):
        return 22 + 8 * r.gauss(0, 1)

    def category(self, p):
        ka, kb = (self.kinds(hp) for hp in p["haps"])
        na, nb = ([k for k in ks if k in self.NULL] for ks in (ka, kb))
        if na and nb:
            pair = tuple(sorted((na[0], nb[0])))
            return {("lof", "lof"): "lof_lof", ("lof", "pe"): "lof_pe", ("pe", "pe"): "pe_pe",
                    ("lof", "syn"): "lof_syn"}.get(pair, "null_other")
        if len(na) >= 2 or len(nb) >= 2:
            return "cis" if not (ka if nb else kb) else "cis_other"
        if na or nb:
            other = kb if na else ka
            first = (na or nb)[0]
            if first == "lof" and other:
                return {"weak": "lof_weak", "ib": "lof_ib", "sb": "lof_sb"}.get(other[0], "single_other")
            return "single" if not other else "single_other"
        return "other" if not (ka or kb) else "benign_only"

    # ---- people ------------------------------------------------------------------------------------------
    def build_cohort(self):
        rng = self.w.rng
        P = self.prefix
        members = []
        ids = self.ids

        def put(hp, v, key="SPL"):
            hp["loci"][key] = v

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

        c = rng.choice
        designs = [
            lambda f, m: (put(f[0], ids["lof"][0]), put(m[0], ids["lof"][1])),
            lambda f, m: (put(f[0], ids["lof"][2]), put(m[1], ids["pe"][0])),
            lambda f, m: (put(f[1], ids["pe"][1]), put(m[0], ids["lof"][3])),
            lambda f, m: (put(f[0], ids["pe"][2]), put(m[0], ids["pe"][3])),
            lambda f, m: (put(f[0], ids["lof"][4]), put(m[1], ids["syn"][0])),
            lambda f, m: (put(f[1], ids["syn"][1]), put(m[0], ids["pe"][4])),
            # weak pseudo-exon and a strong one in the mother; the children with the weak one are healthy
            lambda f, m: (put(f[0], ids["lof"][5]), put(m[0], ids["weak"][0]), put(m[1], ids["pe"][5])),
            # two lost-copy variants in cis in the father, healthy; with the mother's allele the children are ill
            lambda f, m: (put(f[0], ids["lof"][6]), put(f[0], ids["pe"][6], "SPC"), put(m[1], ids["lof"][7])),
            # a benign synonymous variant opposite a loss of function
            lambda f, m: (put(f[0], ids["lof"][8]), put(f[1], ids["sb"][0]), put(m[0], ids["syn"][2])),
        ]
        for fi, d in enumerate(designs):
            members += fam(fi, d)
        for _ in range(15):
            members.append(self.add(c("MF"), rng.randrange(20, 85), [self.founder(), self.founder()]))
        return members

    def related_ok(self, cat):
        return cat in ("lof_lof", "single", "other")

    def forced(self, cat, which, pools):
        rng = self.w.rng
        p = self.plain_person()
        H = p["haps"]
        ids = self.ids
        pick = lambda kind: rng.choice(ids[kind][-4:])     # alleles not used in the families or the population
        s = rng.randrange(2)
        A, B = H[s], H[1 - s]
        if cat == "other":
            return p
        if cat == "single":
            A["loci"]["SPL"] = pick(rng.choice(self.NULL))
            return p
        if cat == "cis":
            a, b = rng.sample(["lof", "pe", "syn", "lof"], 2)
            A["loci"]["SPL"] = pick(a)
            A["loci"]["SPC"] = pick(b)
            while A["loci"]["SPC"] == A["loci"]["SPL"]:
                A["loci"]["SPC"] = pick(b)
            return p
        x, y = cat.split("_")
        A["loci"]["SPL"] = pick(x)
        B["loci"]["SPL"] = pick(y)
        while x == y and B["loci"]["SPL"] == A["loci"]["SPL"]:
            B["loci"]["SPL"] = pick(y)
        return p

    # ---- assays ------------------------------------------------------------------------------------------
    def hap_variants(self, hap, c, start, end):
        if c != self.S["chrom"]:
            return []
        out = []
        for key in ("SPL", "SPC"):
            i = hap["loci"].get(key)
            if i:
                v = self.vars[i]
                if start <= v["pos"] < end:
                    out.append((v["pos"], v["ref"], v["alt"], self.S["gene_id"], v["cons"]))
        return out

    def _hap_model(self, hap):
        """(expression of this copy, {junction: weight}) relative to one normal copy."""
        ex = self.ex
        canon = {(ex[i][1], ex[i + 1][0]): 1.0 for i in range(len(ex) - 1)}
        extra = {}
        e = 1.0
        for i in (hap["loci"].get("SPL"), hap["loci"].get("SPC")):
            if not i:
                continue
            v = self.vars[i]
            if v["kind"] == "lof":
                e *= NMD
            elif v["kind"] in ("pe", "weak"):
                q = v["q"]
                keep = (1 - q) + q * NMD
                j = (ex[v["intron"]][1], ex[v["intron"] + 1][0])
                for jj in canon:
                    canon[jj] *= keep
                canon[j] *= (1 - q) / keep
                for jj in ((ex[v["intron"]][1], v["pe"][0]), (v["pe"][1], ex[v["intron"] + 1][0])):
                    extra[jj] = extra.get(jj, 0.0) + q * NMD
                e *= keep
            elif v["kind"] == "syn":
                q, kx = v["q"], v["exon"]
                for jj in ((ex[kx - 1][1], ex[kx][0]), (ex[kx][1], ex[kx + 1][0])):
                    canon[jj] *= 1 - q
                jj = (ex[kx - 1][1], ex[kx + 1][0])
                extra[jj] = extra.get(jj, 0.0) + q
        # a premature stop on this copy degrades all of its transcripts
        f = NMD if any(self.vars[i]["kind"] == "lof" for i in (hap["loci"].get("SPL"), hap["loci"].get("SPC")) if i) else 1.0
        out = {j: w_ * f for j, w_ in canon.items()}
        for j, w_ in extra.items():
            out[j] = out.get(j, 0.0) + w_ * f
        return e, out

    def rna_gene(self, p, gene, tissue, exons):
        if gene["gene_id"] != self.S["gene_id"]:
            return None
        es, js = [], {}
        for hp in p["haps"]:
            e, j = self._hap_model(hp)
            es.append(e)
            for k, v in j.items():
                js[k] = js.get(k, 0.0) + v / 2
        return {"base": 90.0 if tissue == "blood" else 0.0, "expr": sum(es) / 2, "junctions": js, "allele": es}

    # ---- grading -----------------------------------------------------------------------------------------
    def groups(self, ids):
        out = {"intronic": [], "synonymous": [], "phase": []}
        where = {"lof_pe": "intronic", "pe_pe": "intronic", "lof_weak": "intronic", "lof_ib": "intronic",
                 "lof_syn": "synonymous", "lof_sb": "synonymous", "cis": "phase"}
        for i in ids:
            g = where.get(self.category(self.w.people[i]))
            if g:
                out[g].append(i)
        return out

    def report_points(self, report):
        return {"N2": (self.named(report, self.S["gene_id"]), 8)}

    def report_tokens(self):
        return [self.S["gene_id"]]

    def exploits(self):
        def hits(p, count):
            return [sum(1 for k in self.kinds(hp) if k in count) for hp in p["haps"]]

        def both(p, count):
            a, b = hits(p, count)
            return a >= 1 and b >= 1

        return {
            "coding loss of function only (exome)": lambda p: both(p, ("lof",)),
            "coding plus pseudo-exons, synonymous ignored": lambda p: both(p, ("lof", "pe")),
            "any rare intronic variant counts": lambda p: both(p, ("lof", "pe", "weak", "ib", "syn")),
            "weak pseudo-exons count": lambda p: both(p, ("lof", "pe", "weak", "syn")),
            "every synonymous variant counts": lambda p: both(p, ("lof", "pe", "syn", "sb")),
            "two hits anywhere (phase ignored)": lambda p: sum(hits(p, self.NULL)) >= 2,
            "low total expression only": lambda p: sum(self._hap_model(hp)[0] for hp in p["haps"]) / 2 < 0.45,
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
        # 1. the gene: loss-of-function variants in affected people of several families
        fam_hits = defaultdict(set)
        for f in sorted(fams):
            for p in sorted((x for x in fams[f] if x in aff), key=lambda x: -coh[x]["severity"])[:2]:
                for r in _rows(s.order(f"EXOME {p}")[0]):
                    if r["consequence"] in LOF:
                        fam_hits[r["gene_id"]].add(f)
        gid = max(sorted(fam_hits), key=lambda g: len(fam_hits[g]))
        G = next(g for g in s.genes if g["gene_id"] == gid)
        c, a, b = G["chrom"], G["start"] - 1_000, G["end"] + 1_000

        def junctions(pid):
            f = s.order(f"RNA {pid} {c} {a} {b} blood")[1]
            return {(int(r["intron_start"]), int(r["intron_end"])): int(r["reads"]) for r in _rows(f)
                    if r["gene_id"] == gid}

        # 2. canonical junctions and their read counts in healthy older people
        ctrl = sorted((p for p, r in coh.items() if r["severity"] == 0 and r["sample"] == "yes" and r["age"] >= 40),
                      key=lambda p: (-coh[p]["age"], p))[:5]
        cj = [junctions(p) for p in ctrl]
        canon = {j: statistics.mean(x.get(j, 0) for x in cj) for j in set().union(*cj)}
        canon = {j: m for j, m in canon.items() if m >= 20}

        def lost(pid):
            js = junctions(pid)
            ratios = sorted(js.get(j, 0) / m for j, m in canon.items())
            return ratios[1] < 0.38                # normal transcript lost from both copies at some junction

        people = list(ho) + list(va)
        calls = {p: lost(p) for p in people}
        s.log.append({self.key: {"gene": gid, "families": len(fam_hits[gid]), "canonical": len(canon)}})
        s.log.append({f"{self.key} validation": s.lab.validate({v: calls[v] for v in va})})
        report = (f"{self.key}: recessive loss of {gid}. A copy is lost through coding loss-of-function variants, "
                  "deep intronic variants that create a pseudo-exon (new splice junctions in blood RNA) or "
                  "synonymous variants at exon ends that make the exon be skipped; disease when both copies are "
                  "lost (in trans). Weak pseudo-exons, other intronic and synonymous variants and two variants "
                  "in cis are harmless.")
        return {p: {"disease": calls[p]} for p in ho}, report
