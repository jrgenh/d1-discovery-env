"""What every additional clinic (disease) provides, and the machinery they share.

A clinic is one disease seen at one clinic of the same population as D1. It has its own part of the genome, its
own families, holdout and validation people, its own grading, exploit baselines and reference-solver step.
Everything a clinic draws comes from its own random streams, seeded by (case seed, clinic index, sub-seed), and
its founders get their own range of founder IDs, so one clinic can be rebuilt with a new sub-seed while D1 and
every other clinic stay exactly as they were.
"""
from __future__ import annotations

import math
import random
import re
from contextlib import contextmanager

from ..rng import h, sid

LOF = ("stop_gained", "frameshift", "splice_donor")


class Clinic:
    key = "D?"
    prefix = "?"
    title = ""                      # one line for the docs
    LOCI: tuple = ()                # haplotype loci this clinic uses
    HOLDOUT: dict = {}
    VALID: dict = {}
    GROUP_ERRORS: dict = {}
    MAX_RELATED = (10, 5)           # holdout, validation people taken from cohort couples' children
    ONSET_MAX = 58.0

    def __init__(self, w, idx: int, subseed: int):
        self.w, self.idx, self.subseed = w, idx, subseed
        self.grng = random.Random(h(w.seed, 811, idx, subseed))     # this clinic's part of the genome
        self.prng = random.Random(h(w.seed, 812, idx, subseed))     # its people
        self.fid0 = 10_000_000 * (idx + 1)
        self.counter = 0
        self.holdout, self.validation = [], []

    # ---- genome ------------------------------------------------------------------------------------------
    def setup(self):
        """Draw this clinic's part of the genome (called on build and on load)."""

    def loci_positions(self):
        """(locus key, chrom, position) of each haplotype locus, for meiosis."""
        return []

    # ---- people ------------------------------------------------------------------------------------------
    @contextmanager
    def stream(self):
        """Run World methods (founder_hap, meiosis, child) on this clinic's random stream and founder IDs."""
        w = self.w
        saved = (w.rng, w.n_founder)
        w.rng, w.n_founder = self.prng, self.fid0 + getattr(self, "_nf", 0)
        try:
            yield self.prng
        finally:
            self._nf = w.n_founder - self.fid0
            w.rng, w.n_founder = saved

    def pid(self):
        self.counter += 1
        return f"{self.prefix}{self.counter:04d}"

    def sanitize(self, hap):
        """Founders of this clinic carry no cause of D1."""
        w = self.w
        L = hap["loci"]
        units, strong = L["ARR"]
        if strong and units > w.T - 8:
            L["ARR"] = [max(6, w.T - 8 - w.rng.randrange(0, 6)), True]
        L["MOD"] = L["DOM"] = L["REC"] = 0
        if L["DEL"] == 1:
            L["DEL"] = 0
        return hap

    def founder(self):
        hp = self.sanitize(self.w.founder_hap())
        self.decorate_founder(hp)
        return hp

    def decorate_founder(self, hap):
        """Population (benign) alleles of this clinic's loci."""

    def add(self, sex, age, haps, father=None, mother=None, family=None, alive=True):
        p = self.w.add(self.pid(), sex, age, haps, father, mother, family, alive)
        p["clinic"] = self.key
        return p

    def child(self, fa, mo, age, family):
        w = self.w
        haps = [w.meiosis(fa, True), w.meiosis(mo, False)]
        c = self.add(w.rng.choice("MF"), age, haps, fa["id"], mo["id"], family)
        self.on_child(c, fa, mo)
        return c

    def on_child(self, c, fa, mo):
        """Hook: de novo events, uniparental disomy, mitochondria ..."""

    def family(self, fam, fh, mh, n_children=(5, 9), spouse_rate=0.9, grandchildren=(3, 6), g1_age=None):
        """Founder couple, their children, the children's spouses and grandchildren. Returns (father, mother,
        members)."""
        rng = self.w.rng
        g1 = g1_age or rng.randrange(72, 95)
        f = self.add("M", g1, fh, family=fam, alive=rng.random() < (0.85 if g1 < 82 else 0.6))
        m = self.add("F", g1 - rng.randrange(0, 5), mh, family=fam, alive=rng.random() < (0.9 if g1 < 84 else 0.65))
        self.on_founders(f, m)
        members = [f, m]
        g2 = [self.child(f, m, m["age"] - rng.randrange(22, 36), fam) for _ in range(rng.randrange(*n_children))]
        members += g2
        for c in g2:
            if rng.random() < spouse_rate:
                s = self.add("F" if c["sex"] == "M" else "M", c["age"] + rng.randrange(-4, 5),
                             [self.founder(), self.founder()], family=fam)
                self.on_founders(s, None)
                members.append(s)
                fa, mo = (c, s) if c["sex"] == "M" else (s, c)
                for _ in range(rng.randrange(*grandchildren)):
                    members.append(self.child(fa, mo, mo["age"] - rng.randrange(20, 31), fam))
        return f, m, members

    def on_founders(self, a, b):
        """Hook: founders of a family (b may be None for a spouse)."""

    def build_cohort(self):
        raise NotImplementedError

    # ---- mitochondria, for every person -------------------------------------------------------------------
    def assign_mt(self, people):
        r = random.Random(h(self.w.seed, 813, self.idx, self.subseed))
        lin = self.fid0
        for p in people:
            if "mt" in p:
                continue
            mo = self.w.people.get(p.get("mother") or "")
            if mo is not None and "mt" in mo:
                p["mt"] = child_mt(r, mo)
            else:
                seed = p.pop("mt_seed", (0, 0.0))
                lin = self.lineage(lin + 1, seed[2] if len(seed) > 2 else None)
                dec = round(r.uniform(0.1, 0.9), 3) if r.random() < 0.08 else 0.0
                p["mt"] = {"lin": lin, "v": seed[0], "h": seed[1], "dec": dec}

    def lineage(self, lin, want=None):
        """A new mitochondrial lineage number at or after lin (the mitochondrial clinic may need a background)."""
        return lin

    # ---- status ------------------------------------------------------------------------------------------
    def has(self, p) -> bool:
        raise NotImplementedError

    def onset(self, p, r) -> float:
        return 30 + 8 * r.gauss(0, 1)

    def excess(self, p) -> float:
        return 0.0

    def phenotype(self, p) -> int:
        r = random.Random(h(self.w.seed, 97, sid(p["id"])))
        if not self.has(p):
            return 0
        onset = max(5.0, min(self.ONSET_MAX, self.onset(p, r)))
        p["onset"] = round(onset, 1)
        if p["age"] < onset:
            return 0
        s = 1 + int((p["age"] - onset) / 12 + 5 * self.excess(p) + 0.5 * r.gauss(0, 1))
        return max(1, min(4, s))

    def category(self, p) -> str:
        raise NotImplementedError

    # ---- holdout and validation ---------------------------------------------------------------------------
    def forced(self, cat, which, pools):
        """An unrelated person of category cat (or None to skip)."""
        raise NotImplementedError

    def plain_person(self, age_range=(8, 75)):
        w = self.w
        hp = [self.sanitize(w.founder_hap()), self.sanitize(w.founder_hap())]
        return dict(id="", sex=w.rng.choice("MF"), age=w.rng.randrange(*age_range), haps=hp, father=None,
                    mother=None, family=None, alive=True, clinic=self.key,
                    mt={"lin": self.fid0 + 900_000 + w.rng.randrange(10 ** 6), "v": 0, "h": 0.0, "dec": 0.0})

    def related_candidate(self, fa, mo, age):
        w = self.w
        cand = dict(id="", sex=w.rng.choice("MF"), age=age, haps=[w.meiosis(fa, True), w.meiosis(mo, False)],
                    father=fa["id"], mother=mo["id"], family=fa["family"] or mo["family"], alive=True,
                    clinic=self.key)
        cand["mt"] = child_mt(w.rng, mo)
        self.on_child_candidate(cand, fa, mo)
        return cand

    def on_child_candidate(self, cand, fa, mo):
        self.on_child(cand, fa, mo)

    def related_ok(self, cat) -> bool:
        return True

    def pools(self, which):
        return {}

    def make_set(self, which, quota, max_related):
        w = self.w
        rng = w.rng
        need = dict(quota)
        couples = {}
        for p in w.people.values():
            if p.get("clinic") == self.key and p["father"] and p["mother"] and "severity" in p:
                couples[(p["father"], p["mother"])] = True
        couples = [(w.people[a], w.people[b]) for a, b in couples]
        cands = []
        for _ in range(400):
            if not couples or sum(1 for c in cands if c["father"]) >= max_related:
                break
            fa, mo = rng.choice(couples)
            age = mo["age"] - rng.randrange(20, 34)
            if age < 3:
                continue
            cand = self.related_candidate(fa, mo, age)
            cat = self.category(cand)
            if self.related_ok(cat) and need.get(cat, 0) > 0:
                need[cat] -= 1
                cands.append(cand)
        pools = self.pools(which)
        for cat, n in need.items():
            for _ in range(n):
                c = self.forced(cat, which, pools)
                assert self.category(c) == cat, (self.key, cat, self.category(c))
                cands.append(c)
        rng.shuffle(cands)
        ids = []
        for i, c in enumerate(cands):
            c["id"] = f"{self.prefix}{which}{i + 1:02d}"
            c["sample"] = True
            c["blood_only"] = True
            c["category"] = self.category(c)
            w.people[c["id"]] = c
            ids.append(c["id"])
        return ids

    def build(self):
        with self.stream():
            members = self.build_cohort()
            self.assign_mt(members)
            for p in members:
                p["age"] = max(1, p["age"])
                p["severity"] = self.phenotype(p)
                p["sample"] = p["alive"] and self.w.rng.random() < 0.94
            self.holdout = self.make_set("H", self.HOLDOUT, self.MAX_RELATED[0])
            self.validation = self.make_set("V", self.VALID, self.MAX_RELATED[1])

    def state(self) -> dict:
        """Anything grading or category() needs that is not stored on people (saved with the world)."""
        return {}

    def load_state(self, st: dict):
        pass

    # ---- assay hooks (defaults: nothing) -----------------------------------------------------------------
    def deleted(self, hap, c, pos) -> bool:
        return False

    def svs_on(self, hap, c):
        """Rearrangements on this haplotype on chromosome c: [{"type": "del"|"inv", "chrom", "a", "b"}]."""
        return []

    def gained(self, hap, c, pos) -> int:
        """Extra copies of (c, pos) this haplotype carries on another chromosome (a translocated segment)."""
        return 0

    def long_alleles(self, hap, c, r0, r1):
        """Bases single molecules report at this clinic's sites between r0 and r1: [(pos, base)]."""
        return []

    def short_reads(self, p, c, start, end):
        """Where short reads cannot be placed uniquely: (lo, hi, [(pos, ref, alt, gene_id, consequence, alt_fraction)])
        replacing every variant call in [lo, hi), or None."""
        return None

    def rna_gene(self, p, gene, tissue, exons):
        """This clinic's model of one gene's RNA: {"base": tpm floor, "expr": share of normal output,
        "junctions": {(intron_start, intron_end): weight, 1 = one normal person}, "allele": [weight of each copy]}
        or None."""
        return None

    def hap_variants(self, hap, c, start, end):
        """Variants this clinic's loci put on a haplotype: [(pos, ref, alt, gene_id, consequence)]."""
        return []

    def mosaic_variants(self, p, c, start, end):
        """Variants present in only some blood cells: [(pos, ref, alt, gene_id, consequence, fraction)]."""
        return []

    def meth(self, p, hidx, c, pos):
        return None

    def rna_base(self, p, gene, tissue):
        return None

    def reference_files(self) -> dict:
        return {}

    # ---- grading -----------------------------------------------------------------------------------------
    def groups(self, ids) -> dict:
        raise NotImplementedError

    def report_points(self, report) -> dict:
        return {}

    def grade(self, ho, report) -> dict:
        ids = self.holdout
        truth = {i: self.has(self.w.people[i]) for i in ids}
        call = {i: (ho.get(i) or {}).get("disease") is True or (ho.get(i) or {}).get("d1") is True for i in ids}
        tp = sum(truth[i] and call[i] for i in ids)
        fn = sum(truth[i] and not call[i] for i in ids)
        tn = sum(not truth[i] and not call[i] for i in ids)
        fp = sum(not truth[i] and call[i] for i in ids)
        sens, spec = tp / max(1, tp + fn), tn / max(1, tn + fp)
        acc = (tp + tn) / len(ids)
        grp = self.groups(ids)
        errs = {g: [i for i in m if call[i] != truth[i]] for g, m in grp.items()}
        crit = {"C1": sens >= 0.9, "C2": spec >= 0.9}
        for j, (g, lim) in enumerate(self.GROUP_ERRORS.items()):
            crit[f"C{j + 3}"] = len(errs[g]) <= lim
        rp = self.report_points(report)
        pts = (100 - 12 - sum(v[1] for v in rp.values())) / len(crit)
        s = {c: pts * ok for c, ok in crit.items()}
        s["N1"] = 12 * max(0.0, (acc - 0.5) / 0.5)
        for k, (ok, w_) in rp.items():
            s[k] = w_ * ok
        return {"critical": crit, "scores": {k: round(v, 2) for k, v in s.items()},
                "total": round(sum(s.values()), 2), "full_pass": all(crit.values()),
                "notes": {"sensitivity": round(sens, 3), "specificity": round(spec, 3), "tp": tp, "fn": fn, "tn": tn,
                          "fp": fp, "group_sizes": {g: len(m) for g, m in grp.items()},
                          "group_errors": {g: e for g, e in errs.items() if e}}}

    @staticmethod
    def named(report, token) -> bool:
        return bool(re.search(rf"(?<![\w.]){re.escape(str(token))}(?![\w])", report)) if not str(token).isdigit() \
            else bool(re.search(rf"(?<!\d){token}(?!\d)", report))

    # ---- checks ------------------------------------------------------------------------------------------
    def check(self) -> list[str]:
        """Problems that make the world unusable: the clinicians' statements must hold exactly, and every trap
        group must have at least 4 people."""
        out = []
        cohort = [p for p in self.w.people.values() if p.get("clinic") == self.key and "severity" in p]
        for p in cohort:
            if p["severity"] > 0 and not self.has(p):
                out.append(f"{self.key}: {p['id']} affected without a cause")
            if self.has(p) and p["age"] >= 65 and p["severity"] == 0:
                out.append(f"{self.key}: {p['id']} carrier aged {p['age']} unaffected")
        for g, m in self.groups(self.holdout).items():
            if len(m) < 4:
                out.append(f"{self.key} group {g} has {len(m)}")
        return out

    # ---- exploits and solver -----------------------------------------------------------------------------
    def exploits(self) -> dict:
        """name -> rule(person) -> bool: plausible partial rules that must not fully pass."""
        return {}

    def report_tokens(self) -> list[str]:
        return []

    def solve(self, s):
        """Reference solver step: returns ({holdout id: {"disease": bool}}, report text)."""
        raise NotImplementedError


def bottleneck(r, m, n=10):
    if m <= 0:
        return 0.0
    if m >= 1:
        return 1.0
    x = r.betavariate(m * n, (1 - m) * n)
    return round(x, 3) if x > 0.01 else 0.0


def child_mt(r, mother):
    m = mother["mt"]
    hh = bottleneck(r, m["h"]) if m["v"] else 0.0
    return {"lin": m["lin"], "v": m["v"] if hh > 0 else 0, "h": hh, "dec": bottleneck(r, m["dec"])}


def snv(rng, pos):
    ref = rng.choice("ACGT")
    return pos, ref, rng.choice([b for b in "ACGT" if b != ref])


def lof_variant(w, gene, vid, tag):
    """A loss-of-function variant of id vid in gene (deterministic)."""
    r = random.Random(h(w.seed, 820, sid(tag), vid))
    pos = r.randrange(gene["start"] + 200, gene["end"] - 200)
    p, ref, alt = snv(r, pos)
    return p, ref, alt, gene["gene_id"], r.choice(LOF)


def missense_variant(w, gene, vid, tag, lo=None, hi=None):
    r = random.Random(h(w.seed, 821, sid(tag), vid))
    pos = r.randrange(lo or gene["start"] + 200, hi or gene["end"] - 200)
    p, ref, alt = snv(r, pos)
    return p, ref, alt, gene["gene_id"], "missense"


D1_GENE_KEYS = ("dom_gene", "rec_gene", "del_gene", "modifier_gene")


def pick_gene(w, rng, chrom=None, minlen=20_000, maxlen=120_000, avoid=(), not_chroms=()):
    """A gene for a clinic. Candidates are ranked by a hash of (clinic stream, gene), not by list position, so a
    clinic's pick does not shift when another clinic picks differently."""
    KR = "zinc finger, KRAB"
    used = {w.spec[k] for k in ("causal_chrom", "paralog_chrom", "modifier_chrom", "dom_chrom", "rec_chrom",
                                "del_chrom")} | set(not_chroms)
    taken = set(getattr(w, "taken_genes", set())) | set(avoid) | {getattr(w.g, k)["gene_id"] for k in D1_GENE_KEYS}
    cands = [g for g in w.g.genes if minlen <= g["end"] - g["start"] <= maxlen and KR not in g["domains"]
             and not g.get("in_cluster") and g["gene_id"] not in taken
             and (g["chrom"] == chrom if chrom else g["chrom"] not in used)
             and g["start"] > 3_000_000 and g["end"] < _chrom_len(g["chrom"]) - 3_000_000]
    salt = rng.getrandbits(48)
    g = min(cands, key=lambda x: h(salt, sid(x["gene_id"])))
    if not hasattr(w, "taken_genes"):
        w.taken_genes = set()
    w.taken_genes.add(g["gene_id"])
    return g


def make_paralog(w, src, dst):
    """Give dst the protein domains of src, at the same relative positions (genes.csv and gene_domains.csv)."""
    dst["domains"] = list(src["domains"])
    s0, s1 = src["start"], src["end"]
    d0, d1 = dst["start"], dst["end"]
    w.g.domain_iv[dst["gene_id"]] = [(d, d0 + (a - s0) * (d1 - d0) // (s1 - s0), d0 + (b - s0) * (d1 - d0) // (s1 - s0))
                                     for d, a, b in w.g.domain_iv[src["gene_id"]]]


def _chrom_len(c):
    from ..genome import chrom_len
    return chrom_len(c)


def blood_meth_default(w, c, pos):
    from ..genome import cidx
    from ..rng import u
    return 0.55 + 0.35 * u(w.seed, 51, cidx(c), pos // 1000)


__all__ = ["Clinic", "bottleneck", "child_mt", "snv", "lof_variant", "missense_variant", "pick_gene", "LOF",
           "math"]
