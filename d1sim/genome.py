"""The fictional reference genome of a case: chromosomes, the marker grid, genes and tandem repeats."""
from __future__ import annotations

import bisect
import random

from .rng import h, u

CHROM_MB = [248, 242, 198, 190, 181, 171, 159, 145, 138, 134, 135, 133, 114, 107, 102, 90, 83, 80, 59, 64, 47, 51]
CHROMS = [f"chr{i + 1}" for i in range(22)]
GRID = 10_000          # dense marker spacing
FINE = 2_000           # other polymorphic sites
ARRAY_EVERY = 10       # the genome-wide array uses every 10th grid point (about 100 kb)
BASES = "ACGT"
DOMAINS = ["protein kinase", "zinc finger, C2H2", "zinc finger, KRAB", "SET domain", "bromodomain",
           "ion channel", "solute carrier", "GPCR", "immunoglobulin-like", "WD40 repeat", "DEAD-box helicase",
           "E3 ubiquitin ligase", "collagen triple helix", "homeobox", "methyl-CpG binding", "PDZ",
           "EF-hand", "leucine-rich repeat", "ankyrin repeat", "SH3", "fibronectin type III", "RNA recognition motif"]
TISSUES = ["blood", "skin", "muscle", "heart", "liver", "nerve"]


def chrom_len(c: str) -> int:
    return CHROM_MB[CHROMS.index(c)] * 1_000_000


def cidx(c: str) -> int:
    return CHROMS.index(c) + 1


class Genome:
    """Everything here is visible to the agent except the `truth_*` attributes."""

    def __init__(self, seed: int, spec: dict):
        self.seed = seed
        self.spec = spec
        rng = random.Random(seed * 7 + 1)
        self.genes = []          # dicts: gene_id, chrom, start, end, strand, domains
        self.trs = []            # dicts: repeat_id, chrom, start, end, unit_bp, reference_units, family
        self._build_trs(rng)
        self._build_genes(rng)
        self._build_mendelian(rng)
        self.tr_by_id = {t["repeat_id"]: t for t in self.trs}
        self.gene_by_id = {g["gene_id"]: g for g in self.genes}
        self._tr_index = {}
        for t in self.trs:
            self._tr_index.setdefault(t["chrom"], []).append((t["start"], t["end"], t["repeat_id"]))
        for v in self._tr_index.values():
            v.sort()
        self._gene_index = {}
        for g in self.genes:
            self._gene_index.setdefault(g["chrom"], []).append(g)
        for v in self._gene_index.values():
            v.sort(key=lambda g: g["start"])

    # ---- tandem repeats --------------------------------------------------------------------------------
    def _place(self, rng, chrom, lo, hi, length, taken):
        for _ in range(200):
            s = rng.randrange(lo, hi - length)
            if all(s + length + 300_000 < a or s > b + 300_000 for a, b in taken.get(chrom, [])):
                taken.setdefault(chrom, []).append((s, s + length))
                return s
        raise RuntimeError("could not place repeat")

    def _build_trs(self, rng):
        sp = self.spec
        taken: dict = {}
        fam_n = 0
        entries = []
        # causal array near the q-terminal end of its chromosome
        ca = sp["causal_chrom"]
        L = chrom_len(ca)
        ref_units = sp["causal_ref_units"]
        length = ref_units * sp["unit_bp"]
        if rng.random() < 0.5:              # near the end of the chromosome, or anywhere along it
            s = self._place(rng, ca, L - 2_600_000, L - 400_000, length, taken)
        else:
            s = self._place(rng, ca, 5_000_000, L - 5_000_000, length, taken)
        cs = s
        fam_n += 1
        causal_fam = f"RF{fam_n:03d}"
        entries.append(dict(chrom=ca, start=s, end=s + length, unit_bp=sp["unit_bp"], reference_units=ref_units,
                            family=causal_fam, role="causal"))
        # linked decoy: a second polymorphic array 0.4 to 1.5 Mb away, expanded on most disease haplotypes, with
        # its own unit family partner elsewhere
        lunit = rng.randrange(12, 46) * 100
        lref = rng.randrange(10, 24)
        llen = lunit * lref
        d = rng.randrange(400_000, 1_500_000)
        sides = [-1, 1]
        rng.shuffle(sides)
        ls = None
        for sg in sides:
            center = cs + sg * d
            lo, hi = center - 50_000, center + 50_000 + llen
            if lo < 200_000 or hi > L - 200_000:
                continue
            try:
                ls = self._place(rng, ca, lo, hi, llen, taken)
                break
            except RuntimeError:
                continue
        if ls is None:
            raise RuntimeError("could not place linked repeat")
        fam_n += 1
        lfam = f"RF{fam_n:03d}"
        entries.append(dict(chrom=ca, start=ls, end=ls + llen, unit_bp=lunit, reference_units=lref, family=lfam,
                            role="linked"))
        oc = rng.choice([c for c in CHROMS if c != ca])
        Lo = chrom_len(oc)
        ounit = lunit + rng.choice([-2, -1, 1, 2]) * 10
        oref = rng.randrange(8, 30)
        s2 = self._place(rng, oc, 3_000_000, Lo - 3_000_000, oref * ounit, taken)
        entries.append(dict(chrom=oc, start=s2, end=s2 + oref * ounit, unit_bp=ounit, reference_units=oref,
                            family=lfam, role="decoy"))
        # paralog: same unit family, slightly different unit length
        pb = sp["paralog_chrom"]
        Lb = chrom_len(pb)
        pref = sp["paralog_ref_units"]
        punit = sp["unit_bp"] + sp["paralog_unit_delta"]
        if rng.random() < 0.5:
            s = self._place(rng, pb, 200_000, 2_500_000, pref * punit, taken)
        else:
            s = self._place(rng, pb, Lb - 2_500_000, Lb - 200_000, pref * punit, taken)
        entries.append(dict(chrom=pb, start=s, end=s + pref * punit, unit_bp=punit, reference_units=pref,
                            family=causal_fam, role="paralog"))
        # decoys: ~150 polymorphic repeats, some in shared families, several near chromosome ends
        n_decoy = 900
        fam_pairs = 0
        prev_fam = None
        for i in range(n_decoy):
            c = rng.choice(CHROMS)
            Lc = chrom_len(c)
            unit = rng.choice([rng.randrange(300, 1500), rng.randrange(1500, 6000)])
            ru = rng.randrange(5, 41)
            if rng.random() < 0.3:
                lo, hi = (200_000, 3_000_000) if rng.random() < 0.5 else (Lc - 3_000_000, Lc - 200_000)
            else:
                lo, hi = 3_000_000, Lc - 3_000_000
            try:
                s = self._place(rng, c, lo, hi, ru * unit, taken)
            except RuntimeError:
                continue
            if prev_fam is not None and fam_pairs < 110 and rng.random() < 0.6:
                fam = prev_fam
                fam_pairs += 1
                prev_fam = None
            else:
                fam_n += 1
                fam = f"RF{fam_n:03d}"
                prev_fam = fam
            entries.append(dict(chrom=c, start=s, end=s + ru * unit, unit_bp=unit, reference_units=ru, family=fam,
                                role="decoy"))
        # family labels in random order, so the causal family's label says nothing
        fams = sorted({e["family"] for e in entries})
        perm = fams[:]
        random.Random(self.seed * 7 + 99).shuffle(perm)
        relabel = dict(zip(fams, perm))
        for e in entries:
            e["family"] = relabel[e["family"]]
        entries.sort(key=lambda e: (CHROMS.index(e["chrom"]), e["start"]))
        for i, e in enumerate(entries):
            e["repeat_id"] = f"TR{i + 1:03d}"
            self.trs.append(e)
        self.causal_tr = next(t for t in self.trs if t["role"] == "causal")
        self.paralog_tr = next(t for t in self.trs if t["role"] == "paralog")
        self.linked_tr = next(t for t in self.trs if t["role"] == "linked")
        # promoter tag SNVs upstream (lower coordinate) of the causal array
        s = self.causal_tr["start"]
        pos = sorted(rng.sample(range(s - 6000, s - 400), 3))
        self.promoter = []
        for p in pos:
            ref = rng.choice(BASES)
            alt = rng.choice([b for b in BASES if b != ref])
            self.promoter.append({"pos": p, "ref": ref, "alt": alt})

    # ---- genes -----------------------------------------------------------------------------------------
    def _build_genes(self, rng):
        sp = self.spec
        krab_quota = 45
        KRAB = "zinc finger, KRAB"
        mc = sp["modifier_chrom"]
        # zinc-finger gene clusters: one on the modifier chromosome holds the modifier, the others are decoys
        cl_chroms = [mc] + rng.sample([c for c in CHROMS if c != mc], 3)
        clusters = {}
        for c in cl_chroms:
            L = chrom_len(c)
            center = rng.randrange(3_000_000, L - 3_000_000)
            clusters[c] = [center + rng.randrange(-1_000_000, 1_000_000) for _ in range(rng.randrange(10, 15))]
        for c in CHROMS:
            L = chrom_len(c)
            n = int(L / 1_000_000 * 0.6)
            starts = [(rng.randrange(100_000, L - 300_000), False) for _ in range(n)]
            starts += [(x, True) for x in clusters.get(c, [])]
            starts.sort()
            for j, (st, in_cl) in enumerate(starts):
                ln = rng.randrange(8_000, 120_000) if not in_cl else rng.randrange(15_000, 70_000)
                doms = rng.sample(DOMAINS, rng.choice([1, 1, 2]))
                if in_cl:
                    doms = [KRAB] if rng.random() < 0.8 else [KRAB, "zinc finger, C2H2"]
                gene = dict(gene_id=f"G{cidx(c):02d}-{j + 1:04d}", chrom=c, start=st, end=st + ln,
                            strand=rng.choice("+-"), domains=doms)
                if in_cl:
                    gene["in_cluster"] = True      # paralogous cluster: the exome cannot capture it (version 5)
                if in_cl and c == mc:
                    gene["_cluster"] = True
                self.genes.append(gene)
        cands = [g for g in self.genes if g.get("_cluster")]
        self.modifier_gene = rng.choice(cands)
        self.modifier_gene["domains"] = [KRAB]
        n_krab = sum(KRAB in g["domains"] for g in self.genes)
        others = [g for g in self.genes if KRAB not in g["domains"]]
        rng.shuffle(others)
        for g in others[: max(0, krab_quota + 40 - n_krab)]:
            g["domains"] = [KRAB]
        # a decoy gene right next to the causal array
        ct = self.causal_tr
        near = [g for g in self.genes if g["chrom"] == ct["chrom"] and abs(g["start"] - ct["end"]) < 400_000]
        if not near:
            j = len([g for g in self.genes if g["chrom"] == ct["chrom"]]) + 1
            self.genes.append(dict(gene_id=f"G{cidx(ct['chrom']):02d}-{j:04d}", chrom=ct["chrom"],
                                   start=ct["end"] + 40_000, end=ct["end"] + 95_000, strand="+",
                                   domains=["homeobox"]))

    # ---- the three single-gene causes (version 4) -----------------------------------------------------
    def _build_mendelian(self, rng):
        sp = self.spec
        KR = "zinc finger, KRAB"
        used = {id(self.modifier_gene)}

        def pick(chrom, minlen, maxlen):
            cands = [g for g in self.genes if g["chrom"] == chrom and minlen <= g["end"] - g["start"] <= maxlen
                     and KR not in g["domains"] and id(g) not in used
                     and not any(t["chrom"] == chrom and abs(t["start"] - g["start"]) < 3_000_000 for t in self.trs
                                 if t["role"] in ("causal", "linked"))]
            g = rng.choice(cands)
            used.add(id(g))
            return g

        # dominant: missense variants in one domain of this gene cause D1; other variants in it do not
        self.dom_gene = pick(sp["dom_chrom"], 60_000, 120_000)
        self.dom_gene["domains"] = rng.sample([d for d in DOMAINS if d != KR], 3)
        # recessive: two loss-of-function alleles cause D1
        self.rec_gene = pick(sp["rec_chrom"], 30_000, 120_000)
        # deletion: a heterozygous deletion over this gene causes D1; a common deletion nearby is harmless
        self.del_gene = pick(sp["del_chrom"], 20_000, 90_000)
        # protein-domain intervals for every gene (visible); the dominant gene's three domains do not overlap
        self.domain_iv = {}
        for g in self.genes:
            span = g["end"] - g["start"]
            ivs = []
            if g is self.dom_gene:
                for i, d in enumerate(g["domains"]):
                    lo = g["start"] + i * span // 3
                    ln = int(span * rng.uniform(0.05, 0.09))
                    st = lo + rng.randrange(span // 30, span // 3 - ln - span // 30)
                    ivs.append((d, st, st + ln))
            else:
                for d in g["domains"]:
                    ln = int(span * rng.uniform(0.04, 0.12))
                    st = g["start"] + rng.randrange(0, span - ln)
                    ivs.append((d, st, st + ln))
            self.domain_iv[g["gene_id"]] = ivs
        self.hotspot = rng.choice(self.domain_iv[self.dom_gene["gene_id"]])
        dg = self.del_gene
        ps, pe = dg["start"] - rng.randrange(30_000, 250_000), dg["end"] + rng.randrange(30_000, 250_000)
        gap, ln = rng.randrange(150_000, 600_000), rng.randrange(80_000, 300_000)
        if rng.random() < 0.5:
            bs, be = ps - gap - ln, ps - gap
        else:
            bs, be = pe + gap, pe + gap + ln
        self.deletions = {1: (dg["chrom"], ps, pe), 2: (dg["chrom"], bs, be)}

    def deleted(self, kind: int, c: str, pos: int) -> bool:
        if not kind:
            return False
        dc, ds, de = self.deletions[kind]
        return c == dc and ds <= pos < de

    # ---- lookups ---------------------------------------------------------------------------------------
    def grid_n(self, c: str) -> int:
        return chrom_len(c) // GRID

    def grid_pos(self, c: str, k: int) -> int:
        return k * GRID + 2000 + h(self.seed, 3, cidx(c), k) % 6000

    def grid_freq(self, c: str, k: int) -> float:
        return 0.15 + 0.35 * u(self.seed, 4, cidx(c), k)

    def grid_bases(self, c: str, k: int) -> tuple[str, str]:
        x = h(self.seed, 5, cidx(c), k)
        ref = BASES[x % 4]
        alt = BASES[(x % 4 + 1 + (x >> 8) % 3) % 4]
        return ref, alt

    # fine polymorphic sites every ~2 kb: seen by sequencing and single molecules, not by the SNP assays
    def fine_pos(self, c: str, k: int) -> int:
        return k * FINE + 300 + h(self.seed, 6, cidx(c), k) % 1400

    def fine_freq(self, c: str, k: int) -> float:
        return 0.05 + 0.45 * u(self.seed, 7, cidx(c), k)

    def fine_bases(self, c: str, k: int) -> tuple[str, str]:
        x = h(self.seed, 8, cidx(c), k)
        return BASES[x % 4], BASES[(x % 4 + 1 + (x >> 8) % 3) % 4]

    def fine_range(self, c: str, start: int, end: int) -> range:
        return range(max(0, start // FINE - 1), end // FINE + 1)

    def grid_range(self, c: str, start: int, end: int) -> range:
        return range(max(0, start // GRID - 1), min(self.grid_n(c), end // GRID + 1))

    def tr_at(self, c: str, pos: int):
        for a, b, rid in self._tr_index.get(c, []):
            if a <= pos < b:
                return rid
        return None

    def trs_in(self, c: str, start: int, end: int):
        return [self.tr_by_id[rid] for a, b, rid in self._tr_index.get(c, []) if a < end and b > start]

    def genes_in(self, c: str, start: int, end: int):
        return [g for g in self._gene_index.get(c, []) if g["start"] < end and g["end"] > start]

    def gene_at(self, c: str, pos: int):
        for g in self._gene_index.get(c, []):
            if g["start"] <= pos < g["end"]:
                return g
        return None

    def array_markers(self):
        for c in CHROMS:
            for k in range(0, self.grid_n(c), ARRAY_EVERY):
                yield c, k
