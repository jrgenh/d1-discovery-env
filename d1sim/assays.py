"""The six laboratory assays. Each returns the text of the files it writes (name -> CSV text).

Noise is keyed by (seed, person, assay, window), so ordering the same thing twice gives the same result.
"""
from __future__ import annotations

import math
import random

from .genome import CHROMS, GRID, TISSUES, chrom_len, cidx
from .rng import h, normal, sid, u
from .world import (World, dom_variant, domb_variant, fine_allele, founder_at, gene_variants, grid_allele,
                    modifier_variant, rec_variant, tr_units)

COSTS = {"SNP_ARRAY": 1, "EXOME": 10, "DENSE": 1, "SEQ": 2, "LONG_READ": 3, "METHYL": 2, "RNA": 4, "MT_SEQ": 3}
CODING = {"missense", "synonymous", "stop_gained", "frameshift", "splice_donor"}
WINDOW = {"DENSE": 5_000_000, "SEQ": 250_000, "LONG_READ": 300_000, "METHYL": 60_000, "RNA": 500_000}


def _clinics_on(w, hap):
    """The other clinics whose loci this haplotype carries."""
    L = hap["loci"]
    return [cl for cl in getattr(w, "clinics", {}).values() if any(L.get(k) for k in cl.LOCI)]


def hap_del(w, hap, c, pos) -> bool:
    """Is reference position pos missing from this haplotype (a D1 deletion or another clinic's deletion)?"""
    if w.g.deleted(hap["loci"]["DEL"], c, pos):
        return True
    return any(cl.deleted(hap, c, pos) for cl in _clinics_on(w, hap))


def hap_gain(w, hap, c, pos) -> int:
    """Extra copies of reference position pos that this haplotype carries elsewhere (a translocated segment)."""
    return sum(cl.gained(hap, c, pos) for cl in _clinics_on(w, hap))


def _vaf(r, depth, f):
    """Share of reads carrying the alternative allele."""
    if f >= 0.999:
        return 1.0 - abs(0.003 * r.gauss(0, 1))
    return sum(1 for _ in range(depth) if r.random() < f) / depth


def _rng(w: World, *key) -> random.Random:
    return random.Random(h(w.seed, *[k if isinstance(k, int) else sid(str(k)) for k in key]))


def _geno_call(w, p, c, k, r):
    g = w.g
    pos = g.grid_pos(c, k)
    if g.tr_at(c, pos):
        return pos, "NA"
    if r.random() < 0.01:
        return pos, "NA"
    present = [hp for hp in p["haps"] if not hap_del(w, hp, c, pos)]
    if not present:
        return pos, "NA"
    # a deletion leaves one copy: the array calls it as if both copies carried that allele
    gt = sum(grid_allele(w, hp, c, k) for hp in present) * (2 // len(present))
    if r.random() < 0.002:
        gt = (gt + r.choice([1, 2])) % 3
    return pos, str(gt)


def snp_array(w: World, p: dict) -> dict:
    r = _rng(w, "snp", p["id"])
    lines = ["marker_id,chrom,pos,genotype"]
    for c, k in w.g.array_markers():
        pos, gt = _geno_call(w, p, c, k, r)
        lines.append(f"m{cidx(c):02d}_{k:05d},{c},{pos},{gt}")
    return {"snp_array.csv": "\n".join(lines) + "\n"}


def dense(w: World, p: dict, c: str, start: int, end: int) -> dict:
    r = _rng(w, "dense", p["id"], c, start, end)
    lines = ["marker_id,chrom,pos,ref,alt,genotype"]
    for k in w.g.grid_range(c, start, end):
        pos = w.g.grid_pos(c, k)
        if not start <= pos < end:
            continue
        ref, alt = w.g.grid_bases(c, k)
        _, gt = _geno_call(w, p, c, k, r)
        lines.append(f"m{cidx(c):02d}_{k:05d},{c},{pos},{ref},{alt},{gt}")
    return {f"dense_{c}_{start}_{end}.csv": "\n".join(lines) + "\n"}


# ---- short-read sequencing ------------------------------------------------------------------------------

def _hap_variants(w: World, hap: dict, c: str, start: int, end: int):
    g = w.g
    out = {}
    for k in g.grid_range(c, start, end):
        pos = g.grid_pos(c, k)
        if start <= pos < end and not g.tr_at(c, pos) and grid_allele(w, hap, c, k):
            ref, alt = g.grid_bases(c, k)
            gene = g.gene_at(c, pos)
            out[pos] = (ref, alt, gene["gene_id"] if gene else "", "intronic" if gene else "intergenic")
    for k in g.fine_range(c, start, end):
        pos = g.fine_pos(c, k)
        if start <= pos < end and not g.tr_at(c, pos) and fine_allele(w, hap, c, k):
            ref, alt = g.fine_bases(c, k)
            gene = g.gene_at(c, pos)
            out[pos] = (ref, alt, gene["gene_id"] if gene else "", "intronic" if gene else "intergenic")
    for gene in g.genes_in(c, start, end):
        fid = founder_at(hap, c, gene["start"])
        for pos, ref, alt, cons in gene_variants(w, fid, gene):
            if start <= pos < end:
                out[pos] = (ref, alt, gene["gene_id"], cons)
        if gene is g.modifier_gene and hap["loci"]["MOD"]:
            pos, ref, alt, cons = modifier_variant(w, hap["loci"]["MOD"])
            if start <= pos < end:
                out[pos] = (ref, alt, gene["gene_id"], cons)
        extra = []
        if gene is g.dom_gene:
            if hap["loci"]["DOM"]:
                extra.append(dom_variant(w, hap["loci"]["DOM"]))
            if hap["loci"]["DOMB"]:
                extra.append(domb_variant(w, hap["loci"]["DOMB"]))
        if gene is g.rec_gene and hap["loci"]["REC"]:
            extra.append(rec_variant(w, hap["loci"]["REC"]))
        for pos, ref, alt, cons in extra:
            if start <= pos < end:
                out[pos] = (ref, alt, gene["gene_id"], cons)
    ct = g.causal_tr
    if c == ct["chrom"] and hap["loci"]["ARR"][1]:
        for t in g.promoter:
            if start <= t["pos"] < end:
                out[t["pos"]] = (t["ref"], t["alt"], "", "intergenic")
    for cl in _clinics_on(w, hap):
        for pos, ref, alt, gid, cons in cl.hap_variants(hap, c, start, end):
            out[pos] = (ref, alt, gid, cons)
    if hap["loci"]["DEL"] or _clinics_on(w, hap):
        out = {pos: v for pos, v in out.items() if not hap_del(w, hap, c, pos)}
    return out


def seq(w: World, p: dict, c: str, start: int, end: int) -> dict:
    r = _rng(w, "seq", p["id"], c, start, end)
    rmix = _rng(w, "seq_mix", p["id"], c, start, end)
    g = w.g
    a = _hap_variants(w, p["haps"][0], c, start, end)
    b = _hap_variants(w, p["haps"][1], c, start, end)
    dels = p["haps"]
    lines = ["chrom,pos,ref,alt,genotype,gene,consequence,depth,alt_fraction"]
    mosaic = {}
    mixed = {}
    for cl in getattr(w, "clinics", {}).values():
        for pos, ref, alt, gid, cons, f in cl.mosaic_variants(p, c, start, end):
            mosaic[pos] = ((ref, alt, gid, cons), f)
        ov = cl.short_reads(p, c, start, end)
        if ov is not None:
            lo_, hi_, rows_ = ov            # reads in [lo_, hi_) cannot be placed uniquely: the clinic says what is seen
            a = {k: v for k, v in a.items() if not lo_ <= k < hi_}
            b = {k: v for k, v in b.items() if not lo_ <= k < hi_}
            for pos, ref, alt, gid, cons, f in rows_:
                mixed[pos] = ((ref, alt, gid, cons), f)
    for pos in sorted(set(a) | set(b) | set(mosaic) | set(mixed)):
        va, vb = a.get(pos), b.get(pos)
        f = 0.5
        if pos in mixed:
            v, f = mixed[pos]
            gt = "hom" if f > 0.85 else "het"
        elif va and vb and va[1] != vb[1]:
            v, gt = va, "het"          # two different alts at one site: report the first, rare
        elif va and vb:
            v, gt, f = va, "hom", 1.0
        elif va or vb:
            v = va or vb
            other = dels[1] if va else dels[0]
            gt = "het"
            if hap_del(w, other, c, pos):
                gt, f = "hom", 1.0     # the only copy left carries it
        else:
            v, f = mosaic[pos]
            gt = "het"
        rr = rmix if pos in mixed else r       # mixed sites draw from their own stream (others stay as they were)
        if rr.random() < 0.01:
            continue
        depth = max(40, int(100 + 15 * rr.gauss(0, 1)))      # targeted sequencing is deep
        lines.append(f"{c},{pos},{v[0]},{v[1]},{gt},{v[2]},{v[3]},{depth},{_vaf(rr, depth, f):.2f}")
    # depth in 1 kb bins; reads from repeat units of the same family pile up on every family member
    fams = {}
    for t in g.trs:
        fams.setdefault(t["family"], []).append(t)
    dl = ["chrom,bin_start,bin_end,relative_depth"]
    for b0 in range(start - start % 1000, end, 1000):
        tr = g.tr_at(c, b0 + 500)
        if tr:
            t = g.tr_by_id[tr]
            fam = fams[t["family"]]
            obs = sum(tr_units(w, hp, x) * x["unit_bp"] for x in fam for hp in p["haps"]
                      if not hap_del(w, hp, x["chrom"], x["start"]))
            ref = sum(2 * x["reference_units"] * x["unit_bp"] for x in fam)
            val = obs / ref
        else:
            val = sum((not hap_del(w, d, c, b0 + 500)) + hap_gain(w, d, c, b0 + 500) for d in dels) / 2
        dl.append(f"{c},{b0},{b0 + 1000},{max(0.0, val * (1 + 0.06 * r.gauss(0, 1))):.3f}")
    return {f"seq_variants_{c}_{start}_{end}.csv": "\n".join(lines) + "\n",
            f"seq_depth_{c}_{start}_{end}.csv": "\n".join(dl) + "\n"}


# ---- single molecules -----------------------------------------------------------------------------------

def _blocks(w: World, hap: dict, c: str, lo: int, hi: int):
    """Physical layout of a haplotype between reference lo and hi: (ref_start, ref_end, phys_start, phys_end, tr, units)."""
    out = []
    ref, phys = lo, 0
    for t in sorted(w.g.trs_in(c, lo, hi), key=lambda t: t["start"]):
        if t["start"] < lo or t["end"] > hi:
            continue
        out.append((ref, t["start"], phys, phys + t["start"] - ref, None, 0))
        phys += t["start"] - ref
        n = tr_units(w, hap, t)
        out.append((t["start"], t["end"], phys, phys + n * t["unit_bp"], t, n))
        phys += n * t["unit_bp"]
        ref = t["end"]
    out.append((ref, hi, phys, phys + hi - ref, None, 0))
    return out


def _clip(mol, clip):
    """The parts of a molecule on either side of each deletion in clip (each still aligns to the reference)."""
    pieces = [mol]
    for sv in clip:
        nxt = []
        for m in pieces:
            if not _touches(m, sv["a"], sv["b"]):
                nxt.append(m)
                continue
            pa, pb = _ref_to_phys(m[2], sv["a"]), _ref_to_phys(m[2], sv["b"])
            if pa is None or pb is None:
                continue
            for x0, x1 in ((m[0], min(m[1], pa)), (max(m[0], pb), m[1])):
                if x1 - x0 >= 2_000:
                    nxt.append((x0, x1, m[2]))
        pieces = nxt
    return pieces


def _ref_to_phys(blocks, x):
    for rs, re_, ps, pe, t, n in blocks:
        if rs <= x <= re_:
            return ps + (x - rs) if t is None else ps
    return None


def _phys_to_ref(b, x):
    return b[0] + (x - b[2])


def _molecules(w, p, hidx, c, lo, hi, r, median, cover):
    hap = p["haps"][hidx]
    blocks = _blocks(w, hap, c, lo, hi)
    total = blocks[-1][3]
    n = int(cover * total / median * r.uniform(0.8, 1.2))
    mols = []
    for _ in range(n):
        ln = int(min(450_000, max(4_000, median * math.exp(0.7 * r.gauss(0, 1)))))
        a = r.randrange(-ln, total)
        mols.append((max(0, a), min(total, a + ln), blocks))
    return mols


def _describe(w, p, hidx, c, mol, r, with_meth):
    a, b, blocks = mol
    hap = p["haps"][hidx]
    g = w.g
    pieces, alleles, reps, meth = [], [], [], []
    ref_start = ref_end = None
    for bl in blocks:
        rs, re_, ps, pe, t, n = bl
        if pe <= a or ps >= b:
            continue
        if t is None:
            x0, x1 = max(a, ps), min(b, pe)
            r0, r1 = _phys_to_ref(bl, x0), _phys_to_ref(bl, x1)
            if ref_start is None:
                ref_start = r0
            ref_end = r1
            for k in g.grid_range(c, r0, r1):
                pos = g.grid_pos(c, k)
                if r0 <= pos < r1:
                    rb, ab = g.grid_bases(c, k)
                    al = grid_allele(w, hap, c, k)
                    if r.random() < 0.01:
                        al = 1 - al
                    alleles.append((pos, (rb, ab)[al]))
            for k in g.fine_range(c, r0, r1):
                pos = g.fine_pos(c, k)
                if r0 <= pos < r1:
                    rb, ab = g.fine_bases(c, k)
                    al = fine_allele(w, hap, c, k)
                    if r.random() < 0.01:
                        al = 1 - al
                    alleles.append((pos, (rb, ab)[al]))
            for cl in getattr(w, "clinics", {}).values():
                extra = cl.long_alleles(hap, c, r0, r1)
                if extra:
                    have = {x[0] for x in extra}
                    alleles = [x for x in alleles if x[0] not in have]
                    for pos, base in extra:
                        if r.random() < 0.01:
                            base = "ACGT"[("ACGT".index(base) + 1) % 4] if len(base) == 1 else base
                        alleles.append((pos, base))
            if c == g.causal_tr["chrom"]:
                for tg in g.promoter:
                    if r0 <= tg["pos"] < r1:
                        alleles.append((tg["pos"], tg["alt"] if hap["loci"]["ARR"][1] else tg["ref"]))
            if with_meth:
                for kb in range(r0 // 1000, r1 // 1000):
                    lvl = _meth_level(w, p, hidx, c, kb * 1000)
                    meth.append(f"{kb * 1000}:{_binom(r, 20, lvl):.2f}")
        else:
            x0, x1 = max(a, ps), min(b, pe)
            seen = int(round((x1 - x0) / t["unit_bp"]))
            if r.random() < 0.05:
                seen = max(0, seen + r.choice([-1, 1]))
            # what an aligner reports: the reference interval of the repeat the molecule runs into, and how many
            # bases of repeat-like sequence it holds there (whole units, plus sizing noise)
            obs = max(0, seen * t["unit_bp"] + int(r.gauss(0, 0.1 * t["unit_bp"])))
            left, right = a <= ps, b >= pe
            iv = f"{t['start']}-{t['end']}"
            if left and right:
                rec = f"{iv}:spanned:{obs}"
            elif left:
                rec = f"{iv}:enters_from_left:>={obs}"
            elif right:
                rec = f"{iv}:enters_from_right:>={obs}"
            else:
                rec = None
            if rec:
                if with_meth:
                    rec += f":meth={_binom(r, 60, _tr_meth(w, p, hidx, t)):.2f}"
                reps.append(rec)
            else:
                return ("internal", t, seen)
            if ref_start is None:
                ref_start = rs
            ref_end = re_
    return (ref_start, ref_end, reps, alleles, meth)


def _touches(mol, start, end):
    a, b, blocks = mol
    for rs, re_, ps, pe, t, n in blocks:
        if pe <= a or ps >= b:
            continue
        if t is None:
            r0, r1 = rs + max(a, ps) - ps, rs + min(b, pe) - ps
        else:
            r0, r1 = rs, re_
        if r0 < end and r1 > start:
            return True
    return False


def _binom(r, n, p):
    return sum(r.random() < p for _ in range(n)) / n


def _tr_meth(w, p, hidx, t):
    if t["role"] == "causal":
        # samples are blood: the imprint is intact there even in modifier carriers, whose maternal copy loses
        # methylation only in the disease tissue
        return 0.11 if hidx == 0 else 0.86
    if t["role"] == "paralog":
        return 0.82
    return 0.70


def _meth_level(w, p, hidx, c, pos):
    for cl in getattr(w, "clinics", {}).values():
        v = cl.meth(p, hidx, c, pos)
        if v is not None:
            return v
    ct = w.g.causal_tr
    if c == ct["chrom"] and ct["start"] - 8000 <= pos < ct["start"]:
        return _tr_meth(w, p, hidx, ct)
    return 0.55 + 0.35 * u(w.seed, 51, cidx(c), pos // 1000)


def _reads(w, p, c, start, end, assay, median, cover, with_meth):
    r = _rng(w, assay, p["id"], c, start, end)
    lo, hi = max(0, start - 500_000), min(chrom_len(c), end + 500_000)
    rows, internal = [], []
    junctions = []
    for hidx in (0, 1):
        dk = p["haps"][hidx]["loci"]["DEL"]
        dc, ds, de = w.g.deletions[dk] if dk else (None, 0, 0)
        svs = [sv for cl in _clinics_on(w, p["haps"][hidx]) for sv in cl.svs_on(p["haps"][hidx], c)]
        for sv in svs:
            a_, b_ = sv["a"], sv["b"]
            if sv["type"] == "del":
                jn = [(a_, f"{c}:{a_ - 1}+|{c}:{b_}+")]
            elif sv["type"] == "tra":
                jn = [(a_, sv["text"])]
            else:
                jn = [(a_, f"{c}:{a_ - 1}+|{c}:{b_ - 1}-"), (b_, f"{c}:{a_}-|{c}:{b_}+")]
            for bp, txt in jn:
                if start <= bp < end:
                    for _ in range(int(cover * r.uniform(0.35, 0.65))):
                        l1 = int(min(200_000, max(2_000, median * 0.5 * math.exp(0.6 * r.gauss(0, 1)))))
                        junctions.append((bp - l1, bp, txt))
        clip = [sv for sv in svs if sv["type"] == "del" and sv.get("clip")]
        for mol0 in _molecules(w, p, hidx, c, lo, hi, r, median, cover):
            for mol in _clip(mol0, clip):
                if not _touches(mol, start, end):
                    continue
                if dc == c and _touches(mol, ds, de):
                    continue          # this copy is deleted there
                if any(_touches(mol, sv["a"] - 1, sv["a"] + 1) if sv["type"] == "tra" else
                       (_touches(mol, sv["a"], sv["b"]) and not sv.get("clip")) if sv["type"] == "del" else
                       (_touches(mol, sv["a"] - 1, sv["a"] + 1) or _touches(mol, sv["b"] - 1, sv["b"] + 1))
                       for sv in svs):
                    continue          # these molecules carry a junction instead (below)
                d = _describe(w, p, hidx, c, mol, r, with_meth)
                if d[0] == "internal":
                    t = d[1]
                    if t["start"] < end and t["end"] > start:
                        internal.append((t, d[2], hidx))
                    continue
                rs, re_, reps, alleles, meth = d
                if rs is None or re_ <= start or rs >= end:
                    continue
                alleles = [f"{p_}{b_}" for p_, b_ in sorted(alleles)]
                rows.append((rs, re_, reps, alleles, meth))
    # internal fragments of every array in the same unit family also land on a requested array
    g = w.g
    for t in g.trs_in(c, start, end):
        for o in g.trs:
            if o is t or o["family"] != t["family"]:
                continue
            for hidx in (0, 1):
                for mol in _molecules(w, p, hidx, o["chrom"], o["start"] - 1000, o["end"] + 1000, r, median,
                                      cover):
                    d = _describe(w, p, hidx, o["chrom"], mol, r, with_meth)
                    if d[0] == "internal":
                        internal.append((o, d[2], hidx))
    r.shuffle(rows)
    r.shuffle(internal)
    head = "read_id,ref_start,ref_end,repeats,flank_alleles" + (",methylation" if with_meth else "") + ",junction"
    lines = [head]
    pre = "L" if assay == "LONG_READ" else "M"
    i = 0
    for rs, re_, reps, alleles, meth in rows:
        i += 1
        line = f"{pre}{i:05d},{rs},{re_},{';'.join(reps)},{';'.join(alleles)}"
        if with_meth:
            line += "," + ";".join(meth)
        lines.append(line + ",")
    for t, seen, hidx in internal:
        i += 1
        obs = max(0, seen * t["unit_bp"] + int(r.gauss(0, 0.1 * t["unit_bp"])))
        rec = f"unplaced:{t['family']}:>={obs}"
        if with_meth:
            rec += f":meth={_binom(r, 60, _tr_meth(w, p, hidx, t)):.2f}"
        line = f"{pre}{i:05d},,,{rec},"
        if with_meth:
            line += ","
        lines.append(line + ",")
    r.shuffle(junctions)
    for rs, re_, txt in junctions:
        i += 1
        lines.append(f"{pre}{i:05d},{max(0, rs)},{re_},,{',' if with_meth else ''},{txt}")
    return "\n".join(lines) + "\n"


def long_read(w: World, p: dict, c: str, start: int, end: int) -> dict:
    return {f"long_reads_{c}_{start}_{end}.csv": _reads(w, p, c, start, end, "LONG_READ", 80_000, 12, False)}


def methyl(w: World, p: dict, c: str, start: int, end: int) -> dict:
    return {f"methyl_{c}_{start}_{end}.csv": _reads(w, p, c, start, end, "METHYL", 18_000, 10, True)}


# ---- RNA -------------------------------------------------------------------------------------------------

def exons(w, gene):
    """A gene's exons (fixed per gene): [(start, end)], first at the gene start, last at its end."""
    rr = random.Random(h(w.seed, 63, sid(gene["gene_id"])))
    n = 4 + rr.randrange(10)
    s0, s1 = gene["start"], gene["end"]
    span = s1 - s0
    pool = range(s0 + 2_000, max(s0 + 2_001, s1 - 2_000), 97)
    cuts = sorted(rr.sample(pool, min(n - 2, len(pool))))
    out = [(s0, s0 + rr.randrange(90, 260))]
    for x in cuts:
        if x - out[-1][1] < 600:
            continue
        out.append((x, x + rr.randrange(70, 240)))
    if s1 - 300 - out[-1][1] < 600:
        out.pop()
    out.append((s1 - rr.randrange(150, 300), s1))
    return out


def _pois(r, lam):
    if lam <= 0:
        return 0
    if lam < 30:
        L, k, pr = math.exp(-lam), 0, 1.0
        while True:
            pr *= r.random()
            if pr < L:
                return k
            k += 1
    return max(0, int(round(lam + math.sqrt(lam) * r.gauss(0, 1))))


def rna(w: World, p: dict, c: str, start: int, end: int, tissue: str) -> dict:
    r = _rng(w, "rna", p["id"], c, start, end, tissue)
    r2 = _rng(w, "rna_jx", p["id"], c, start, end, tissue)        # junctions and allele counts: own stream
    g = w.g
    ti = TISSUES.index(tissue)
    lines = ["feature,type,chrom,start,end,tpm"]
    jl = ["gene_id,chrom,intron_start,intron_end,reads"]
    al = ["gene_id,chrom,pos,ref,alt,ref_reads,alt_reads"]
    for gene in g.genes_in(c, start, end):
        gi = sid(gene["gene_id"])
        if u(w.seed, 61, gi, ti) < 0.35:
            base = 0.0
        else:
            base = math.exp(2 + 1.5 * normal(w.seed, 62, gi, ti))
        for cl in w.clinics.values():
            v = cl.rna_base(p, gene, tissue)
            if v is not None:
                base = v
        ex = exons(w, gene)
        model = None
        for cl in w.clinics.values():
            model = cl.rna_gene(p, gene, tissue, ex)
            if model is not None:
                base = max(base, model.get("base", 0.0))
                break
        ae = [0.0 if hap_del(w, hp, c, (gene["start"] + gene["end"]) // 2) else 1.0 for hp in p["haps"]]
        if model is None:
            expr = sum(ae) / 2
            juncs = {(ex[i][1], ex[i + 1][0]): expr for i in range(len(ex) - 1)}
            rr = random.Random(h(w.seed, 64, gi))
            if len(ex) >= 4 and rr.random() < 0.35:      # a minor isoform skipping one exon, in everyone
                k = 1 + rr.randrange(len(ex) - 2)
                q = rr.uniform(0.01, 0.04)
                juncs[(ex[k - 1][1], ex[k][0])] *= 1 - q
                juncs[(ex[k][1], ex[k + 1][0])] *= 1 - q
                juncs[(ex[k - 1][1], ex[k + 1][0])] = expr * q
        else:
            expr, juncs, ae = model["expr"], model["junctions"], model["allele"]
        f_ = 1.0 if model is None else expr        # as before for every gene without a clinic model
        tpm = base * f_ * math.exp(0.25 * r.gauss(0, 1)) if base * f_ else abs(0.05 * r.gauss(0, 1))
        lines.append(f"{gene['gene_id']},gene,{c},{gene['start']},{gene['end']},{tpm:.2f}")
        if base < 0.5:
            continue
        for (js, je), wt in sorted(juncs.items()):
            n = _pois(r2, 0.8 * base * wt)
            if n:
                jl.append(f"{gene['gene_id']},{c},{js},{je},{n}")
        tot_e = sum(ae)
        if tot_e <= 0:
            continue
        s0, s1 = max(start, gene["start"]), min(end, gene["end"])
        sites = {}
        for k in g.grid_range(c, s0, s1):
            pos = g.grid_pos(c, k)
            if s0 <= pos < s1 and not g.tr_at(c, pos):
                sites[pos] = (g.grid_bases(c, k), [grid_allele(w, hp, c, k) for hp in p["haps"]])
        for k in g.fine_range(c, s0, s1):
            pos = g.fine_pos(c, k)
            if s0 <= pos < s1 and not g.tr_at(c, pos):
                sites[pos] = (g.fine_bases(c, k), [fine_allele(w, hp, c, k) for hp in p["haps"]])
        for pos in sorted(sites):
            (ref, alt), al_ = sites[pos]
            if al_[0] == al_[1]:
                continue                      # allele counts are reported at heterozygous sites only
            f = sum(e for e, x in zip(ae, al_) if x) / tot_e
            n = min(400, _pois(r2, 0.5 * base * tot_e / 2 * math.exp(0.2 * r2.gauss(0, 1))))
            if n < 1:
                continue
            k_alt = sum(r2.random() < f for _ in range(n))
            al.append(f"{gene['gene_id']},{c},{pos},{ref},{alt},{n - k_alt},{k_alt}")
    ct = g.causal_tr
    if c == ct["chrom"] and ct["start"] < end and ct["end"] > start:
        if tissue == w.spec["tissue"]:
            dose = 0.0
            for i in w.expressed(p):
                units, strong = p["haps"][i]["loci"]["ARR"]
                dose += units * (1.0 if strong else 0.08)
            tpm = 1.5 * dose * math.exp(0.15 * r.gauss(0, 1))
        else:
            tpm = abs(0.1 * r.gauss(0, 1))
        if tpm > 0.5:
            lines.append(f"unannotated_{c}_{ct['start']},repeat_transcript,{c},{ct['start']},{ct['end']},{tpm:.2f}")
    lt = g.linked_tr
    if c == lt["chrom"] and lt["start"] < end and lt["end"] > start:
        # the linked decoy is transcribed too, from both copies, in its own tissue, in proportion to its length
        if tissue == w.spec["linked_tissue"]:
            tpm = 0.9 * sum(hp["loci"]["LNK"] for hp in p["haps"]) * math.exp(0.15 * r.gauss(0, 1))
        else:
            tpm = abs(0.1 * r.gauss(0, 1))
        if tpm > 0.5:
            lines.append(f"unannotated_{c}_{lt['start']},repeat_transcript,{c},{lt['start']},{lt['end']},{tpm:.2f}")
    return {f"rna_{tissue}_{c}_{start}_{end}.csv": "\n".join(lines) + "\n",
            f"rna_junctions_{tissue}_{c}_{start}_{end}.csv": "\n".join(jl) + "\n",
            f"rna_alleles_{tissue}_{c}_{start}_{end}.csv": "\n".join(al) + "\n"}


def _gene_coding(w: World, hap: dict, gene: dict) -> dict:
    """Coding variants one haplotype carries in one gene: {pos: (ref, alt, consequence)}."""
    g = w.g
    out = {}
    fid = founder_at(hap, gene["chrom"], gene["start"])
    for pos, ref, alt, cons in gene_variants(w, fid, gene):
        out[pos] = (ref, alt, cons)
    L = hap["loci"]
    extra = []
    if gene is g.modifier_gene and L["MOD"]:
        extra.append(modifier_variant(w, L["MOD"]))
    if gene is g.dom_gene:
        if L["DOM"]:
            extra.append(dom_variant(w, L["DOM"]))
        if L["DOMB"]:
            extra.append(domb_variant(w, L["DOMB"]))
    if gene is g.rec_gene and L["REC"]:
        extra.append(rec_variant(w, L["REC"]))
    for pos, ref, alt, cons in extra:
        out[pos] = (ref, alt, cons)
    for cl in _clinics_on(w, hap):
        for pos, ref, alt, gid, cons in cl.hap_variants(hap, gene["chrom"], gene["start"], gene["end"]):
            if gid == gene["gene_id"]:
                out[pos] = (ref, alt, cons)
    return {pos: v for pos, v in out.items() if v[2] in CODING and not hap_del(w, hap, gene["chrom"], pos)}


def exome(w: World, p: dict) -> dict:
    r = _rng(w, "exome", p["id"])
    rmix = _rng(w, "exome_mix", p["id"])
    g = w.g
    dels = p["haps"]
    vl = ["gene_id,chrom,pos,ref,alt,genotype,consequence,depth,alt_fraction"]
    dl = ["gene_id,chrom,start,end,relative_depth"]
    mosaic = {}
    if p.get("mosaic"):
        for cl in w.clinics.values():
            for gg in g.genes:
                for pos, ref, alt, gid, cons, f in cl.mosaic_variants(p, gg["chrom"], gg["start"], gg["end"]):
                    if gid == gg["gene_id"]:
                        mosaic.setdefault(gid, {})[pos] = ((ref, alt, cons), f)
    for gene in sorted(g.genes, key=lambda x: (cidx(x["chrom"]), x["start"])):
        c = gene["chrom"]
        if gene.get("in_cluster"):
            # near-identical paralogs: capture probes and reads do not map uniquely, so nothing is called
            dl.append(f"{gene['gene_id']},{c},{gene['start']},{gene['end']},{max(0.0, 0.12 + 0.05 * r.gauss(0, 1)):.3f}")
            continue
        a = _gene_coding(w, p["haps"][0], gene)
        b = _gene_coding(w, p["haps"][1], gene)
        mz = mosaic.get(gene["gene_id"], {})
        mixed = {}
        for cl in w.clinics.values():
            ov = cl.short_reads(p, c, gene["start"], gene["end"])
            if ov is not None:
                lo_, hi_, rows_ = ov
                a = {k: v for k, v in a.items() if not lo_ <= k < hi_}
                b = {k: v for k, v in b.items() if not lo_ <= k < hi_}
                for pos, ref, alt, gid, cons, f in rows_:
                    if gid == gene["gene_id"] and cons in CODING:
                        mixed[pos] = ((ref, alt, cons), f)
        for pos in sorted(set(a) | set(b) | set(mz) | set(mixed)):
            va, vb = a.get(pos), b.get(pos)
            f = 0.5
            if pos in mixed:
                v, f = mixed[pos]
                gt = "hom" if f > 0.85 else "het"
            elif va and vb:
                v, gt, f = va, "hom", 1.0
            elif va or vb:
                v = va or vb
                other = dels[1] if va else dels[0]
                gt = "het"
                if hap_del(w, other, c, pos):
                    gt, f = "hom", 1.0
            else:
                v, f = mz[pos]
                gt = "het"
            rr = rmix if pos in mixed else r
            if rr.random() < 0.01:
                continue
            depth = max(10, int(40 + 10 * rr.gauss(0, 1)))
            vl.append(f"{gene['gene_id']},{c},{pos},{v[0]},{v[1]},{gt},{v[2]},{depth},{_vaf(rr, depth, f):.2f}")
        mid = (gene["start"] + gene["end"]) // 2
        cov = sum((not hap_del(w, d, c, mid)) + hap_gain(w, d, c, mid) for d in dels) / 2
        dl.append(f"{gene['gene_id']},{c},{gene['start']},{gene['end']},{max(0.0, cov * (1 + 0.08 * r.gauss(0, 1))):.3f}")
    return {"exome_variants.csv": "\n".join(vl) + "\n", "exome_depth.csv": "\n".join(dl) + "\n"}


def mt_seq(w: World, p: dict, tissue: str) -> dict:
    """Mitochondrial genome sequencing in one tissue (the mitochondrial clinic models the mitochondria)."""
    return w.clinics["D2"].mt_seq(p, tissue, _rng(w, "mt", p["id"], tissue))


def run_assay(w: World, assay: str, p: dict, c=None, start=None, end=None, tissue=None) -> dict:
    if assay == "MT_SEQ":
        return mt_seq(w, p, tissue)
    if assay == "SNP_ARRAY":
        return snp_array(w, p)
    if assay == "EXOME":
        return exome(w, p)
    if assay == "DENSE":
        return dense(w, p, c, start, end)
    if assay == "SEQ":
        return seq(w, p, c, start, end)
    if assay == "LONG_READ":
        return long_read(w, p, c, start, end)
    if assay == "METHYL":
        return methyl(w, p, c, start, end)
    if assay == "RNA":
        return rna(w, p, c, start, end, tissue)
    raise ValueError(assay)
