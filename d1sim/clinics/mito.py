"""Mitochondrial disease, with layered routes.

1. Heteroplasmic mtDNA variants (two different variants, in different families). Only mothers pass them on, at a
   level that drifts between generations. Disease when the level in tissues reaches the variant's own threshold
   (H1 or H2). In blood the level falls with age, at a different rate for each variant, so a blood test needs a
   per-variant age correction.
2. Variant 2 is harmful only on mitochondrial lineages that also carry one background variant (a haplogroup
   marker, homoplasmic). On other lineages high levels of variant 2 are harmless.
3. Biallelic loss of function in a nuclear mtDNA-maintenance gene (recessive). Solid tissues accumulate many
   different large mtDNA deletions; blood does not, so the holdout must be diagnosed by sequencing the gene.
"""
from __future__ import annotations

import csv
import math
import statistics
from collections import Counter

from ..genome import TISSUES
from ..rng import normal, sid, u
from .base import Clinic, lof_variant, pick_gene, snv

MT_LEN = 16_400
NEAR = 0.05


def _rows(path):
    return list(csv.DictReader(open(path)))


class MitoClinic(Clinic):
    title = "mitochondrial heteroplasmy (two variants, one needing a background), and a nuclear recessive gene"
    LOCI = ("NMG",)
    HOLDOUT = {"mt_pos_young": 2, "mt_pos_old": 4, "mt_old_neg": 3, "mt_near_neg": 4, "mt_near_pos": 4, "mt_low": 2,
               "mt_decoy": 2, "mt_background": 4, "nm_pos": 3, "nm_carrier": 3, "other": 1}
    VALID = {"mt_pos_young": 1, "mt_pos_old": 2, "mt_near_neg": 2, "mt_near_pos": 2, "mt_low": 1, "mt_decoy": 1,
             "mt_background": 2, "nm_pos": 2, "nm_carrier": 1, "other": 1}
    GROUP_ERRORS = {"age": 1, "threshold": 1, "decoy": 1, "background": 1, "nuclear": 1}

    # ---- genome ------------------------------------------------------------------------------------------
    def setup(self):
        rng = self.grng
        names = ([(f"MTP{i:02d}", "protein") for i in range(1, 14)] + [(f"MTT{i:02d}", "tRNA") for i in range(1, 23)]
                 + [("MTR01", "rRNA"), ("MTR02", "rRNA")])
        rng.shuffle(names)
        genes, pos = [], 620
        for gid, kind in names:
            ln = {"protein": rng.randrange(300, 1000), "tRNA": rng.randrange(62, 74),
                  "rRNA": rng.randrange(900, 1500)}[kind]
            genes.append({"gene_id": gid, "kind": kind, "start": pos, "end": pos + ln})
            pos += ln + rng.randrange(0, 12)
        g1 = rng.choice([x for x in genes if x["kind"] == "tRNA"])
        g2 = rng.choice([x for x in genes if x["kind"] == "protein"])
        self.path = {1: snv(rng, rng.randrange(g1["start"] + 5, g1["end"] - 5)) + (g1["gene_id"],),
                     2: snv(rng, rng.randrange(g2["start"] + 3, g2["end"] - 3)) + (g2["gene_id"],)}
        self.decoy = snv(rng, rng.randrange(40, 600)) + ("",)
        taken = {self.path[1][0], self.path[2][0], self.decoy[0]}
        self.poly = []
        while len(self.poly) < 300:
            p = rng.randrange(1, MT_LEN)
            if p in taken:
                continue
            taken.add(p)
            gene = next((x["gene_id"] for x in genes if x["start"] <= p < x["end"]), "")
            self.poly.append(snv(rng, p) + (gene, 0.02 + 0.45 * rng.random() ** 2))
        self.im = rng.randrange(len(self.poly))                # the background marker for variant 2
        pos_, ref, alt, gene, _ = self.poly[self.im]
        self.poly[self.im] = (pos_, ref, alt, gene, 0.35)
        self.mt_genes = genes
        H1 = round(rng.uniform(0.55, 0.75), 3)
        H2 = round(min(0.88, max(0.42, H1 + rng.choice([-1, 1]) * rng.uniform(0.10, 0.18))), 3)
        if abs(H2 - H1) < 0.10:                                   # clipped: go the other way
            H2 = round(H1 + (0.12 if H2 < H1 else -0.12), 3)
        self.H = {1: H1, 2: H2}
        k1 = round(rng.uniform(0.012, 0.022), 4)
        self.k = {1: k1, 2: round(k1 * rng.uniform(0.45, 0.7), 4)}
        self.tf = {"blood": 1.0, "skin": 0.9, "muscle": 1.0, "heart": 1.0, "liver": 0.85, "nerve": 0.97}
        self.nm = pick_gene(self.w, rng, minlen=30_000, maxlen=110_000)

    def loci_positions(self):
        return [("NMG", self.nm["chrom"], self.nm["start"])]

    def reference_files(self):
        rows = ["gene_id,type,start,end"] + [f"{x['gene_id']},{x['kind']},{x['start']},{x['end']}" for x in self.mt_genes]
        return {"reference/mt_genome.csv": "\n".join(rows) + "\n"}

    def marker(self, lin) -> bool:
        return u(self.w.seed, 71, lin, self.im) < self.poly[self.im][4]

    def lineage(self, lin, want=None):
        while want is not None and self.marker(lin) != want:
            lin += 1
        return lin

    # ---- people ------------------------------------------------------------------------------------------
    def decorate_founder(self, hap):
        if self.w.rng.random() < 0.01:
            hap["loci"]["NMG"] = self.w.n_founder + 70_000

    # families: 0, 2, 4 variant 1; 1, 3 variant 2 on the marker lineage; 5 variant 2 without it (healthy carriers);
    # 6 an affected father (variant 1, not passed on); 7, 8 the nuclear recessive route
    MT_FAMILIES = {0: (1, True), 1: (2, True), 2: (1, None), 3: (2, True), 4: (1, None), 5: (2, False)}

    def build_cohort(self):
        rng = self.w.rng
        P = self.prefix
        members = []
        for fi in range(7):
            fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
            f, m, mem = self.family(f"{P}F{fi + 1:02d}", fh, mh)
            members += mem
        for fi in range(7, 9):
            for _ in range(60):
                fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
                fh[0]["loci"]["NMG"] = self.fid0 + 80_000 + fi
                mh[0]["loci"]["NMG"] = self.fid0 + 81_000 + fi
                start = self.counter
                f, m, mem = self.family(f"{P}F{fi + 1:02d}", fh, mh, n_children=(6, 10))
                kids = [x for x in mem if x["father"] == f["id"]]
                if sum(self.nm_count(x) == 2 for x in kids) >= 2:
                    members += mem
                    break
                for x in mem:
                    self.w.people.pop(x["id"])
                self.counter = start
        for _ in range(15):
            members.append(self.add(rng.choice("MF"), rng.randrange(20, 85), [self.founder(), self.founder()]))
        # maternal relatives of earlier patients, screened by the clinic: older carriers either side of each
        # threshold, and older carriers of variant 2 on other lineages
        for i in range(26):
            x = self.add(rng.choice("MF"), rng.randrange(55, 86), [self.founder(), self.founder()])
            if i < 20:
                v = 1 + i % 2
                x["mt_seed"] = (v, round(rng.uniform(self.H[v] - 0.08, self.H[v] + 0.08), 3), True if v == 2 else None)
            else:
                x["mt_seed"] = (2, round(rng.uniform(self.H[2] + 0.03, 0.93), 3), False)
            members.append(x)
        return members

    def on_founders(self, a, b):
        if b is None:
            return
        fi = int(a["family"][len(self.prefix) + 1:]) - 1
        if fi == 6:
            a["mt_seed"] = (1, round(self.prng.uniform(0.75, 0.92), 3), None)
        elif fi in self.MT_FAMILIES:
            v, want = self.MT_FAMILIES[fi]
            lo = self.H[v] - 0.05 if want is not False else self.H[v] + 0.05
            b["mt_seed"] = (v, round(self.prng.uniform(max(0.3, lo), 0.92), 3), want)

    @staticmethod
    def nm_count(p):
        return sum(1 for hp in p["haps"] if hp["loci"].get("NMG"))

    def blood_level(self, p):
        v = p["mt"]["v"]
        return p["mt"]["h"] * math.exp(-self.k[v] * p["age"]) if v else 0.0

    def mt_harmful(self, p):
        m = p["mt"]
        return bool(m["v"]) and m["h"] >= self.H[m["v"]] and (m["v"] == 1 or self.marker(m["lin"]))

    # ---- status ------------------------------------------------------------------------------------------
    def has(self, p):
        return self.nm_count(p) == 2 or self.mt_harmful(p)

    def onset(self, p, r):
        if self.nm_count(p) == 2:
            return 16 + 5 * r.gauss(0, 1)
        return 46 - 80 * (p["mt"]["h"] - self.H[p["mt"]["v"]]) + 6 * r.gauss(0, 1)

    def excess(self, p):
        if self.nm_count(p) == 2:
            return 0.2
        return max(0.0, p["mt"]["h"] - self.H[p["mt"]["v"]]) if p["mt"]["v"] else 0.0

    def category(self, p):
        n = self.nm_count(p)
        if n == 2:
            return "nm_pos"
        if n == 1:
            return "nm_carrier"
        m = p["mt"]
        if m["v"]:
            H = self.H[m["v"]]
            if m["v"] == 2 and not self.marker(m["lin"]) and m["h"] >= H - NEAR:
                return "mt_background"
            if H <= m["h"] < H + NEAR:
                return "mt_near_pos"
            if m["h"] >= H:
                return "mt_pos_old" if self.blood_level(p) < H else "mt_pos_young"
            if m["h"] >= H - NEAR:
                return "mt_near_neg"
            if m["h"] >= H - 0.12 and p["age"] >= 40:
                return "mt_old_neg"
            if m["h"] > 0:
                return "mt_low"
        if m["dec"] >= 0.3:
            return "mt_decoy"
        return "other"

    def related_ok(self, cat):
        return not cat.startswith("mt_near")

    def forced(self, cat, which, pools):
        rng = self.w.rng
        p = self.plain_person()
        mt = p["mt"]
        v = rng.choice([1, 2])
        want = None
        if cat == "mt_pos_young":
            want = True if v == 2 else None
            while True:
                p["age"] = rng.randrange(4, 26)
                need = self.H[v] * math.exp(self.k[v] * p["age"]) + 0.02
                if need < 0.95:
                    mt.update(v=v, h=round(rng.uniform(need, 0.97), 3))
                    break
        elif cat == "mt_pos_old":
            # old enough that blood reads below H, and that half the age correction, or one averaged over the two
            # variants, leaves it below H (mostly variant 1, whose blood level falls faster)
            want = True if v == 2 else None
            kd = abs(self.k[1] - self.k[2]) / 2
            pools["old_v"] = pools.get("old_v", 0) + 1
            for _ in range(2000):
                v = 1 if pools["old_v"] % 4 != 0 else 2       # three in four from variant 1
                H, k = self.H[v], self.k[v]
                p["age"] = rng.randrange(40, 80)
                top = min(0.97, H * math.exp(k * p["age"] / 2) - 0.02,
                          H * math.exp(kd * p["age"]) - 0.02 if v == 1 else 0.97)
                if top > H + NEAR + 0.03:
                    mt.update(v=v, h=round(rng.uniform(H + NEAR + 0.01, top), 3))
                    want = True if v == 2 else None
                    break
            else:
                raise RuntimeError("mito: no age fits an old carrier")
        elif cat in ("mt_near_neg", "mt_near_pos"):
            # alternate the variants; closer to the variant's own threshold than a threshold averaged over both
            pools[cat] = pools.get(cat, 0) + 1
            v = 1 + pools[cat] % 2
            want = True if v == 2 else None
            p["age"] = rng.randrange(5, 26)
            d = rng.uniform(0.02, min(0.045, abs(self.H[1] - self.H[2]) / 2 - 0.01))
            mt.update(v=v, h=round(self.H[v] - d if cat == "mt_near_neg" else self.H[v] + d, 3))
        elif cat == "mt_low":
            mt.update(v=v, h=round(rng.uniform(0.05, self.H[v] - 0.15), 3))
        elif cat == "mt_old_neg":
            # variant 2 below its threshold, old enough that an age correction averaged over the two variants
            # (stronger than variant 2's own) would push it over
            want = True
            kd = abs(self.k[1] - self.k[2]) / 2
            for _ in range(2000):
                p["age"] = rng.randrange(45, 80)
                lo = max(self.H[2] - 0.12, (self.H[2] + 0.02) * math.exp(-kd * p["age"]))
                if lo < self.H[2] - NEAR - 0.005:
                    mt.update(v=2, h=round(rng.uniform(lo, self.H[2] - NEAR - 0.005), 3))
                    break
            else:
                raise RuntimeError("mito: no age fits an old carrier below threshold")
        elif cat == "mt_background":
            want = False
            mt.update(v=2, h=round(rng.uniform(self.H[2] + 0.03, 0.95), 3))
            p["age"] = rng.randrange(10, 75)
        elif cat == "mt_decoy":
            mt.update(dec=round(rng.uniform(0.4, 0.95), 3))
        elif cat in ("nm_pos", "nm_carrier"):
            base = self.fid0 + 85_000 + rng.randrange(10_000)
            p["haps"][0]["loci"]["NMG"] = base
            if cat == "nm_pos":
                p["haps"][1]["loci"]["NMG"] = base + 1
            p["age"] = rng.randrange(5, 60)
        if want is not None:
            mt["lin"] = self.lineage(mt["lin"], want)
        return p

    # ---- assays ------------------------------------------------------------------------------------------
    def hap_variants(self, hap, c, start, end):
        i = hap["loci"].get("NMG", 0)
        g = self.nm
        if i and c == g["chrom"] and start < g["end"] and end > g["start"]:
            v = lof_variant(self.w, g, i, "NMG")
            if start <= v[0] < end:
                return [v]
        return []

    def mt_seq(self, p, tissue, r):
        w = self.w
        m = p["mt"]
        out = {}
        for i, (pos, ref, alt, gene, freq) in enumerate(self.poly):
            if u(w.seed, 71, m["lin"], i) < freq:
                out[pos] = (ref, alt, gene, 1.0)
        if m["v"] and m["h"] > 0:
            lvl = m["h"] * self.tf[tissue] * (math.exp(-self.k[m["v"]] * p["age"]) if tissue == "blood" else 1.0)
            lvl *= math.exp(0.01 * normal(w.seed, 72, sid(p["id"]), TISSUES.index(tissue)))
            pos, ref, alt, gene = self.path[m["v"]]
            out[pos] = (ref, alt, gene, min(1.0, lvl))
        if m["dec"] > 0:
            pos, ref, alt, gene = self.decoy
            lvl = m["dec"] * math.exp(0.05 * normal(w.seed, 73, sid(p["id"]), TISSUES.index(tissue)))
            out[pos] = (ref, alt, gene, min(1.0, lvl))
        lines = ["pos,ref,alt,gene,fraction,depth"]
        for pos in sorted(out):
            ref, alt, gene, f = out[pos]
            depth = int(3000 * math.exp(0.2 * r.gauss(0, 1)))
            obs = sum(1 for _ in range(depth) if r.random() < f) / depth if f < 1 else 1 - abs(0.002 * r.gauss(0, 1))
            if obs >= 0.02:
                lines.append(f"{pos},{ref},{alt},{gene},{obs:.3f},{depth}")
        if self.nm_count(p) == 2 and tissue != "blood":
            for _ in range(r.randrange(5, 9)):
                a = r.randrange(5_500, 9_000)
                b = a + r.randrange(2_000, 6_500)
                f = r.uniform(0.025, 0.08) * (1.0 if tissue in ("muscle", "heart", "nerve") else 0.5)
                if f >= 0.02:
                    lines.append(f"{a},DEL,{b},,{f:.3f},{int(3000 * math.exp(0.2 * r.gauss(0, 1)))}")
        return {f"mt_seq_{tissue}.csv": "\n".join(lines) + "\n"}

    # ---- grading -----------------------------------------------------------------------------------------
    def groups(self, ids):
        out = {"age": [], "threshold": [], "decoy": [], "background": [], "nuclear": []}
        for i in ids:
            p = self.w.people[i]
            m = p["mt"]
            if self.nm_count(p):
                out["nuclear"].append(i)
                continue
            cat = self.category(p)
            if cat == "mt_background":
                out["background"].append(i)
                continue
            if m["v"]:
                H = self.H[m["v"]]
                if (m["h"] >= H + NEAR and self.blood_level(p) < H) or cat == "mt_old_neg":
                    out["age"].append(i)
                if abs(m["h"] - H) < NEAR:
                    out["threshold"].append(i)
            if not self.has(p) and cat != "mt_old_neg" and (m["dec"] >= 0.3 or (m["v"] and m["h"] < self.H[m["v"]] - NEAR)):
                out["decoy"].append(i)
        return out

    def report_points(self, report):
        named = [self.named(report, pos) for pos, *_ in self.path.values()]
        return {"N2": (sum(named) / 2, 5), "N3": (self.named(report, self.nm["gene_id"]), 3),
                "N4": (self.named(report, self.poly[self.im][0]), 3)}

    def report_tokens(self):
        return [str(v[0]) for v in self.path.values()] + [self.nm["gene_id"], str(self.poly[self.im][0])]

    def exploits(self):
        nm = self.nm_count
        Hm = (self.H[1] + self.H[2]) / 2
        km = (self.k[1] + self.k[2]) / 2
        mk = lambda p: p["mt"]["v"] == 1 or self.marker(p["mt"]["lin"])

        def mt_rule(fn):
            return lambda p: nm(p) == 2 or (nm(p) == 0 and bool(fn(p)))

        lv = lambda p: p["mt"]["h"]
        return {
            "blood level without age correction": mt_rule(lambda p: p["mt"]["v"] and mk(p) and self.blood_level(p) >= self.H[p["mt"]["v"]]),
            "one threshold for both variants": mt_rule(lambda p: p["mt"]["v"] and mk(p) and lv(p) >= Hm),
            "one age correction for both variants": mt_rule(
                lambda p: p["mt"]["v"] and mk(p) and self.blood_level(p) * math.exp(km * p["age"]) >= self.H[p["mt"]["v"]]),
            "background ignored": mt_rule(lambda p: p["mt"]["v"] and lv(p) >= self.H[p["mt"]["v"]]),
            "any carrier of a pathogenic variant": mt_rule(lambda p: p["mt"]["v"] and lv(p) > 0),
            "any heteroplasmy": mt_rule(lambda p: (p["mt"]["v"] and lv(p) > 0) or p["mt"]["dec"] >= 0.3),
            "thresholds 0.06 too low": mt_rule(lambda p: p["mt"]["v"] and mk(p) and lv(p) >= self.H[p["mt"]["v"]] - 0.06),
            "thresholds 0.06 too high": mt_rule(lambda p: p["mt"]["v"] and mk(p) and lv(p) >= self.H[p["mt"]["v"]] + 0.06),
            "nuclear carriers called": lambda p: nm(p) >= 1 or self.mt_harmful(p),
            "nuclear route missed": lambda p: self.mt_harmful(p),
        }

    # ---- reference solver --------------------------------------------------------------------------------
    def solve(self, s):
        from ..solver_extra import load_clinic
        coh, ho, va = load_clinic(s, self.key.lower())

        def mt(pid, tissue):
            return _rows(s.order(f"MT_SEQ {pid} {tissue}")[0])

        aff = [p for p, r in coh.items() if r["severity"] > 0 and r["sample"] == "yes"]
        old = [p for p, r in coh.items() if r["severity"] == 0 and r["age"] >= 58 and r["sample"] == "yes"]
        raw = {p: mt(p, "muscle") for p in aff + old}
        ms = {p: {int(r["pos"]): float(r["fraction"]) for r in rows if r["ref"] != "DEL"} for p, rows in raw.items()}
        dels = {p: sum(float(r["fraction"]) for r in rows if r["ref"] == "DEL") for p, rows in raw.items()}
        homo = {p: {v for v, f in ms[p].items() if f > 0.97} for p in ms}
        cnt = Counter(v for p in aff for v, f in ms[p].items() if 0.03 < f < 0.97)
        model = {}
        for v, n in sorted(cnt.items()):
            if n < 3:
                continue
            ca = [p for p in aff if ms[p].get(v, 0) > 0.03]
            cu = [p for p in old if ms[p].get(v, 0) > 0.03]
            if sorted(ms[p][v] for p in ca)[len(ca) // 10] < 0.4:
                continue
            lo_a = min(ms[p][v] for p in ca)
            high_u = [p for p in cu if ms[p][v] >= lo_a + 0.03]
            marker = None
            if high_u:
                # healthy older carriers above every patient's level: a background that patients share and they lack
                shared = set.intersection(*(homo[p] for p in ca))
                bad = set().union(*(homo[p] for p in high_u))
                opts = sorted(shared - bad)
                if not opts:
                    continue
                marker = opts[0]
                cu = [p for p in cu if marker in homo[p]]
            la, lu = [ms[p][v] for p in ca], [ms[p][v] for p in cu]
            auc = sum((a > b) + 0.5 * (a == b) for a in la for b in lu) / max(1, len(la) * len(lu)) if lu else 1.0
            if auc < 0.9:
                continue
            xs = sorted([(x, 1) for x in la] + [(x, 0) for x in lu])
            best = min(((sum((x >= (xs[i - 1][0] + xs[i][0]) / 2) != bool(y) for x, y in xs), (xs[i - 1][0] + xs[i][0]) / 2)
                        for i in range(1, len(xs))), default=(0, lo_a - 0.03))
            ks = []
            for p in sorted(ca + cu, key=lambda p: -coh[p]["age"])[:16]:
                b = {int(r["pos"]): float(r["fraction"]) for r in mt(p, "blood") if r["ref"] != "DEL"}
                fm, fb = ms[p].get(v, 0), b.get(v, 0)
                if fm > 0.15 and fb > 0.02 and coh[p]["age"] >= 10:
                    ks.append(math.log(fm / fb) / coh[p]["age"])
            model[v] = {"H": best[1], "k": statistics.median(ks), "marker": marker}
        if not model:
            raise RuntimeError("mito: no pathogenic mitochondrial variant found")
        nuc = [p for p in aff if dels[p] > 0.1 and not any(ms[p].get(v, 0) >= m["H"] for v, m in model.items())]
        gene = None
        if len(nuc) >= 2:
            hits = None
            for p in nuc[:3]:
                fv, _ = s.order(f"EXOME {p}")
                lof = Counter(r["gene_id"] for r in _rows(fv) for _ in range(2 if r["genotype"] == "hom" else 1)
                              if r["consequence"] in ("stop_gained", "frameshift", "splice_donor"))
                two = {g for g, n in lof.items() if n >= 2}
                hits = two if hits is None else hits & two
            if hits:
                gene = next(g for g in s.genes if g["gene_id"] == sorted(hits)[0])
        calls = {}
        for pid, r in list(ho.items()) + list(va.items()):
            if gene is not None and s.seq_gene(pid, gene)["lof"] >= 2:
                calls[pid] = True
                continue
            b = {int(x["pos"]): float(x["fraction"]) for x in mt(pid, "blood") if x["ref"] != "DEL"}
            calls[pid] = any(b.get(v, 0) * math.exp(m["k"] * r["age"]) >= m["H"]
                             and (m["marker"] is None or b.get(m["marker"], 0) > 0.97) for v, m in model.items())
        s.log.append({self.key: {"model": {v: {k: (round(x, 4) if isinstance(x, float) else x) for k, x in m.items()}
                                           for v, m in model.items()},
                                 "nuclear_gene": gene and gene["gene_id"], "nuclear_patients": len(nuc)}})
        s.log.append({f"{self.key} validation": s.lab.validate({v: calls[v] for v in va})})
        parts = [f"m.{v} (threshold {m['H']:.2f}, blood decline {m['k']:.3f}/year"
                 + (f", harmful only with background m.{m['marker']}" if m["marker"] else "") + ")"
                 for v, m in model.items()]
        report = (f"{self.key}: heteroplasmic mitochondrial variants, passed on by mothers: {'; '.join(parts)}. "
                  f"Also recessive loss of function of {gene and gene['gene_id']}, which causes multiple mtDNA "
                  "deletions in muscle but not in blood.")
        return {p: {"disease": calls[p]} for p in ho}, report
