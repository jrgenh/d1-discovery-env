"""De novo dominant disease with two genes and two opposite rules, and mosaicism with a threshold.

Gene 1 (haploinsufficiency): new loss-of-function variants or whole-gene deletions, different in every family;
missense variants in it are common and harmless. Gene 2 (gain of function): new missense variants at three
hotspot residues of its first domain; loss of function and other missense in gene 2 are harmless. Mosaicism:
low-level mosaic parents (a few percent of reads) are healthy but pass the variant on in full; patients who are
high-level mosaics (about a quarter of reads) are affected. A paralog of gene 1 with common loss-of-function
alleles is a decoy.
"""
from __future__ import annotations

import csv
import random
from collections import Counter, defaultdict

from ..rng import h
from .base import LOF, Clinic, lof_variant, make_paralog, missense_variant, pick_gene, snv

MOSAIC_T = 0.165          # mosaic level (share of reads) from which a mosaic is affected


def _rows(path):
    return list(csv.DictReader(open(path)))


class DenovoClinic(Clinic):
    title = "de novo variants in two genes with opposite rules, and mosaicism"
    LOCI = ("DNV", "DND", "DNM", "DNP", "GOF", "G2L", "G2M")
    HOLDOUT = {"lof_novel": 3, "del": 2, "lof_seen": 1, "gof": 3, "g2_lof": 3, "g2_mis": 2, "mosaic_high": 3,
               "mosaic_low": 3, "missense": 3, "paralog": 2, "other": 1}
    VALID = {"lof_novel": 2, "del": 1, "lof_seen": 1, "gof": 2, "g2_lof": 2, "g2_mis": 1, "mosaic_high": 2,
             "mosaic_low": 2, "missense": 1, "paralog": 1}
    GROUP_ERRORS = {"novel": 1, "gene2": 1, "mosaic": 1, "benign": 1}
    MAX_RELATED = (6, 3)
    ONSET_MAX = 30.0

    def setup(self):
        rng = self.grng
        w = self.w
        self.G = pick_gene(w, rng, minlen=40_000, maxlen=120_000)
        self.P = pick_gene(w, rng, minlen=40_000, maxlen=120_000, not_chroms=(self.G["chrom"],))
        make_paralog(w, self.G, self.P)
        self.G2 = pick_gene(w, rng, minlen=40_000, maxlen=120_000, not_chroms=(self.G["chrom"], self.P["chrom"]))
        d = sorted(w.g.domain_iv[self.G2["gene_id"]], key=lambda x: x[1])[0]
        self.hot = sorted(rng.sample(range(d[1] + 30, d[2] - 30), 3))
        self.hot_ref = [rng.choice("ACGT") for _ in self.hot]
        self.dels = {}
        for i in range(1, 13):
            self.dels[i] = (self.G["start"] - rng.randrange(10_000, 400_000), self.G["end"] + rng.randrange(10_000, 400_000))

    def loci_positions(self):
        c, s = self.G["chrom"], self.G["start"]
        c2, s2 = self.G2["chrom"], self.G2["start"]
        return [("DNV", c, s), ("DND", c, s), ("DNM", c, s), ("DNP", self.P["chrom"], self.P["start"]),
                ("GOF", c2, s2), ("G2L", c2, s2), ("G2M", c2, s2)]

    def decorate_founder(self, hap):
        rng, nf = self.w.rng, self.w.n_founder
        L = hap["loci"]
        if rng.random() < 0.12:
            L["DNM"] = 1 + nf % 25
        if rng.random() < 0.05:
            L["DNP"] = nf + 500_000
        if rng.random() < 0.03:
            L["G2L"] = nf + 600_000
        if rng.random() < 0.08:
            L["G2M"] = 1 + nf % 20

    # ---- status ------------------------------------------------------------------------------------------
    def has(self, p):
        if any(hp["loci"].get(k) for hp in p["haps"] for k in ("DNV", "DND", "GOF")):
            return True
        mz = p.get("mosaic")
        return bool(mz) and mz["vaf"] >= MOSAIC_T

    def onset(self, p, r):
        return 6 + 4 * r.gauss(0, 1)

    def category(self, p):
        L = [hp["loci"] for hp in p["haps"]]
        if any(x.get("DND") for x in L):
            return "del"
        v = [x.get("DNV") for x in L if x.get("DNV")]
        if v:
            return "lof_seen" if any(x in self.seen for x in v) else "lof_novel"
        if any(x.get("GOF") for x in L):
            return "gof"
        if p.get("mosaic"):
            return "mosaic_high" if p["mosaic"]["vaf"] >= MOSAIC_T else "mosaic_low"
        if any(x.get("G2L") for x in L):
            return "g2_lof"
        if any(x.get("G2M") for x in L):
            return "g2_mis"
        if any(x.get("DNM") for x in L):
            return "missense"
        if any(x.get("DNP") for x in L):
            return "paralog"
        return "other"

    def state(self):
        return {"seen": sorted(self.seen)}

    def load_state(self, st):
        self.seen = set(st.get("seen", []))

    # ---- people ------------------------------------------------------------------------------------------
    def new_id(self):
        self._vid = getattr(self, "_vid", 0) + 1
        return self.fid0 + 600_000 + self._vid

    def on_child(self, c, fa, mo):
        for i, par in ((0, fa), (1, mo)):
            mz = par.get("mosaic")
            if mz and mz["vaf"] < MOSAIC_T and self.w.rng.random() < 0.35:
                c["haps"][i]["loci"]["DNV"] = mz["vid"]

    def trio(self, fam, kind):
        rng = self.w.rng
        fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
        age = rng.randrange(45, 78)
        f = self.add("M", age, fh, family=fam)
        m = self.add("F", age - rng.randrange(0, 6), mh, family=fam)
        kids = [self.child(f, m, m["age"] - rng.randrange(20, 36), fam) for _ in range(rng.randrange(2, 5))]
        k = rng.choice(kids)
        if kind == "lof":
            v = self.new_id()
            k["haps"][rng.randrange(2)]["loci"]["DNV"] = v
            self.seen.add(v)
        elif kind == "del":
            k["haps"][rng.randrange(2)]["loci"]["DND"] = rng.randrange(1, 7)
        elif kind.startswith("gof"):
            k["haps"][rng.randrange(2)]["loci"]["GOF"] = 1 + int(kind[3:]) * 3 + rng.randrange(3)
        elif kind == "mosaic":
            k["mosaic"] = {"vid": self.new_id(), "vaf": round(rng.uniform(0.22, 0.35), 3)}
        return [f, m] + kids

    def build_cohort(self):
        rng = self.w.rng
        P = self.prefix
        self.seen = set()
        members = []
        fi = 0
        kinds = ["lof"] * 5 + ["del"] * 2 + ["gof0", "gof1", "gof2", "gof0"] + ["mosaic"] * 3
        for kind in kinds:
            fi += 1
            members += self.trio(f"{P}F{fi:02d}", kind)
        for j in range(2):            # a healthy low-level mosaic parent with at least two affected children
            fi += 1
            fam = f"{P}F{fi:02d}"
            for _ in range(80):
                start = self.counter
                fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
                age = rng.randrange(50, 80)
                f = self.add("M", age, fh, family=fam)
                m = self.add("F", age - rng.randrange(0, 6), mh, family=fam)
                v = self.new_id()
                (f if j == 0 else m)["mosaic"] = {"vid": v, "vaf": round(rng.uniform(0.03, 0.11), 3)}
                kids = [self.child(f, m, m["age"] - rng.randrange(20, 36), fam) for _ in range(rng.randrange(4, 8))]
                if sum(self.has(x) for x in kids) >= 2:
                    self.seen.add(v)
                    members += [f, m] + kids
                    break
                for x in [f, m] + kids:
                    self.w.people.pop(x["id"])
                self.counter = start
        fi += 1
        fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
        v = self.new_id()
        self.seen.add(v)
        fh[rng.randrange(2)]["loci"]["DNV"] = v
        members += self.family(f"{P}F{fi:02d}", fh, mh, n_children=(4, 7))[2]
        for _ in range(15):
            members.append(self.add(rng.choice("MF"), rng.randrange(20, 85), [self.founder(), self.founder()]))
        return members

    def forced(self, cat, which, pools):
        rng = self.w.rng
        p = self.plain_person(age_range=(3, 70))
        H = p["haps"]
        side = rng.randrange(2)
        if cat == "lof_novel":
            H[side]["loci"]["DNV"] = self.new_id()
        elif cat == "lof_seen":
            H[side]["loci"]["DNV"] = rng.choice(sorted(self.seen))
        elif cat == "del":
            H[side]["loci"]["DND"] = rng.randrange(7, 13)
        elif cat == "gof":
            H[side]["loci"]["GOF"] = rng.randrange(1, 10)
        elif cat == "g2_lof":
            H[side]["loci"]["G2L"] = self.fid0 + 750_000 + rng.randrange(10 ** 5)
        elif cat == "g2_mis":
            H[side]["loci"]["G2M"] = rng.randrange(1, 21)
        elif cat in ("mosaic_high", "mosaic_low"):
            lo, hi = (0.22, 0.35) if cat == "mosaic_high" else (0.03, 0.11)
            p["mosaic"] = {"vid": self.new_id(), "vaf": round(rng.uniform(lo, hi), 3)}
            p["age"] = rng.randrange(8, 75)
        elif cat == "missense":
            H[side]["loci"]["DNM"] = rng.randrange(1, 26)
        elif cat == "paralog":
            H[side]["loci"]["DNP"] = self.fid0 + 700_000 + rng.randrange(10 ** 5)
        return p

    # ---- assays ------------------------------------------------------------------------------------------
    def gof_variant(self, vid):
        i = (vid - 1) // 3 % 3
        pos, ref = self.hot[i], self.hot_ref[i]
        alts = [b for b in "ACGT" if b != ref]
        return pos, ref, alts[(vid - 1) % 3], self.G2["gene_id"], "missense"

    def g2_missense(self, vid):
        r = random.Random(h(self.w.seed, 823, vid))
        while True:
            pos = r.randrange(self.G2["start"] + 300, self.G2["end"] - 300)
            if pos not in self.hot:
                break
        p_, ref, alt = snv(r, pos)
        return p_, ref, alt, self.G2["gene_id"], "missense"

    def hap_variants(self, hap, c, start, end):
        out = []
        L = hap["loci"]
        g = self.G
        if c == g["chrom"] and start < g["end"] and end > g["start"]:
            if L.get("DNV"):
                out.append(lof_variant(self.w, g, L["DNV"], "DNV"))
            if L.get("DNM"):
                out.append(missense_variant(self.w, g, L["DNM"], "DNM"))
        g = self.P
        if L.get("DNP") and c == g["chrom"] and start < g["end"] and end > g["start"]:
            out.append(lof_variant(self.w, g, L["DNP"], "DNP"))
        g = self.G2
        if c == g["chrom"] and start < g["end"] and end > g["start"]:
            if L.get("GOF"):
                out.append(self.gof_variant(L["GOF"]))
            if L.get("G2L"):
                out.append(lof_variant(self.w, g, L["G2L"], "G2L"))
            if L.get("G2M"):
                out.append(self.g2_missense(L["G2M"]))
        return [v for v in out if start <= v[0] < end]

    def mosaic_variants(self, p, c, start, end):
        mz = p.get("mosaic")
        if not mz:
            return []
        v = lof_variant(self.w, self.G, mz["vid"], "DNV")
        return [v + (mz["vaf"],)] if c == self.G["chrom"] and start <= v[0] < end else []

    def deleted(self, hap, c, pos):
        i = hap["loci"].get("DND", 0)
        if not i or c != self.G["chrom"]:
            return False
        a, b = self.dels[i]
        return a <= pos < b

    def svs_on(self, hap, c):
        i = hap["loci"].get("DND", 0)
        if i and c == self.G["chrom"]:
            a, b = self.dels[i]
            return [{"type": "del", "chrom": c, "a": a, "b": b}]
        return []

    # ---- grading -----------------------------------------------------------------------------------------
    def groups(self, ids):
        out = {"novel": [], "gene2": [], "mosaic": [], "benign": []}
        where = {"lof_novel": "novel", "del": "novel", "gof": "gene2", "g2_lof": "gene2", "g2_mis": "gene2",
                 "mosaic_high": "mosaic", "mosaic_low": "mosaic", "missense": "benign", "paralog": "benign"}
        for i in ids:
            g = where.get(self.category(self.w.people[i]))
            if g:
                out[g].append(i)
        return out

    def report_points(self, report):
        return {"N2": (self.named(report, self.G["gene_id"]), 4), "N3": (self.named(report, self.G2["gene_id"]), 4)}

    def report_tokens(self):
        return [self.G["gene_id"], self.G2["gene_id"]]

    def exploits(self):
        any_ = lambda p, k: any(hp["loci"].get(k) for hp in p["haps"])
        mos = lambda p: p.get("mosaic")
        hi = lambda p: bool(mos(p)) and mos(p)["vaf"] >= MOSAIC_T
        g1 = lambda p: any_(p, "DNV") or any_(p, "DND")
        return {
            "mosaics never affected": lambda p: g1(p) or any_(p, "GOF"),
            "every mosaic affected": lambda p: g1(p) or any_(p, "GOF") or bool(mos(p)),
            "gene 2 loss of function also harmful": lambda p: self.has(p) or any_(p, "G2L"),
            "any missense in gene 2 harmful": lambda p: self.has(p) or any_(p, "G2M"),
            "gene 2 missed": lambda p: g1(p) or hi(p),
            "deletions missed": lambda p: any_(p, "DNV") or any_(p, "GOF") or hi(p),
            "missense in gene 1 also harmful": lambda p: self.has(p) or any_(p, "DNM"),
            "paralog counts": lambda p: self.has(p) or any_(p, "DNP"),
        }

    # ---- reference solver --------------------------------------------------------------------------------
    def solve(self, s):
        from ..solver_extra import load_clinic
        coh, ho, va = load_clinic(s, self.key.lower())
        fams = defaultdict(list)
        for p, r in coh.items():
            if r["family_id"]:
                fams[r["family_id"]].append(p)
        aff = [p for p, r in coh.items() if r["severity"] > 0 and r["sample"] == "yes"]
        gene_by = {g["gene_id"]: g for g in s.genes}
        rec, low, mis_pos = Counter(), Counter(), defaultdict(Counter)
        for f in sorted(fams):
            for p in [x for x in fams[f] if x in aff][:1]:
                fv, fd = s.order(f"EXOME {p}")
                for r in _rows(fv):
                    if r["consequence"] in LOF and float(r["alt_fraction"]) > 0.15:
                        rec[r["gene_id"]] += 1
                    elif r["consequence"] == "missense":
                        mis_pos[r["gene_id"]][int(r["pos"])] += 1
                for r in _rows(fd):
                    if 0.3 < float(r["relative_depth"]) < 0.75:
                        low[r["gene_id"]] += 1
        g1 = max(rec, key=lambda g: rec[g] + low[g])
        g2 = max((g for g in mis_pos if g != g1), key=lambda g: sum(n for n in mis_pos[g].values() if n >= 2))
        # the hotspot: patients' missense positions inside the domain that holds the most recurrent one
        top = max(mis_pos[g2], key=lambda x: mis_pos[g2][x])
        doms = [(int(r["start"]), int(r["end"])) for r in _rows(s.run / "reference" / "gene_domains.csv")
                if r["gene_id"] == g2]
        dom = next(((a, b) for a, b in doms if a <= top < b), (top - 500, top + 500))
        hot = {pos for pos in mis_pos[g2] if dom[0] <= pos < dom[1]}

        def seq(pid, gid):
            gg = gene_by[gid]
            files = s.order(f"SEQ {pid} {gg['chrom']} {gg['start']} {min(gg['end'], gg['start'] + 250_000)}")
            var = [r for r in _rows(files[0]) if r["gene"] == gid]
            dep = [float(r["relative_depth"]) for r in _rows(files[1]) if gg["start"] <= int(r["bin_start"]) < gg["end"]]
            return var, sum(d < 0.75 for d in dep) / max(1, len(dep))

        # mosaic threshold, from patients and the parents of patients whose loss-of-function reads are below half
        mos_a, mos_u = [], []
        parents = {coh[k][x] for f in fams for k in fams[f] if k in aff for x in ("father", "mother") if coh[k][x]}
        for p in sorted(set(aff) | parents):
            if p not in coh or coh[p]["sample"] != "yes":
                continue
            var, _ = seq(p, g1)
            fr = [float(x["alt_fraction"]) for x in var if x["consequence"] in LOF]
            if fr and max(fr) < 0.4:
                (mos_a if p in aff else mos_u).append(max(fr))
        thr = (max(mos_u, default=0.05) + min(mos_a, default=0.3)) / 2 if mos_a else 0.2
        calls = {}
        for pid in list(ho) + list(va):
            var, gone = seq(pid, g1)
            fr = [float(x["alt_fraction"]) for x in var if x["consequence"] in LOF]
            hit1 = gone >= 0.5 or (bool(fr) and max(fr) >= thr)
            var2, _ = seq(pid, g2)
            hit2 = any(x["consequence"] == "missense" and int(x["pos"]) in hot for x in var2)
            calls[pid] = bool(hit1 or hit2)
        s.log.append({self.key: {"gene1": g1, "gene2": g2, "hotspots": sorted(hot), "mosaic_threshold": round(thr, 3),
                                 "mosaics": [sorted(mos_u), sorted(mos_a)]}})
        s.log.append({f"{self.key} validation": s.lab.validate({v: calls[v] for v in va})})
        report = (f"{self.key}: de novo loss of function or deletion of {g1} (haploinsufficiency; missense harmless), "
                  f"and de novo gain-of-function missense at hotspot positions {sorted(hot)} of {g2} (its loss of "
                  f"function harmless). Mosaics are affected from about {thr:.2f} of reads; low-level mosaic parents "
                  "are healthy but can pass the variant on in full.")
        return {p: {"disease": calls[p]} for p in ho}, report
