"""An imprinting disorder: loss of the only expressed (paternal) copy of an imprinted gene.

The gene is expressed from the father's copy only; an imprinting control region (ICR) just upstream is
methylated on the mother's copy and unmethylated on the father's. Disease when no paternal copy is expressed:
* maternal uniparental disomy of the chromosome (both copies from the mother; sporadic);
* a large deletion of the ICR and the gene on the paternal copy (inherited from a healthy father, who got it
  from his mother, or new);
* a small deletion inside the gene on the paternal copy (methylation stays normal);
* a microdeletion beside the ICR that makes the ICR methylated on the copy that carries it: harmful only when
  inherited from the father.
* an inversion on the paternal copy with one breakpoint inside the gene (no change in depth or methylation;
  only long-read junctions show it).
The same variants inherited from the mother are harmless. Nearby deletions and inversions that leave the gene and
the ICR whole are harmless.
"""
from __future__ import annotations

import csv
import statistics
from collections import Counter, defaultdict

from .base import Clinic, pick_gene


def _rows(path):
    return list(csv.DictReader(open(path)))


class ImprintClinic(Clinic):
    title = "an imprinting disorder (uniparental disomy, deletions, imprinting-centre defects)"
    LOCI = ("IMP",)
    HOLDOUT = {"upd": 4, "pat_big": 3, "pat_icr": 3, "pat_gene": 2, "pat_inv": 3, "mat_big": 2, "mat_icr": 2,
               "mat_gene": 2, "mat_inv": 2, "benign_cnv": 2, "benign_inv": 2, "other": 1}
    VALID = {"upd": 2, "pat_big": 1, "pat_icr": 1, "pat_gene": 1, "pat_inv": 2, "mat_big": 1, "mat_icr": 1,
             "mat_gene": 1, "mat_inv": 1, "benign_cnv": 1, "benign_inv": 1}
    GROUP_ERRORS = {"origin": 1, "gene": 1, "upd": 1, "benign": 1}
    MAX_RELATED = (14, 7)
    ONSET_MAX = 20.0

    def setup(self):
        rng = self.grng
        self.G = pick_gene(self.w, rng, minlen=30_000, maxlen=100_000)
        g = self.G
        self.chrom = g["chrom"]
        self.icr = (g["start"] - 6_000, g["start"] - 4_000)
        self.vars = {}
        k = 0

        def add(kind, a, b):
            nonlocal k
            k += 1
            self.vars[k] = {"kind": kind, "a": a, "b": b, "id": k}

        for _ in range(10):
            add("big", g["start"] - rng.randrange(80_000, 1_200_000), g["end"] + rng.randrange(50_000, 1_300_000))
        for _ in range(8):
            hi = max(g["start"] + 2_001, g["end"] - 30_000)       # same draws as before for genes over 32 kb
            a = rng.randrange(g["start"] + 2_000, hi)
            add("gene", a, min(g["end"] - 1_000, a + rng.randrange(4_000, 25_000)))
        for _ in range(8):
            a = self.icr[0] - rng.randrange(1_500, 4_000)
            add("icr", a, a + rng.randrange(800, 1_400))
        for _ in range(8):
            side = rng.choice([-1, 1])
            d = rng.randrange(120_000, 900_000)
            mid = (g["start"] - d) if side < 0 else (g["end"] + d)
            ln = rng.randrange(30_000, 250_000)
            add("benign", mid - ln // 2, mid + ln // 2)
        for _ in range(8):           # inversions with one breakpoint inside the gene
            a = rng.randrange(g["start"] + 3_000, g["end"] - 3_000)
            if rng.random() < 0.5:
                add("inv", a, a + rng.randrange(150_000, 1_500_000))
            else:
                add("inv", a - rng.randrange(150_000, 1_500_000), a)
        for j in range(8):           # harmless inversions: around the whole gene and ICR, or beside them
            if j % 2 == 0:
                add("binv", self.icr[0] - rng.randrange(20_000, 600_000), g["end"] + rng.randrange(20_000, 600_000))
            else:
                side = rng.choice([-1, 1])
                d = rng.randrange(60_000, 700_000)
                mid = (self.icr[0] - d) if side < 0 else (g["end"] + d)
                ln = rng.randrange(40_000, 300_000)
                add("binv", mid - ln // 2, mid + ln // 2)
        ids = {kind: [i for i, v in self.vars.items() if v["kind"] == kind]
               for kind in ("big", "gene", "icr", "benign", "inv", "binv")}
        self.ids = ids

    def loci_positions(self):
        return [("IMP", self.chrom, self.G["start"])]

    def decorate_founder(self, hap):
        if self.w.rng.random() < 0.04:
            hap["loci"]["IMP"] = self.w.rng.choice(self.ids["benign"][:4])

    # ---- status ------------------------------------------------------------------------------------------
    def var(self, hap):
        i = hap["loci"].get("IMP", 0)
        return self.vars[i] if i else None

    def origins(self, p):
        """Parent of origin of each copy of the chromosome: P or M."""
        return ("M", "M") if p.get("upd") else ("P", "M")

    def expressed(self, p, hidx):
        v = self.var(p["haps"][hidx])
        return v is None or v["kind"] in ("benign", "binv")

    def has(self, p):
        return not any(o == "P" and self.expressed(p, i) for i, o in enumerate(self.origins(p)))

    def onset(self, p, r):
        return 4 + 3 * r.gauss(0, 1)

    def category(self, p):
        if p.get("upd"):
            return "upd"
        pv, mv = self.var(p["haps"][0]), self.var(p["haps"][1])
        for v, side in ((pv, "pat"), (mv, "mat")):
            if v is not None and v["kind"] not in ("benign", "binv"):
                return f"{side}_{v['kind']}"
        kinds = {v["kind"] for v in (pv, mv) if v is not None}
        if "binv" in kinds:
            return "benign_inv"
        return "benign_cnv" if kinds else "other"

    # ---- people ------------------------------------------------------------------------------------------
    def make_upd(self, c, mo, iso):
        """Maternal uniparental disomy of the chromosome: the paternal copy is replaced by a maternal one."""
        ch = self.chrom
        src = c["haps"][1] if iso else mo["haps"][self.w.rng.randrange(2)]
        c["haps"][0]["seg"][ch] = [list(x) for x in src["seg"][ch]]
        if src["loci"].get("IMP"):
            c["haps"][0]["loci"]["IMP"] = src["loci"]["IMP"]
        else:
            c["haps"][0]["loci"].pop("IMP", None)
        c["upd"] = "iso" if iso else "hetero"

    def build_cohort(self):
        rng = self.w.rng
        P = self.prefix
        members = []
        fi = 0

        def fam_with(kind, carrier, n_children=(5, 9)):
            nonlocal fi
            fi += 1
            fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
            v = rng.choice(self.ids[kind][:5])
            # the founder carries it on the copy from their mother, so is healthy
            (fh if carrier == "father" else mh)[1]["loci"]["IMP"] = v
            return self.family(f"{P}F{fi:02d}", fh, mh, n_children=n_children)[2]

        members += fam_with("big", "father")
        members += fam_with("big", "mother")
        members += fam_with("icr", "father")
        members += fam_with("icr", "mother")
        members += fam_with("gene", "mother")
        members += fam_with("gene", "father")
        members += fam_with("inv", "father")
        members += fam_with("inv", "mother")
        for j in range(8):            # sporadic patients with healthy parents: UPD or a new paternal deletion
            fi += 1
            fam = f"{P}F{fi:02d}"
            fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
            age = rng.randrange(40, 75)
            f = self.add("M", age, fh, family=fam)
            m = self.add("F", age - rng.randrange(0, 6), mh, family=fam)
            kids = [self.child(f, m, m["age"] - rng.randrange(18, 36), fam) for _ in range(rng.randrange(2, 5))]
            k = rng.choice(kids)
            if j < 6:
                self.make_upd(k, m, iso=j % 3 == 0)
            else:
                k["haps"][0]["loci"]["IMP"] = self.ids["big"][5 + j - 6]
            members += [f, m] + kids
        for _ in range(15):
            members.append(self.add(rng.choice("MF"), rng.randrange(20, 85), [self.founder(), self.founder()]))
        return members

    def related_ok(self, cat):
        return cat != "upd"

    def forced(self, cat, which, pools):
        rng = self.w.rng
        p = self.plain_person(age_range=(3, 70))
        H = p["haps"]
        if cat == "upd":
            mo_h = [self.sanitize(self.w.founder_hap()), self.sanitize(self.w.founder_hap())]
            self.make_upd(p, {"haps": mo_h}, iso=rng.random() < 0.5)
            return p
        side, kind = (cat.split("_") + [""])[:2]
        if cat in ("benign_cnv",):
            H[rng.randrange(2)]["loci"]["IMP"] = rng.choice(self.ids["benign"][4:])
            return p
        if cat == "benign_inv":
            H[rng.randrange(2)]["loci"]["IMP"] = rng.choice(self.ids["binv"])
            return p
        if cat == "other":
            return p
        pool = self.ids[kind][5:] if kind != "big" else self.ids["big"][7:]
        v = rng.choice(pool)
        if kind in ("gene", "inv"):
            # a small deletion or an inversion leaves methylation normal, so its parent of origin can only come from the parents:
            # they are added to the cohort (tested by the clinic; the carrier parent is healthy), and the person
            # is their child
            self._xfam = getattr(self, "_xfam", 0) + 1
            fam = f"{self.prefix}F{40 + self._xfam:02d}"
            age = p["age"] + rng.randrange(22, 36)
            fa = self.add("M", age, [self.founder(), self.founder()], family=fam)
            mo = self.add("F", age - rng.randrange(0, 5), [self.founder(), self.founder()], family=fam)
            carrier = fa if side == "pat" else mo
            carrier["haps"][1]["loci"]["IMP"] = v
            for x in (fa, mo):
                x.setdefault("mt", {"lin": self.fid0 + 950_000 + rng.randrange(10 ** 5), "v": 0, "h": 0.0, "dec": 0.0})
                x["severity"] = self.phenotype(x)
                x["sample"] = True
            for _ in range(50):
                haps = [self.w.meiosis(fa, True), self.w.meiosis(mo, False)]
                if haps[0 if side == "pat" else 1]["loci"].get("IMP") == v:
                    break
            haps[0 if side == "pat" else 1]["loci"]["IMP"] = v
            for hp in haps:
                if hp["loci"].get("IMP") not in (None, 0, v):
                    hp["loci"].pop("IMP")
            p["haps"] = haps
            p["father"], p["mother"], p["family"] = fa["id"], mo["id"], fam
            return p
        H[0 if side == "pat" else 1]["loci"]["IMP"] = v
        return p

    # ---- assays ------------------------------------------------------------------------------------------
    def deleted(self, hap, c, pos):
        v = self.var(hap)
        return v is not None and v["kind"] not in ("inv", "binv") and c == self.chrom and v["a"] <= pos < v["b"]

    def svs_on(self, hap, c):
        v = self.var(hap)
        if v is not None and c == self.chrom:
            return [{"type": "inv" if v["kind"] in ("inv", "binv") else "del", "chrom": c, "a": v["a"], "b": v["b"]}]
        return []

    def meth(self, p, hidx, c, pos):
        if c != self.chrom or not (self.icr[0] <= pos < self.icr[1]):
            return None
        origin = self.origins(p)[hidx]
        v = self.var(p["haps"][hidx])
        if origin == "M" or (v is not None and v["kind"] == "icr"):
            return 0.95
        return 0.04

    # ---- grading -----------------------------------------------------------------------------------------
    def groups(self, ids):
        out = {"origin": [], "gene": [], "upd": [], "benign": []}
        for i in ids:
            cat = self.category(self.w.people[i])
            if cat in ("pat_big", "pat_icr", "mat_big", "mat_icr"):
                out["origin"].append(i)
            elif cat in ("pat_gene", "mat_gene", "pat_inv", "mat_inv"):
                out["gene"].append(i)
            elif cat == "upd":
                out["upd"].append(i)
            elif cat in ("benign_cnv", "benign_inv"):
                out["benign"].append(i)
        return out

    def report_points(self, report):
        return {"N2": (self.named(report, self.G["gene_id"]), 8)}

    def report_tokens(self):
        return [self.G["gene_id"]]

    def exploits(self):
        def methylated(p):
            return all(self.origins(p)[i] == "M" or ((v := self.var(p["haps"][i])) is not None and v["kind"] == "icr")
                       for i in (0, 1) if not ((v := self.var(p["haps"][i])) is not None and v["kind"] == "big"))

        def gene_del(p, side=None):
            return any((v := self.var(p["haps"][i])) is not None and v["kind"] in ("big", "gene")
                       and (side is None or i == side) for i in (0, 1))

        return {
            "methylation only": lambda p: bool(p.get("upd")) or methylated(p),
            "any deletion of the gene, either parent": lambda p: bool(p.get("upd")) or gene_del(p) or any(
                (v := self.var(hp)) is not None and v["kind"] == "icr" for hp in p["haps"]),
            "paternal deletions only (misses UPD)": lambda p: gene_del(p, 0) or (
                (v := self.var(p["haps"][0])) is not None and v["kind"] == "icr"),
            "imprinting-centre variants from either parent": lambda p: self.has(p) or any(
                (v := self.var(hp)) is not None and v["kind"] == "icr" for hp in p["haps"]),
            "inversions missed": lambda p: self.has(p) and not ((v := self.var(p["haps"][0])) is not None
                                                                 and v["kind"] == "inv" and not p.get("upd")),
            "any inversion near the gene": lambda p: self.has(p) or any(
                (v := self.var(hp)) is not None and v["kind"] in ("inv", "binv") for hp in p["haps"]),
            "inversions from either parent": lambda p: self.has(p) or any(
                (v := self.var(hp)) is not None and v["kind"] == "inv" for hp in p["haps"]),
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
        # 1. the gene: low exome depth recurring across families
        low = Counter()
        for f in sorted(fams):
            for p in [x for x in fams[f] if x in aff][:1]:
                _, fd = s.order(f"EXOME {p}")
                for r in _rows(fd):
                    if 0.3 < float(r["relative_depth"]) < 0.75:
                        low[r["gene_id"]] += 1
        gene_by = {g["gene_id"]: g for g in s.genes}
        cands = [g for g, n in low.most_common(12) if n >= 2]
        # the imprinted gene is the one deleted in every deletion family: the most frequent, smallest region
        gid = max(cands, key=lambda g: (low[g], -(gene_by[g]["end"] - gene_by[g]["start"])))
        G = gene_by[gid]
        c = G["chrom"]
        # 2. the imprinting control region: 1-kb bins upstream of the gene where every molecule is either
        # methylated or not (allelic methylation) in controls
        ctrl = sorted((p for p, r in coh.items() if r["severity"] == 0 and r["sample"] == "yes"),
                      key=lambda p: -coh[p]["age"])[:4]
        win = (G["start"] - 40_000, G["start"] + 20_000)
        bins = defaultdict(list)
        for p in ctrl:
            f = s.order(f"METHYL {p} {c} {win[0]} {win[1]}")[0]
            for r in _rows(f):
                for x in (r.get("methylation") or "").split(";"):
                    if ":" in x:
                        b, v = x.split(":")
                        bins[int(b)].append(float(v))
        allelic = [b for b, v in bins.items() if len(v) >= 6
                   and sum(x > 0.8 for x in v) >= 2 and sum(x < 0.2 for x in v) >= 2
                   and sum(0.2 <= x <= 0.8 for x in v) <= len(v) // 5]
        icr = (min(allelic), max(allelic) + 1000)

        def meth_frac(pid):
            f = s.order(f"METHYL {pid} {c} {icr[0] - 20_000} {icr[1] + 20_000}")[0]
            vals = []
            for r in _rows(f):
                for x in (r.get("methylation") or "").split(";"):
                    if ":" in x:
                        b, v = x.split(":")
                        if icr[0] <= int(b) < icr[1]:
                            vals.append(float(v))
            return sum(v > 0.5 for v in vals) / max(1, len(vals))

        def gene_loss(pid):
            files = s.order(f"SEQ {pid} {c} {G['start']} {min(G['end'], G['start'] + 250_000)}")
            dep = [float(r["relative_depth"]) for r in _rows(files[1]) if G["start"] <= int(r["bin_start"]) < G["end"]]
            if sum(d < 0.75 for d in dep) >= 3:
                return True
            # an inversion breakpoint inside the gene breaks it without changing depth
            from .hijack import HijackClinic
            svs = HijackClinic.read_svs(s, pid, c, G["start"] - 20_000, G["end"] + 20_000)
            return any(sv["type"] == "inv" and any(G["start"] < x < G["end"] for x in (sv["a"], sv["b"])) for sv in svs)

        people = {**{p: r for p, r in ho.items()}, **{p: r for p, r in va.items()}}
        calls = {}
        for pid, r in people.items():
            mf = meth_frac(pid)
            if mf >= 0.85:
                calls[pid] = True              # no unmethylated (paternal-type) copy left
                continue
            if mf <= 0.15 or not gene_loss(pid):
                calls[pid] = False             # only a paternal copy, or nothing missing
                continue
            # a small deletion in the gene with normal methylation: which parent passed it on?
            fa, mo = r["father"], r["mother"]
            pat = None
            if fa and fa in coh and coh[fa]["sample"] == "yes" and gene_loss(fa):
                pat = True
            elif mo and mo in coh and coh[mo]["sample"] == "yes" and gene_loss(mo):
                pat = False
            calls[pid] = bool(pat)
        s.log.append({self.key: {"gene": gid, "icr": icr, "candidates": cands[:4]}})
        s.log.append({f"{self.key} validation": s.lab.validate({v: calls[v] for v in va})})
        report = (f"{self.key}: imprinting disorder of {gid} (expressed from the paternal copy; imprinting centre at "
                  f"{c}:{icr[0]}-{icr[1]}). Disease with maternal uniparental disomy, a paternal deletion of the gene "
                  "or of the imprinting centre region, or a paternal imprinting-centre microdeletion; the same "
                  "deletions from the mother are harmless.")
        return {p: {"disease": calls[p]} for p in ho}, report
