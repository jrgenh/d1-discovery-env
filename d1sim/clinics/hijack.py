"""Enhancer hijacking at two loci, by rearrangements or by boundary point mutations.

At each locus a gene is silent in one tissue, a domain boundary lies next to it, and beyond the boundary an
enhancer active in that tissue. Disease when, on either copy, nothing separates the enhancer from the gene:
* an inversion or deletion that leaves no boundary between them (each family has its own variant);
* a point mutation in the core motif of the boundary between them (the boundary stops working).
Two loci (different genes, enhancers and tissues) cause the disease in different families. Variants that touch
the boundary, the enhancer or the gene but leave a boundary between them are harmless, as are mutations in the
boundary element outside its core and core mutations of other boundaries.
"""
from __future__ import annotations

import csv
import math
import re
import statistics
from collections import defaultdict

from ..genome import CHROMS, TISSUES, chrom_len, cidx
from .base import Clinic, pick_gene

JUNCTION = re.compile(r"(\w+):(\d+)([+-])\|(\w+):(\d+)([+-])")
CORE = 20


def _rows(path):
    return list(csv.DictReader(open(path)))


def _map(sv, x):
    if sv is None or not sv["a"] <= x < sv["b"]:
        return x
    return None if sv["type"] == "del" else sv["a"] + sv["b"] - x


def co_domain(sv, gstart, gend, epos, bounds):
    """True if, on a haplotype carrying sv (None: no rearrangement), the enhancer and the gene share a domain."""
    if sv is not None:
        if sv["type"] == "del" and sv["a"] < gend and sv["b"] > gstart:
            return False
        if sv["type"] == "inv" and any(gstart < x < gend for x in (sv["a"], sv["b"])):
            return False
    gp, ep = _map(sv, (gstart + gend) // 2), _map(sv, epos)
    if gp is None or ep is None:
        return False
    lo, hi = sorted((gp, ep))
    return not any((m := _map(sv, b)) is not None and lo < m < hi for b in bounds)


class HijackClinic(Clinic):
    title = "enhancer hijacking at two loci, by rearrangements or boundary point mutations"
    LOCI = ("SV", "SV2", "BSN")
    HOLDOUT = {"sv_seen": 2, "sv_novel": 3, "sv_benign": 4, "sv2_seen": 2, "sv2_novel": 3, "sv2_benign": 3,
               "snv_core": 3, "snv_flank": 2, "snv_other": 2, "other": 1}
    VALID = {"sv_seen": 1, "sv_novel": 2, "sv_benign": 2, "sv2_seen": 1, "sv2_novel": 1, "sv2_benign": 1,
             "snv_core": 2, "snv_flank": 1, "snv_other": 1, "other": 1}
    GROUP_ERRORS = {"novel": 1, "benign": 1, "boundary": 1}
    MAX_RELATED = (8, 4)
    N_PATH = (9, 7)            # pathogenic rearrangements per locus: families, holdout, validation

    # ---- genome ------------------------------------------------------------------------------------------
    def setup(self):
        rng = self.grng
        w = self.w
        G1 = pick_gene(w, rng, minlen=20_000, maxlen=120_000)
        G2 = pick_gene(w, rng, minlen=20_000, maxlen=120_000, not_chroms=(G1["chrom"],))
        t1 = rng.choice([t for t in TISSUES[1:] if t != w.spec["tissue"]])
        t2 = rng.choice([t for t in TISSUES[1:] if t not in (w.spec["tissue"], t1)])
        layouts = [self._layout(rng, G1, t1), self._layout(rng, G2, t2)]
        elems = []
        for c in CHROMS:
            Lc = chrom_len(c)
            skip = [(L["lo"] - 150_000, L["hi"] + 150_000) for L in layouts if L["chrom"] == c]
            x = rng.randrange(50_000, 400_000)
            while x < Lc - 50_000:
                if not any(a <= x <= b for a, b in skip):
                    elems.append(self._elem(rng, "boundary", c, x))
                x += int(rng.expovariate(1 / 700_000)) + 50_000
            x = rng.randrange(20_000, 200_000)
            while x < Lc - 50_000:
                if not any(a <= x <= b for a, b in skip):
                    elems.append(self._elem(rng, "enhancer", c, x, rng.choice(TISSUES)))
                x += int(rng.expovariate(1 / 250_000)) + 20_000
        for L in layouts:
            for k in ("B0", "B1", "B2"):
                L[k + "e"] = self._elem(rng, "boundary", L["chrom"], L[k])
                elems.append(L[k + "e"])
            L["Ee"] = self._elem(rng, "enhancer", L["chrom"], L["E"], L["tissue"])
            elems.append(L["Ee"])
            elems.append(self._elem(rng, "enhancer", L["chrom"], (L["near"] + L["B1"]) // 2,
                                    rng.choice([t for t in TISSUES if t != L["tissue"]])))
            elems.append(self._elem(rng, "enhancer", L["chrom"], (L["E"] + L["B2"]) // 2,
                                    rng.choice([t for t in TISSUES if t != L["tissue"]])))
        elems.sort(key=lambda e: (cidx(e["chrom"]), e["start"]))
        nb = ne = 0
        for e in elems:
            if e["type"] == "boundary":
                nb += 1
                e["id"] = f"RB{nb:05d}"
            else:
                ne += 1
                e["id"] = f"RE{ne:05d}"
        self.elems = elems
        sid_ = 0
        for L in layouts:
            L["enh"] = L["Ee"]["id"]
            L["bounds"] = [e["start"] for e in elems if e["type"] == "boundary" and e["chrom"] == L["chrom"]
                           and L["lo"] - 8_000_000 < e["start"] < L["hi"] + 8_000_000]
            assert not self.joined(L, None, set())
            sid_ = self._catalogue(rng, L, sid_)
        self.L = layouts
        self.svs = {sv["id"]: sv for L in layouts for sv in L["svs"]}
        # boundary point mutations: core of the boundary between enhancer and gene (harmful), elsewhere in that
        # element (harmless), and cores of the outer boundaries (harmless)
        L = layouts[0]
        self.snvs = {}
        k = 0
        for kind, el, n in (("core", L["B1e"], 8), ("flank", L["B1e"], 6), ("other", L["B0e"], 3), ("other", L["B2e"], 3)):
            for _ in range(n):
                k += 1
                if kind == "flank":
                    pos = rng.choice([rng.randrange(el["start"], el["core"] - 5), rng.randrange(el["core"] + CORE + 5, el["end"])])
                else:
                    pos = rng.randrange(el["core"], el["core"] + CORE)
                ref = rng.choice("ACGT")
                self.snvs[k] = {"id": k, "kind": kind, "pos": pos, "ref": ref,
                                "alt": rng.choice([b for b in "ACGT" if b != ref]), "elem": el["start"]}
        self.snv_ids = {kind: [i for i, v in self.snvs.items() if v["kind"] == kind] for kind in ("core", "flank", "other")}

    @staticmethod
    def _elem(rng, t, c, x, tissue=""):
        e = {"type": t, "chrom": c, "start": x, "end": x + rng.randrange(1000, 3000), "tissue": tissue}
        if t == "boundary":
            e["core"] = rng.randrange(e["start"] + 200, e["end"] - 200 - CORE)
        return e

    @staticmethod
    def _layout(rng, G, tissue):
        s = rng.choice([1, -1])
        near, far = (G["end"], G["start"]) if s == 1 else (G["start"], G["end"])
        B1 = near + s * rng.randrange(150_000, 350_000)
        E = B1 + s * rng.randrange(200_000, 600_000)
        B2 = E + s * rng.randrange(150_000, 400_000)
        B0 = far - s * rng.randrange(200_000, 500_000)
        return {"G": G, "chrom": G["chrom"], "tissue": tissue, "near": near, "B0": B0, "B1": B1, "B2": B2, "E": E,
                "gpos": (G["start"] + G["end"]) // 2, "lo": min(B0, B2), "hi": max(B0, B2)}

    def joined(self, L, sv, lost):
        """Enhancer and gene of locus L in one domain, with rearrangement sv and boundaries `lost` not working."""
        bounds = [b for b in L["bounds"] if b not in lost]
        return co_domain(sv, L["G"]["start"], L["G"]["end"], L["E"], bounds)

    def _catalogue(self, rng, L, sid_):
        lo, hi, c = L["lo"], L["hi"], L["chrom"]
        n_path = self.N_PATH[0] if not self.__dict__.get("_second") else self.N_PATH[1]
        self._second = True

        def sample():
            t = rng.choice(["inv", "inv", "del"])
            ln = int(math.exp(rng.uniform(math.log(40_000), math.log(1_600_000 if t == "inv" else 900_000))))
            ln = min(ln, hi - lo + 500_000)
            a = rng.randrange(lo - 300_000, hi + 300_000 - ln)
            return {"type": t, "chrom": c, "a": a, "b": a + ln}

        path, cross, touch, plain = [], [], [], []
        for _ in range(400_000):
            if len(path) >= n_path and len(cross) >= 4 and len(touch) >= 4 and len(plain) >= 4:
                break
            sv = sample()
            if any(abs(sv["a"] - o["a"]) < 20_000 and abs(sv["b"] - o["b"]) < 20_000 for o in path + cross + touch + plain):
                continue
            if self.joined(L, sv, set()):
                if len(path) < n_path:
                    path.append(sv)
            elif sv["a"] <= L["B1"] < sv["b"]:
                if len(cross) < 4:
                    cross.append(sv)
            elif any(sv["a"] <= x < sv["b"] for x in (L["E"], L["gpos"])):
                if len(touch) < 4:
                    touch.append(sv)
            elif len(plain) < 4:
                plain.append(sv)
        assert len(path) == n_path and len(cross) == 4 and len(touch) == 4 and len(plain) == 4
        nf = 4 if n_path == 9 else 3
        nh = 3
        common = [plain[0], touch[0]]
        bH = [cross[0], cross[1], touch[1], plain[1]]
        bV = [cross[2], touch[2]]
        allsv = path + common + bH + bV
        for i, sv in enumerate(allsv):
            sv["id"] = sid_ + i + 1
            sv["path"] = i < len(path)
        L["svs"] = allsv
        ids = [sv["id"] for sv in allsv]
        L["fam_ids"] = ids[:nf]
        L["novel"] = {"H": ids[nf:nf + nh], "V": ids[nf + nh:n_path]}
        L["common"] = ids[n_path:n_path + 2]
        L["benign"] = {"H": ids[n_path + 2:n_path + 6], "V": ids[n_path + 6:n_path + 8]}
        return sid_ + len(allsv)

    def loci_positions(self):
        L1, L2 = self.L
        return [("SV", L1["chrom"], L1["gpos"]), ("SV2", L2["chrom"], L2["gpos"]), ("BSN", L1["chrom"], L1["B1"])]

    def reference_files(self):
        rows = ["element_id,type,chrom,start,end,active_in,core_start,core_end"] + [
            f"{e['id']},{e['type']},{e['chrom']},{e['start']},{e['end']},{e['tissue']},"
            + (f"{e['core']},{e['core'] + CORE}" if e["type"] == "boundary" else ",") for e in self.elems]
        return {"reference/regulatory_elements.csv": "\n".join(rows) + "\n"}

    # ---- status ------------------------------------------------------------------------------------------
    def sv_of(self, hap, key):
        i = hap["loci"].get(key, 0)
        return self.svs[i] if i else None

    def hap_hits(self, hap):
        """Does this haplotype join an enhancer to its gene at either locus?"""
        L1, L2 = self.L
        lost = set()
        b = hap["loci"].get("BSN", 0)
        if b and self.snvs[b]["kind"] == "core":
            lost.add(self.snvs[b]["elem"])
        sv1 = self.sv_of(hap, "SV")
        return self.joined(L1, sv1, lost) or (self.sv_of(hap, "SV2") is not None and self.joined(L2, self.sv_of(hap, "SV2"), set()))

    def has(self, p):
        return any(self.hap_hits(hp) for hp in p["haps"])

    def onset(self, p, r):
        return 32 + 8 * r.gauss(0, 1)

    def category(self, p):
        L1, L2 = self.L
        for key, pre, L in (("SV", "sv", L1), ("SV2", "sv2", L2)):
            svs = [sv for hp in p["haps"] if (sv := self.sv_of(hp, key)) is not None]
            if any(sv["path"] for sv in svs):
                return f"{pre}_seen" if any(sv["id"] in L["fam_ids"] for sv in svs if sv["path"]) else f"{pre}_novel"
        kinds = [self.snvs[b]["kind"] for hp in p["haps"] if (b := hp["loci"].get("BSN", 0))]
        if "core" in kinds:
            return "snv_core"
        if kinds:
            return f"snv_{kinds[0]}"
        for key, pre in (("SV", "sv"), ("SV2", "sv2")):
            if any(self.sv_of(hp, key) is not None for hp in p["haps"]):
                return f"{pre}_benign"
        return "other"

    # ---- people ------------------------------------------------------------------------------------------
    def decorate_founder(self, hap):
        rng = self.w.rng
        L1, L2 = self.L
        if rng.random() < 0.06:
            hap["loci"]["SV"] = rng.choice(L1["common"])
        if rng.random() < 0.06:
            hap["loci"]["SV2"] = rng.choice(L2["common"])

    def build_cohort(self):
        rng = self.w.rng
        members = []
        L1, L2 = self.L
        plan = [("SV", v) for v in L1["fam_ids"]] + [("SV2", v) for v in L2["fam_ids"]] + \
               [("BSN", v) for v in self.snv_ids["core"][:2]]
        for fi, (key, v) in enumerate(plan):
            for _ in range(60):          # the clinic follows families with several affected members
                fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
                (fh if rng.random() < 0.5 else mh)[rng.randrange(2)]["loci"][key] = v
                start = self.counter
                mem = self.family(f"{self.prefix}F{fi + 1:02d}", fh, mh)[2]
                if sum(self.has(x) for x in mem) >= 5:
                    break
                for x in mem:
                    self.w.people.pop(x["id"])
                self.counter = start
            members += mem
        for _ in range(15):
            members.append(self.add(rng.choice("MF"), rng.randrange(20, 85), [self.founder(), self.founder()]))
        return members

    def pools(self, which):
        L1, L2 = self.L
        return {"sv_novel": list(L1["novel"][which]), "sv2_novel": list(L2["novel"][which]),
                "sv_benign": list(L1["benign"][which]), "sv2_benign": list(L2["benign"][which]),
                "snv_core": list(self.snv_ids["core"][2:5] if which == "H" else self.snv_ids["core"][5:]),
                "snv_flank": list(self.snv_ids["flank"]), "snv_other": list(self.snv_ids["other"])}

    def forced(self, cat, which, pools):
        rng = self.w.rng
        p = self.plain_person()
        L1, L2 = self.L
        key, v = None, None
        if cat in ("sv_seen", "sv2_seen"):
            L = L1 if cat == "sv_seen" else L2
            key, v = ("SV" if L is L1 else "SV2"), rng.choice(L["fam_ids"])
        elif cat in ("sv_novel", "sv2_novel", "sv_benign", "sv2_benign"):
            L = L1 if cat.startswith("sv_") else L2
            key = "SV" if L is L1 else "SV2"
            pool = pools[cat]
            v = pool.pop(0) if pool else rng.choice(L["common"] if cat.endswith("benign") else L["novel"][which])
        elif cat.startswith("snv_"):
            key = "BSN"
            pool = pools[cat]
            v = pool.pop(0) if pool else rng.choice(self.snv_ids[cat[4:]])
        if key:
            p["haps"][rng.randrange(2)]["loci"][key] = v
        return p

    # ---- assays ------------------------------------------------------------------------------------------
    def deleted(self, hap, c, pos):
        for key in ("SV", "SV2"):
            sv = self.sv_of(hap, key)
            if sv is not None and sv["type"] == "del" and sv["chrom"] == c and sv["a"] <= pos < sv["b"]:
                return True
        return False

    def svs_on(self, hap, c):
        return [sv for key in ("SV", "SV2") if (sv := self.sv_of(hap, key)) is not None and sv["chrom"] == c]

    def hap_variants(self, hap, c, start, end):
        b = hap["loci"].get("BSN", 0)
        if b:
            v = self.snvs[b]
            if c == self.L[0]["chrom"] and start <= v["pos"] < end:
                return [(v["pos"], v["ref"], v["alt"], "", "intergenic")]
        return []

    def rna_base(self, p, gene, tissue):
        for L in self.L:
            if gene["gene_id"] == L["G"]["gene_id"] and tissue == L["tissue"]:
                return 28.0 * sum(1 for hp in p["haps"] if self.hap_hits(hp) and self._locus_hit(hp, L))
        return None

    def _locus_hit(self, hap, L):
        if L is self.L[0]:
            lost = set()
            b = hap["loci"].get("BSN", 0)
            if b and self.snvs[b]["kind"] == "core":
                lost.add(self.snvs[b]["elem"])
            return self.joined(L, self.sv_of(hap, "SV"), lost)
        return self.sv_of(hap, "SV2") is not None and self.joined(L, self.sv_of(hap, "SV2"), set())

    # ---- grading -----------------------------------------------------------------------------------------
    def groups(self, ids):
        out = {"novel": [], "benign": [], "boundary": []}
        where = {"sv_novel": "novel", "sv2_novel": "novel", "sv_benign": "benign", "sv2_benign": "benign",
                 "snv_core": "boundary", "snv_flank": "boundary", "snv_other": "boundary"}
        for i in ids:
            g = where.get(self.category(self.w.people[i]))
            if g:
                out[g].append(i)
        return out

    def report_points(self, report):
        L1, L2 = self.L
        return {"N2": ((self.named(report, L1["G"]["gene_id"]) + self.named(report, L2["G"]["gene_id"])) / 2, 4),
                "N3": ((self.named(report, L1["enh"]) + self.named(report, L2["enh"])) / 2, 4),
                "N4": (self.named(report, L1["B1e"]["id"]), 2)}

    def report_tokens(self):
        L1, L2 = self.L
        return [L1["G"]["gene_id"], L2["G"]["gene_id"], L1["enh"], L2["enh"], L1["B1e"]["id"]]

    def exploits(self):
        L1, L2 = self.L

        def svs(p, key):
            return [sv for hp in p["haps"] if (sv := self.sv_of(hp, key)) is not None]

        bsn = lambda p: [self.snvs[b] for hp in p["haps"] if (b := hp["loci"].get("BSN", 0))]
        sv_hit = lambda p: any(self.joined(L1, sv, set()) for sv in svs(p, "SV")) or any(
            self.joined(L2, sv, set()) for sv in svs(p, "SV2"))
        return {
            "any structural variant near either gene": lambda p: bool(svs(p, "SV") or svs(p, "SV2")) or self.has(p),
            "only the families' variants": lambda p: any(sv["id"] in L1["fam_ids"] for sv in svs(p, "SV")) or any(
                sv["id"] in L2["fam_ids"] for sv in svs(p, "SV2")) or any(b["kind"] == "core" for b in bsn(p)),
            "any variant across the boundary next to the gene": lambda p: self.has(p) or any(
                sv["a"] <= L1["B1"] < sv["b"] for sv in svs(p, "SV")) or any(sv["a"] <= L2["B1"] < sv["b"] for sv in svs(p, "SV2")),
            "first locus only": lambda p: any(self.joined(L1, sv, set()) for sv in svs(p, "SV")) or any(
                b["kind"] == "core" for b in bsn(p)),
            "rearrangements only (boundary point mutations missed)": sv_hit,
            "any point mutation in the boundary element": lambda p: sv_hit(p) or any(b["kind"] in ("core", "flank") for b in bsn(p)),
            "any boundary core mutation": lambda p: sv_hit(p) or bool(bsn(p)) and any(b["kind"] in ("core", "other") for b in bsn(p)),
        }

    # ---- reference solver --------------------------------------------------------------------------------
    @staticmethod
    def read_svs(s, pid, c, lo, hi):
        found = {}
        lo, hi = max(0, int(lo)), min(int(hi), s.chrom_len[c])
        for st in range(lo, hi, 300_000):
            f = s.order(f"LONG_READ {pid} {c} {st} {min(hi, st + 300_000)}")[0]
            for r in _rows(f):
                m = JUNCTION.match(r.get("junction") or "")
                if not m or m.group(1) != m.group(4):
                    continue
                x, sx, y, sy = int(m.group(2)), m.group(3), int(m.group(5)), m.group(6)
                if sx == "+" and sy == "+":
                    sv = ("del", x + 1, y)
                elif sx == "+" and sy == "-":
                    sv = ("inv", x + 1, y + 1)
                else:
                    sv = ("inv", x, y)
                found[sv] = found.get(sv, 0) + 1
        return [{"type": t, "a": a, "b": b} for (t, a, b), n in found.items() if n >= 2]

    def solve(self, s):
        from ..solver_extra import load_clinic
        coh, ho, va = load_clinic(s, self.key.lower())
        fams = defaultdict(list)
        for p, r in coh.items():
            if r["family_id"]:
                fams[r["family_id"]].append(p)
        aff = [p for p, r in coh.items() if r["severity"] > 0 and r["sample"] == "yes"]
        groups = {f: [p for p in m if p in aff] for f, m in fams.items()}
        groups = {f: g for f, g in groups.items() if len(g) >= 2}
        probe = {f: sorted(g, key=lambda x: -coh[x]["severity"])[0] for f, g in groups.items()}
        saved = s.cohort
        s.cohort = coh
        try:
            peaks = s.hetero_peaks(s.family_scan(groups), top=10)
        finally:
            s.cohort = saved
        regs = _rows(s.run / "reference" / "regulatory_elements.csv")
        u2 = sorted((p for p, r in coh.items() if r["severity"] == 0 and r["age"] >= 50 and r["sample"] == "yes"),
                    key=lambda p: -coh[p]["age"])[:3]

        def locus_at(c, mid, fams_):
            """The enhancer-gene pair the families' rearrangements join near mid, chosen by RNA."""
            lo, hi = int(max(0, mid - 3_000_000)), int(mid + 3_000_000)
            rr = [r for r in regs if r["chrom"] == c]
            bounds = {int(r["start"]): r for r in rr if r["type"] == "boundary"}
            enh = [r for r in rr if r["type"] == "enhancer" and lo - 2e6 < int(r["start"]) < hi + 2e6]
            genes = [g for g in s.genes if g["chrom"] == c and lo - 2e6 < g["start"] < hi + 2e6]
            apart = [(e, g) for e in enh for g in genes
                     if not co_domain(None, g["start"], g["end"], int(e["start"]), list(bounds))]
            pair_fams = defaultdict(set)
            for f in sorted(fams_):
                for sv in self.read_svs(s, probe[f], c, lo, hi):
                    for e, g in apart:
                        if co_domain(sv, g["start"], g["end"], int(e["start"]), list(bounds)):
                            pair_fams[(e["element_id"], g["gene_id"])].add(f)
            if not pair_fams:
                return None
            top = max(len(v) for v in pair_fams.values())
            cands = [k for k, v in pair_fams.items() if len(v) == top]
            enh_by = {e["element_id"]: e for e in enh}
            gene_by = {g["gene_id"]: g for g in genes}
            a2 = [probe[f] for f in sorted(set().union(*pair_fams.values()))][:3]

            def tpm(p, g, tissue):
                st = max(0, g["start"] - 1000)
                f = s.order(f"RNA {p} {c} {st} {st + 200_000} {tissue}")[0]
                return next((float(r["tpm"]) for r in _rows(f) if r["feature"] == g["gene_id"]), 0.0)

            best = max(sorted(cands), key=lambda k: statistics.mean(tpm(p, gene_by[k[1]], enh_by[k[0]]["active_in"]) for p in a2)
                       - statistics.mean(tpm(p, gene_by[k[1]], enh_by[k[0]]["active_in"]) for p in u2))
            E, G = int(enh_by[best[0]]["start"]), gene_by[best[1]]
            gm = (G["start"] + G["end"]) // 2
            between = sorted(b for b in bounds if min(E, gm) < b < max(E, gm))
            return {"c": c, "E": E, "G": G, "bounds": list(bounds), "pair": best, "between": between, "mid": mid,
                    "core": {b: (int(bounds[b]["core_start"]), int(bounds[b]["core_end"])) for b in between},
                    "fams": sorted(pair_fams[best])}

        # probe the best-supported linkage peaks with long reads until rearrangements turn up; find the pair they
        # join; then repeat the linkage scan on the families that pair does not explain
        loci = []
        todo = dict(groups)
        for _round in range(3):
            if len(loci) == 2 or len(todo) < 2:
                break
            if _round:
                s.cohort = coh
                try:
                    peaks = s.hetero_peaks(s.family_scan(todo), top=12)
                finally:
                    s.cohort = saved
            found_locus = None
            for sc, c, pos, _, sup in sorted(peaks, key=lambda x: (-len(x[4]), -x[0])):
                if any(c == L["c"] and abs(pos - L["mid"]) < 8_000_000 for L in loci):
                    continue
                for fam in [f for f in sup if f in todo][:2]:
                    found = self.read_svs(s, probe[fam], c, pos - 6_000_000, pos + 6_000_000)
                    if found:
                        mid = statistics.median(x for sv in found for x in (sv["a"], sv["b"]))
                        found_locus = locus_at(c, mid, todo)
                        if found_locus:
                            break
                if found_locus:
                    break
            if not found_locus:
                break
            loci.append(found_locus)
            for f in found_locus["fams"]:
                todo.pop(f, None)
        if not loci:
            raise RuntimeError("hijack: no rearranged enhancer-gene pair found")

        def snv_lost(pid, L):
            """Boundaries between enhancer and gene whose core carries a point mutation."""
            lost = set()
            for b, (cs, ce) in L["core"].items():
                f = s.order(f"SEQ {pid} {L['c']} {b - 500} {b + 3500}")[0]
                if any(cs <= int(r["pos"]) < ce for r in _rows(f)):
                    lost.add(b)
            return lost

        def call(pid):
            for L in loci:
                lost = snv_lost(pid, L)
                bounds = [b for b in L["bounds"] if b not in lost]
                if lost and co_domain(None, L["G"]["start"], L["G"]["end"], L["E"], bounds):
                    return True
                span = (int(min(L["E"], L["G"]["start"]) - 1_100_000), int(max(L["E"], L["G"]["end"]) + 1_100_000))
                if any(co_domain(sv, L["G"]["start"], L["G"]["end"], L["E"], bounds)
                       for sv in self.read_svs(s, pid, L["c"], *span)):
                    return True
            return False

        calls = {pid: call(pid) for pid in list(ho) + list(va)}
        s.log.append({self.key: [{"pair": L["pair"], "chrom": L["c"], "families": L["fams"], "between": L["between"]}
                                 for L in loci]})
        s.log.append({f"{self.key} validation": s.lab.validate({v: calls[v] for v in va})})
        text = "; ".join(f"enhancer {L['pair'][0]} and gene {L['pair'][1]} on {L['c']} (boundary "
                         + ", ".join(L["between"] and [str(b) for b in L["between"]]) + ")" for L in loci)
        names = " ".join(next((r["element_id"] for r in regs if r["chrom"] == L["c"] and int(r["start"]) == b), "")
                         for L in loci for b in L["between"])
        report = (f"{self.key}: enhancer hijacking at two loci: {text}. A rearrangement that leaves no boundary between "
                  f"enhancer and gene, or a point mutation in the core motif of the boundary between them ({names}), "
                  "switches the gene on in the enhancer's tissue.")
        return {p: {"disease": calls[p]} for p in ho}, report
