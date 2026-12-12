"""A dosage disease: one intact copy of gene H is not enough (haploinsufficiency).

H lies some megabases from one end of its chromosome (chromosome a). A copy of H is lost through
* an unbalanced translocation: a child of a healthy balanced carrier of t(a;b) inherits the derivative a (which
  lacks the end of a beyond the breakpoint) without the derivative b (which carries it) - when the breakpoint
  lies between H and the centromere side, H is lost; when it lies beyond H, nothing is lost;
* a balanced translocation whose breakpoint on a falls inside H (carriers are affected);
* a deletion of all or part of H.
Harmless: balanced translocations elsewhere, the reciprocal unbalanced form (three copies of the end of a),
unbalanced forms whose breakpoint lies beyond H, deletions near H that leave it whole.
"""
from __future__ import annotations

import csv
from collections import defaultdict

from ..genome import CHROMS, chrom_len
from .base import Clinic, pick_gene


def _rows(path):
    return list(csv.DictReader(open(path)))


class DosageClinic(Clinic):
    title = "a dosage disease (translocations, gene-breaking breakpoints, deletions)"
    LOCI = ("TLA", "TLB", "DLH")
    HOLDOUT = {"unbal_prox": 3, "unbal_dist": 3, "recip": 3, "balanced": 3, "bal_brk": 3, "dcov": 2, "dpart": 2,
               "dnear": 3, "other": 1}
    VALID = {"unbal_prox": 2, "unbal_dist": 1, "recip": 1, "balanced": 2, "bal_brk": 1, "dcov": 1, "dpart": 1,
             "dnear": 2, "other": 1}
    GROUP_ERRORS = {"unbalanced": 1, "balanced": 1, "deletion": 1}
    MAX_RELATED = (6, 3)
    ONSET_MAX = 20.0

    def setup(self):
        rng = self.grng
        w = self.w
        for _ in range(60):
            H = pick_gene(w, rng, minlen=30_000, maxlen=110_000)
            L = chrom_len(H["chrom"])
            side = 1 if H["start"] > L / 2 else -1
            to_end = (L - H["end"]) if side > 0 else H["start"]
            nb = sorted(w.g.genes_in(H["chrom"], H["start"] - 1_500_000, H["end"] + 1_500_000), key=lambda g: g["start"])
            i = nb.index(H)
            if 7_000_000 <= to_end <= 40_000_000 and 0 < i < len(nb) - 1:
                break
        self.H, self.a, self.side, self.L = H, H["chrom"], side, L
        prev_g, next_g = nb[i - 1], nb[i + 1]
        others = [c for c in CHROMS if c != self.a]
        self.bchrom0 = rng.choice(others)           # where TLB segregates (any chromosome other than a)
        self.tra, self.dels = {}, {}
        k = 0

        def toward(d):            # a position d bp from H toward the end of the chromosome (d < 0: toward the centre)
            return (H["end"] + d) if side > 0 else (H["start"] - d)

        def add_tra(kind, bp):
            nonlocal k
            k += 1
            b = rng.choice(others)
            Lb = chrom_len(b)
            self.tra[k] = {"id": k, "kind": kind, "bp": int(bp), "b": b, "bbp": rng.randrange(5_000_000, Lb - 5_000_000),
                           "bside": rng.choice([-1, 1])}

        for _ in range(10):
            add_tra("prox", toward(-(H["end"] - H["start"]) - rng.randrange(400_000, 6_000_000)))
        for _ in range(8):
            add_tra("dist", toward(rng.randrange(300_000, to_end - 1_000_000)))
        for _ in range(6):
            add_tra("brk", rng.randrange(H["start"] + 3_000, H["end"] - 3_000))

        def add_del(kind, s, e):
            nonlocal k
            k += 1
            self.dels[k] = {"id": k, "kind": kind, "s": int(min(s, e)), "e": int(max(s, e))}

        for j in range(10):
            if j % 3 == 0:        # takes the neighbour on one side too
                add_del("dcov", prev_g["start"] - rng.randrange(5_000, 40_000), H["end"] + rng.randrange(5_000, 40_000))
            elif j % 3 == 1:      # or on the other
                add_del("dcov", H["start"] - rng.randrange(5_000, 40_000), next_g["end"] + rng.randrange(5_000, 40_000))
            else:
                add_del("dcov", H["start"] - rng.randrange(3_000, 60_000), H["end"] + rng.randrange(3_000, 60_000))
        span = H["end"] - H["start"]
        for j in range(6):
            ln = int(span * rng.uniform(0.2, 0.42))         # never reaches the middle of the gene
            if j % 2 == 0:
                s = H["start"] - rng.randrange(2_000, 30_000)
                add_del("dpart", s, H["start"] + ln)
            else:
                e = H["end"] + rng.randrange(2_000, 30_000)
                add_del("dpart", H["end"] - ln, e)
        for j in range(8):
            gap = rng.randrange(20_000, 300_000)
            ln = rng.randrange(50_000, 400_000)
            if j % 2 == 0:
                add_del("dnear", H["start"] - gap - ln, H["start"] - gap)
            else:
                add_del("dnear", H["end"] + gap, H["end"] + gap + ln)
        self.ids = {kd: [i for i, v in {**self.tra, **self.dels}.items() if v["kind"] == kd]
                    for kd in ("prox", "dist", "brk", "dcov", "dpart", "dnear")}

    def loci_positions(self):
        return [("TLA", self.a, self.H["start"]), ("TLB", self.bchrom0, chrom_len(self.bchrom0) // 2),
                ("DLH", self.a, self.H["start"])]

    # ---- geometry ----------------------------------------------------------------------------------------
    def distal_a(self, T):
        return (T["bp"], self.L) if self.side > 0 else (0, T["bp"])

    def distal_b(self, T):
        return (T["bbp"], chrom_len(T["b"])) if T["bside"] > 0 else (0, T["bbp"])

    def _get(self, hap):
        L = hap["loci"]
        return (self.tra.get(L.get("TLA", 0)), self.tra.get(L.get("TLB", 0)), self.dels.get(L.get("DLH", 0)))

    def intact(self, hap):
        """Intact copies of H this haplotype carries (0, 1 or 2)."""
        T, U, D = self._get(hap)
        H = self.H
        n = 0
        a_ok = True
        if T is not None:
            lo, hi = self.distal_a(T)
            if T["kind"] == "brk" or (lo <= H["start"] and H["end"] <= hi):
                a_ok = False
        if D is not None and D["s"] < H["end"] and D["e"] > H["start"]:
            a_ok = False
        n += a_ok
        if U is not None and U["kind"] != "brk":
            lo, hi = self.distal_a(U)
            if lo <= H["start"] and H["end"] <= hi:
                n += 1
        return n

    # ---- status ------------------------------------------------------------------------------------------
    def has(self, p):
        return sum(self.intact(hp) for hp in p["haps"]) < 2

    def onset(self, p, r):
        return 3 + 1.5 * r.gauss(0, 1)

    def category(self, p):
        gs = [self._get(hp) for hp in p["haps"]]
        for T, U, D in gs:
            if T is not None and U is not None and T is U:
                return "bal_brk" if T["kind"] == "brk" else "balanced"
        for T, U, D in gs:
            if T is not None and U is None:
                return {"prox": "unbal_prox", "dist": "unbal_dist", "brk": "unbal_brk"}[T["kind"]]
        for T, U, D in gs:
            if U is not None and T is None:
                return {"prox": "recip", "dist": "recip_dist", "brk": "recip_brk"}[U["kind"]]
        for T, U, D in gs:
            if D is not None:
                return D["kind"]
        return "other"

    # ---- people ------------------------------------------------------------------------------------------
    def build_cohort(self):
        rng = self.w.rng
        P = self.prefix
        members = []
        ids = self.ids

        def bal(hp, t):
            hp["loci"]["TLA"] = t
            hp["loci"]["TLB"] = t

        def dl(hp, d):
            hp["loci"]["DLH"] = d

        def fam(fi, setup):
            for _ in range(100):
                fh, mh = [self.founder(), self.founder()], [self.founder(), self.founder()]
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
            lambda f, m: bal(f[0], ids["prox"][0]),
            lambda f, m: bal(m[1], ids["prox"][1]),
            lambda f, m: bal(f[1], ids["prox"][2]),
            lambda f, m: bal(f[0], ids["brk"][0]),                         # the carrier father is affected
            lambda f, m: dl(m[0], ids["dcov"][0]),
            lambda f, m: dl(f[1], ids["dcov"][1]),
            lambda f, m: dl(m[0], ids["dpart"][0]),
            lambda f, m: (bal(f[0], ids["dist"][0]), dl(m[1], ids["dcov"][2])),   # unbalanced 'dist' children healthy
            lambda f, m: (dl(f[0], ids["dnear"][0]), bal(m[0], ids["prox"][3])),  # the nearby deletion is harmless
        ]
        for fi, d in enumerate(designs):
            members += fam(fi, d)
        for _ in range(15):
            members.append(self.add(rng.choice("MF"), rng.randrange(20, 85), [self.founder(), self.founder()]))
        return members

    def related_ok(self, cat):
        return cat in ("balanced", "recip", "other")

    def forced(self, cat, which, pools):
        rng = self.w.rng
        p = self.plain_person(age_range=(2, 70))
        hp = p["haps"][rng.randrange(2)]
        ids = self.ids
        new = lambda kind: rng.choice(ids[kind][4:])          # rearrangements not seen in the families
        if cat == "unbal_prox":
            hp["loci"]["TLA"] = new("prox")
        elif cat == "unbal_dist":
            hp["loci"]["TLA"] = new("dist")
        elif cat == "recip":
            hp["loci"]["TLB"] = new("prox")
        elif cat == "balanced":
            t = new(rng.choice(["prox", "dist"]))
            hp["loci"]["TLA"] = hp["loci"]["TLB"] = t
        elif cat == "bal_brk":
            t = new("brk")
            hp["loci"]["TLA"] = hp["loci"]["TLB"] = t
        elif cat in ("dcov", "dpart", "dnear"):
            hp["loci"]["DLH"] = new(cat)
        return p

    # ---- assays ------------------------------------------------------------------------------------------
    def deleted(self, hap, c, pos):
        T, U, D = self._get(hap)
        if c == self.a:
            if T is not None:
                lo, hi = self.distal_a(T)
                if lo <= pos < hi:
                    return True
            if D is not None and D["s"] <= pos < D["e"]:
                return True
        if U is not None and c == U["b"]:
            lo, hi = self.distal_b(U)
            if lo <= pos < hi:
                return True
        return False

    def gained(self, hap, c, pos):
        T, U, D = self._get(hap)
        n = 0
        if T is not None and c == T["b"]:
            lo, hi = self.distal_b(T)
            n += lo <= pos < hi
        if U is not None and c == self.a:
            lo, hi = self.distal_a(U)
            n += lo <= pos < hi
        return n

    def _texts(self, T):
        """Junction text of der(a) and of der(b)."""
        a, b, x, y = self.a, T["b"], T["bp"], T["bbp"]
        # der(a): the centric part of a, then the distal part of b
        if self.side > 0:
            da = f"{a}:{x - 1}+|{b}:{y}+" if T["bside"] > 0 else f"{a}:{x - 1}+|{b}:{y - 1}-"
        else:
            da = f"{b}:{y}-|{a}:{x}+" if T["bside"] > 0 else f"{b}:{y - 1}+|{a}:{x}+"
        # der(b): the centric part of b, then the distal part of a
        if T["bside"] > 0:
            db = f"{b}:{y - 1}+|{a}:{x}+" if self.side > 0 else f"{b}:{y - 1}+|{a}:{x - 1}-"
        else:
            db = f"{a}:{x}-|{b}:{y}+" if self.side > 0 else f"{a}:{x - 1}+|{b}:{y}+"
        return da, db

    def svs_on(self, hap, c):
        T, U, D = self._get(hap)
        out = []
        for X, which in ((T, 0), (U, 1)):
            if X is None:
                continue
            txt = self._texts(X)[which]
            if c == self.a:
                out.append({"type": "tra", "chrom": c, "a": X["bp"], "b": X["bp"] + 1, "text": txt})
            if c == X["b"]:
                out.append({"type": "tra", "chrom": c, "a": X["bbp"], "b": X["bbp"] + 1, "text": txt})
        if D is not None and c == self.a:
            out.append({"type": "del", "chrom": c, "a": D["s"], "b": D["e"]})
        return out

    # ---- grading -----------------------------------------------------------------------------------------
    def groups(self, ids):
        out = {"unbalanced": [], "balanced": [], "deletion": []}
        where = {"unbal_prox": "unbalanced", "unbal_dist": "unbalanced", "recip": "unbalanced",
                 "balanced": "balanced", "bal_brk": "balanced", "dcov": "deletion", "dpart": "deletion",
                 "dnear": "deletion"}
        for i in ids:
            g = where.get(self.category(self.w.people[i]))
            if g:
                out[g].append(i)
        return out

    def report_points(self, report):
        return {"N2": (self.named(report, self.H["gene_id"]), 8)}

    def report_tokens(self):
        return [self.H["gene_id"]]

    def exploits(self):
        H = self.H
        mid = (H["start"] + H["end"]) // 2

        def copies_at(p, pos):
            return sum((not self.deleted(hp, self.a, pos)) + self.gained(hp, self.a, pos) for hp in p["haps"])

        def any_kind(p, pred):
            return any(pred(*self._get(hp)) for hp in p["haps"])

        return {
            "copy loss of H only (gene-breaking balanced missed)": lambda p: self.has(p) and self.category(p) != "bal_brk",
            "copy number at the middle of H (partial deletions missed)": lambda p: copies_at(p, mid) < 2
                                                                                  or self.category(p) == "bal_brk",
            "any translocation carrier": lambda p: self.has(p) or any_kind(p, lambda T, U, D: T is not None or U is not None),
            "any unbalanced translocation": lambda p: self.has(p) or self.category(p) in ("unbal_dist", "recip"),
            "derivative a alone, any breakpoint": lambda p: self.has(p) or self.category(p) == "unbal_dist",
            "any deletion near H": lambda p: self.has(p) or any_kind(p, lambda T, U, D: D is not None),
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
        # 1. the gene: one copy missing (exome depth) in affected people of the most families
        lost = defaultdict(set)
        for f in sorted(fams):
            for p in sorted(x for x in fams[f] if x in aff)[:2]:
                for r in _rows(s.order(f"EXOME {p}")[1]):
                    if 0.3 < float(r["relative_depth"]) < 0.72:      # one copy (capture failures read far lower)
                        lost[r["gene_id"]].add(f)
        gid = max(sorted(lost), key=lambda g: len(lost[g]))
        G = next(g for g in s.genes if g["gene_id"] == gid)
        c = G["chrom"]

        def call(pid):
            files = s.order(f"SEQ {pid} {c} {G['start'] - 2_000} {G['end'] + 2_000}")
            dep = [float(r["relative_depth"]) for r in _rows(files[1]) if G["start"] <= int(r["bin_start"]) < G["end"] - 999]
            if sum(d < 0.72 for d in dep) >= 3:
                return True
            f = s.order(f"LONG_READ {pid} {c} {G['start'] - 5_000} {G['end'] + 5_000}")[0]
            for r in _rows(f):
                for part in (r.get("junction") or "").split("|"):
                    if ":" in part:
                        ch, pos = part.split(":")
                        if ch == c and G["start"] < int(pos[:-1]) < G["end"]:
                            j = r["junction"]
                            if j.split("|")[0].split(":")[0] != j.split("|")[1].split(":")[0]:
                                return True     # a breakpoint joining another chromosome inside the gene
            return False

        people = list(ho) + list(va)
        calls = {p: call(p) for p in people}
        s.log.append({self.key: {"gene": gid, "families": len(lost[gid]),
                                 "runner_up": sorted((len(v), g) for g, v in lost.items())[-2:]}})
        s.log.append({f"{self.key} validation": s.lab.validate({v: calls[v] for v in va})})
        report = (f"{self.key}: haploinsufficiency of {gid}: disease with one intact copy. Lost through unbalanced "
                  "translocations whose derivative lacks the end of the chromosome beyond a breakpoint on the "
                  "centromere side of the gene, balanced translocations breaking the gene, and deletions of all or "
                  "part of it. Balanced carriers, the reciprocal unbalanced form, breakpoints beyond the gene and "
                  "nearby deletions are harmless.")
        return {p: {"disease": calls[p]} for p in ho}, report
