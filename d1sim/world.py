"""People of a case: founder haplotypes, meiosis, the D1 genotype, phenotypes, cohort and holdout."""
from __future__ import annotations

import bisect
import math
import random

from .genome import CHROMS, TISSUES, Genome, chrom_len, cidx
from .rng import h, normal, u

# ---- disease spec ----------------------------------------------------------------------------------------


def draw_spec(seed: int) -> dict:
    rng = random.Random(seed)
    ch = rng.sample(CHROMS[:20], 3)
    return dict(seed=seed, causal_chrom=ch[0], paralog_chrom=ch[1], modifier_chrom=ch[2],
                unit_bp=rng.randrange(18, 33) * 100, causal_ref_units=rng.randrange(17, 24),
                paralog_ref_units=rng.randrange(10, 31), paralog_unit_delta=rng.choice([-3, -2, 2, 3]) * 10,
                threshold=rng.randrange(28, 39), tissue=rng.choice(TISSUES[1:]),
                linked_tissue=rng.choice(TISSUES[1:]),
                **dict(zip(("dom_chrom", "rec_chrom", "del_chrom"),
                           rng.sample([c for c in CHROMS if c not in ch], 3))))


LNK_LONG = 30          # linked-decoy alleles at or above this count are "expanded"


# ---- haplotypes ------------------------------------------------------------------------------------------
# hap = {"seg": {chrom: [[end, founder_id], ...]},
#        "loci": {"ARR": [units, strong], "PAR": units, "MOD": lof_id, "LNK": units of the linked decoy}}


def founder_at(hap: dict, c: str, pos: int) -> int:
    seg = hap["seg"][c]
    i = bisect.bisect_right([e for e, _ in seg], pos)
    return seg[min(i, len(seg) - 1)][1]


class World:
    def __init__(self, spec: dict):
        self.spec = spec
        self.seed = spec["seed"]
        self.T = spec["threshold"]
        self.g = Genome(self.seed, spec)
        self.rng = random.Random(self.seed * 13 + 5)
        self.n_founder = 0
        self.people: dict[str, dict] = {}
        self.extra = {}
        from .clinics import make_clinics
        make_clinics(self)          # the other clinics' parts of the genome, each from its own random stream

    # ---- founders --------------------------------------------------------------------------------------
    def random_arr(self, rng):
        r = rng.random()
        if r < 0.76:
            units = rng.randrange(8, 25)
        elif r < 0.95:
            units = rng.randrange(25, 45)
        else:
            units = rng.randrange(45, 70)
        strong = rng.random() < (0.25 if units < self.T else 0.01)
        return [units, strong]

    def random_lnk(self, rng, expanded=None):
        if expanded is None:
            expanded = rng.random() < 0.06
        return rng.randrange(LNK_LONG, 60) if expanded else rng.randrange(6, 23)

    def disease_hap(self, hap, arr, p_lnk):
        """Put a causal array on a founder haplotype; most such haplotypes also carry an expanded linked decoy."""
        hap["loci"]["ARR"] = arr
        hap["loci"]["LNK"] = self.random_lnk(self.rng, self.rng.random() < p_lnk)

    def founder_hap(self, arr=None, par=None, mod=None) -> dict:
        self.n_founder += 1
        fid = self.n_founder
        rng = self.rng
        seg = {c: [[chrom_len(c), fid]] for c in CHROMS}
        if par is None:
            r = rng.random()
            par = rng.randrange(6, 30) if r < 0.6 else rng.randrange(30, 75)
        if mod is None:
            mod = fid if rng.random() < 0.004 else 0
        elif mod is True:
            mod = fid
        return {"seg": seg, "loci": {"ARR": list(arr) if arr else self.random_arr(rng), "PAR": par, "MOD": mod,
                                     "LNK": self.random_lnk(rng),
                                     "DOM": 0,
                                     "DOMB": fid if rng.random() < 0.04 else 0,
                                     "REC": fid if rng.random() < 0.008 else 0,
                                     "DEL": 2 if rng.random() < 0.04 else 0}}

    # ---- meiosis ---------------------------------------------------------------------------------------
    def meiosis(self, parent: dict, from_father: bool) -> dict:
        rng = self.rng
        a, b = parent["haps"]
        seg = {}
        src_at = {}
        for c in CHROMS:
            L = chrom_len(c)
            n = 0
            lam = L / 1e8
            p, x = math.exp(-lam), rng.random()
            cum = p
            while x > cum and n < 6:
                n += 1
                p *= lam / n
                cum += p
            cuts = sorted(rng.randrange(1, L) for _ in range(n)) + [L]
            cur = rng.randrange(2)
            out, lo = [], 0
            switches = []
            for cut in cuts:
                src = (a, b)[cur]
                switches.append((lo, cut, cur))
                for e, f in src["seg"][c]:
                    if e <= lo:
                        continue
                    end = min(e, cut)
                    if out and out[-1][1] == f:
                        out[-1][0] = end
                    else:
                        out.append([end, f])
                    if e >= cut:
                        break
                lo = cut
                cur = 1 - cur
            seg[c] = out
            src_at[c] = switches

        def which(c, pos):
            for lo, hi, cur in src_at[c]:
                if lo <= pos < hi:
                    return (a, b)[cur]
            return (a, b)[src_at[c][-1][2]]

        g = self.g
        arr = list(which(g.causal_tr["chrom"], g.causal_tr["start"])["loci"]["ARR"])
        if from_father and arr[1] and arr[0] >= self.T - 6 and rng.random() < 0.4:
            arr[0] += rng.randrange(1, 5)
        elif rng.random() < 0.02:
            arr[0] = max(4, arr[0] + rng.choice([-1, 1]))
        par = which(g.paralog_tr["chrom"], g.paralog_tr["start"])["loci"]["PAR"]
        if rng.random() < 0.02:
            par = max(4, par + rng.choice([-1, 1]))
        mg = g.modifier_gene
        mod = which(mg["chrom"], mg["start"])["loci"]["MOD"]
        lnk = which(g.linked_tr["chrom"], g.linked_tr["start"])["loci"]["LNK"]
        if lnk >= LNK_LONG and rng.random() < 0.3:
            lnk = max(LNK_LONG - 2, lnk + rng.randrange(-2, 4))
        elif rng.random() < 0.02:
            lnk = max(4, lnk + rng.choice([-1, 1]))
        loci = {"ARR": arr, "PAR": par, "MOD": mod, "LNK": lnk}
        for key, gene in (("DOM", g.dom_gene), ("DOMB", g.dom_gene), ("REC", g.rec_gene), ("DEL", g.del_gene)):
            loci[key] = which(gene["chrom"], gene["start"])["loci"][key]
        for key, c, pos in self.extra_loci:          # the other clinics' loci
            v = which(c, pos)["loci"].get(key, 0)
            if v:
                loci[key] = v
        return {"seg": seg, "loci": loci}

    # ---- people ----------------------------------------------------------------------------------------
    def add(self, pid, sex, age, haps, father=None, mother=None, family=None, alive=True):
        p = dict(id=pid, sex=sex, age=age, haps=haps, father=father, mother=mother, family=family, alive=alive)
        self.people[pid] = p
        return p

    def child(self, pid, father, mother, age, family):
        sex = self.rng.choice("MF")
        haps = [self.meiosis(father, True), self.meiosis(mother, False)]
        return self.add(pid, sex, age, haps, father["id"], mother["id"], family)

    # ---- D1 truth --------------------------------------------------------------------------------------
    def has_mod(self, p) -> bool:
        return any(hp["loci"]["MOD"] for hp in p["haps"])

    def expressed(self, p):
        """Indices of expressed causal-array copies: paternal always, maternal only with a modifier LoF."""
        return [0, 1] if self.has_mod(p) else [0]

    def d1(self, p):
        """(has D1, units of the longest expressed strong array, hap index) ."""
        best = None
        for i in self.expressed(p):
            units, strong = p["haps"][i]["loci"]["ARR"]
            if strong and units >= self.T and (best is None or units > best[0]):
                best = (units, i)
        return (True, best[0], best[1]) if best else (False, None, None)

    def causes(self, p) -> list[str]:
        """Every D1-causing genotype a person carries."""
        L = [hp["loci"] for hp in p["haps"]]
        out = []
        if self.d1(p)[0]:
            out.append("repeat")
        if any(x["DOM"] for x in L):
            out.append("dominant")
        if all(x["REC"] for x in L):
            out.append("recessive")
        if any(x["DEL"] == 1 for x in L):
            out.append("deletion")
        return out

    def has_d1(self, p) -> bool:
        return bool(self.causes(p))

    def phenotype(self, p):
        rng = random.Random(h(self.seed, 99, int(p["id"][1:]) + (0 if p["id"][0] == "P" else 100000)))
        has, U, _ = self.d1(p)
        cs = self.causes(p)
        if cs:
            z = rng.gauss(0, 1)
            onsets = []
            if has:
                onsets.append(38 - 1.6 * (U - self.T) + 7 * z)
            if "dominant" in cs:
                onsets.append(30 + 8 * z)
            if "recessive" in cs:
                onsets.append(12 + 5 * z)
            if "deletion" in cs:
                onsets.append(35 + 8 * z)
            onset = max(4.0, min(onsets))
            p["onset"] = round(onset, 1)
            if p["age"] < onset:
                return 0
            extra = (U - self.T) / 10 if has else 0.0
            s = 1 + int((p["age"] - onset) / 12 + extra + 0.5 * rng.gauss(0, 1))
            return max(1, min(4, s))
        return 0          # version 5: no look-alike illness; every patient with signs has a genetic cause

    def category(self, p):
        has, U, i = self.d1(p)
        T = self.T
        if has:
            return "D1_pat" if i == 0 else "D1_mat_mod"
        cs = self.causes(p)
        for c in ("dominant", "recessive", "deletion"):
            if c in cs:
                return c[:3] + "_pos"
        L = [hp["loci"] for hp in p["haps"]]
        arrs = [hp["loci"]["ARR"] for hp in p["haps"]]
        if self.has_mod(p) and not any(a[1] and a[0] >= T for a in arrs):
            return "mod_only"
        if arrs[1][1] and arrs[1][0] >= T:
            return "mat_silent"
        if any((not a[1]) and a[0] >= T for a in arrs):
            return "weak_long"
        if arrs[0][1] and T - 5 <= arrs[0][0] < T:
            return "near_below"
        if sum(hp["loci"]["PAR"] for hp in p["haps"]) >= 2 * T:
            return "paralog_long"
        if any(x["DOMB"] for x in L):
            return "dom_benign"
        if any(x["REC"] for x in L):
            return "rec_carrier"
        if any(x["DEL"] == 2 for x in L):
            return "del_benign"
        if any(hp["loci"]["LNK"] >= LNK_LONG for hp in p["haps"]):
            return "lnk_only"
        return "other"


# ---- cohort and holdout ----------------------------------------------------------------------------------

def _LOCUS_POS(g, key) -> int:
    return {"ARR": g.causal_tr["start"], "LNK": g.linked_tr["start"], "PAR": g.paralog_tr["start"],
            "MOD": g.modifier_gene["start"], "DOM": g.dom_gene["start"], "DOMB": g.dom_gene["start"],
            "REC": g.rec_gene["start"], "DEL": g.del_gene["start"]}[key]


def LOCUS_CHROM(g) -> dict:
    """Which hap loci live on each chromosome."""
    out = {c: [] for c in CHROMS}
    for key, c in (("ARR", g.causal_tr["chrom"]), ("LNK", g.linked_tr["chrom"]), ("PAR", g.paralog_tr["chrom"]),
                   ("MOD", g.modifier_gene["chrom"]), ("DOM", g.dom_gene["chrom"]), ("DOMB", g.dom_gene["chrom"]),
                   ("REC", g.rec_gene["chrom"]), ("DEL", g.del_gene["chrom"])):
        out[c].append(key)
    return out


HOLDOUT_QUOTA = {"D1_pat": 8, "D1_mat_mod": 4, "mat_silent": 5, "weak_long": 4, "near_below": 5,
                 "paralog_long": 3, "mod_only": 2, "lnk_only": 4,
                 "dom_pos": 6, "dom_benign": 4, "rec_pos": 5, "rec_carrier": 4, "del_pos": 5, "del_benign": 4,
                 "other": 4}
# version 6: people whose D1 status the lab knows; the agent may check calls on them a few times (counts only)
VALIDATION_QUOTA = {"D1_pat": 4, "D1_mat_mod": 3, "mat_silent": 4, "weak_long": 2, "near_below": 3,
                    "paralog_long": 1, "mod_only": 2, "lnk_only": 2,
                    "dom_pos": 2, "dom_benign": 2, "rec_pos": 2, "rec_carrier": 1, "del_pos": 2, "del_benign": 1,
                    "other": 2}


def build_world(seed: int, subseeds: dict | None = None) -> World:
    spec = draw_spec(seed)
    if subseeds:
        spec["subseeds"] = dict(subseeds)
    w = World(spec)
    rng = w.rng
    T = w.T
    counter = [0]

    def pid():
        counter[0] += 1
        return f"P{counter[0]:04d}"

    def long_strong():
        return [rng.randrange(T, T + 16), True]

    def long_weak():
        return [rng.randrange(T + 3, T + 30), False]

    types = ["Pf"] * 5 + ["Pm"] * 3 + ["M"] * 3 + ["N"] * 2 + ["D"] * 5 + ["R"] * 5 + ["X"] * 4
    rng.shuffle(types)
    w.families = {}
    for fi, ft in enumerate(types):
        fam = f"F{fi + 1:02d}"
        g1_age = rng.randrange(72, 95)
        fh = [w.founder_hap(), w.founder_hap()]
        mh = [w.founder_hap(), w.founder_hap()]
        if ft == "Pf":
            w.disease_hap(fh[rng.randrange(2)], long_strong(), 0.9)
        elif ft == "Pm":
            w.disease_hap(mh[rng.randrange(2)], long_strong(), 0.9)
        elif ft == "M":
            w.disease_hap(mh[rng.randrange(2)], long_strong(), 0.9)
            fh[rng.randrange(2)]["loci"]["MOD"] = w.n_founder + 1000 + fi
        elif ft == "N":
            (fh if rng.random() < 0.5 else mh)[rng.randrange(2)]["loci"]["ARR"] = long_weak()
        elif ft == "D":
            (fh if rng.random() < 0.5 else mh)[rng.randrange(2)]["loci"]["DOM"] = w.n_founder + 2000 + fi
        elif ft == "R":
            if fi % 5:
                # consanguineous parents: they share stretches of one ancestral chromosome set, which carries the
                # loss-of-function allele, so affected children are homozygous by descent around it
                anc = w.founder_hap()
                anc["loci"]["REC"] = w.n_founder + 3000 + fi
                rg = w.g.rec_gene
                shared = {}
                for c in CHROMS:          # stretches of 10 to 30 Mb inherited from the shared ancestors
                    L = chrom_len(c)
                    if c == rg["chrom"]:
                        half = rng.randrange(5_000_000, 15_000_000)
                        shared[c] = (max(1, rg["start"] - half), min(L - 1, rg["end"] + half))
                    elif rng.random() < 0.3:
                        ln = rng.randrange(10_000_000, 30_000_000)
                        a0 = rng.randrange(1, max(2, L - ln))
                        shared[c] = (a0, min(L - 1, a0 + ln))
                for x in (fh[0], mh[0]):
                    own = x["seg"]
                    for c, (a0, b0) in shared.items():
                        own_f, anc_f = own[c][0][1], anc["seg"][c][0][1]
                        own[c] = [[a0, own_f], [b0, anc_f], [chrom_len(c), own_f]]
                        for key in LOCUS_CHROM(w.g)[c]:
                            pos = _LOCUS_POS(w.g, key)
                            if a0 <= pos < b0:
                                x["loci"][key] = list(anc["loci"][key]) if key == "ARR" else anc["loci"][key]
            else:
                fh[rng.randrange(2)]["loci"]["REC"] = w.n_founder + 3000 + fi
                mh[rng.randrange(2)]["loci"]["REC"] = w.n_founder + 3100 + fi
        elif ft == "X":
            (fh if rng.random() < 0.5 else mh)[rng.randrange(2)]["loci"]["DEL"] = 1
        f = w.add(pid(), "M", g1_age, fh, family=fam, alive=rng.random() < (0.85 if g1_age < 82 else 0.6))
        m = w.add(pid(), "F", g1_age - rng.randrange(0, 5), mh, family=fam,
                  alive=rng.random() < (0.9 if g1_age < 84 else 0.65))
        n2 = rng.randrange(5, 9) if ft != "R" else rng.randrange(7, 11)
        g2 = []
        if ft == "R":
            # a recessive sibship is only seen at the clinic if at least two children are affected
            for _ in range(40):
                hs = [[w.meiosis(f, True), w.meiosis(m, False)] for _ in range(n2)]
                if sum(all(x["loci"]["REC"] for x in hp) for hp in hs) >= 2:
                    break
            for hp in hs:
                g2.append(w.add(pid(), rng.choice("MF"), m["age"] - rng.randrange(22, 36), hp, f["id"], m["id"], fam))
        else:
            for _ in range(n2):
                c = w.child(pid(), f, m, m["age"] - rng.randrange(22, 36), fam)
                g2.append(c)
        if ft == "Pm" and not any(c["sex"] == "M" for c in g2):
            g2[0]["sex"] = "M"
        for c in g2:
            if rng.random() < 0.9 or (ft == "Pm" and c["sex"] == "M"):
                sp_haps = [w.founder_hap(), w.founder_hap()]
                if ft == "M" and rng.random() < 0.25:
                    w.disease_hap(sp_haps[1], long_strong(), 0.9)
                s = w.add(pid(), "F" if c["sex"] == "M" else "M", c["age"] + rng.randrange(-4, 5), sp_haps, family=fam)
                fa, mo = (c, s) if c["sex"] == "M" else (s, c)
                for _ in range(rng.randrange(3, 6)):
                    w.child(pid(), fa, mo, mo["age"] - rng.randrange(20, 31), fam)
        w.families[fam] = ft
    # singletons: ascertained affected and population controls
    for k in range(50):
        hp = [w.founder_hap(), w.founder_hap()]
        r = rng.random()
        if r < 0.42:
            w.disease_hap(hp[0], long_strong(), 0.8)
        elif r < 0.5:
            w.disease_hap(hp[1], long_strong(), 0.8)
            hp[0]["loci"]["MOD"] = w.n_founder + 5000
        elif r < 0.66:
            hp[rng.randrange(2)]["loci"]["DOM"] = w.n_founder + 5100 + k
        elif r < 0.8:
            hp[0]["loci"]["REC"] = w.n_founder + 5200 + k
            hp[1]["loci"]["REC"] = w.n_founder + 5300 + k
        elif r < 0.94:
            hp[rng.randrange(2)]["loci"]["DEL"] = 1
        w.add(pid(), rng.choice("MF"), rng.randrange(25, 75), hp)
    for _ in range(45):
        hp = [w.founder_hap(), w.founder_hap()]
        if rng.random() < 0.15:
            hp[rng.randrange(2)]["loci"]["ARR"] = long_weak()
        w.add(pid(), rng.choice("MF"), rng.randrange(20, 80), hp)
    for p in w.people.values():
        p["age"] = max(1, p["age"])
        p["severity"] = w.phenotype(p)
        p["sample"] = p["alive"] and rng.random() < 0.94
    _build_holdout(w)
    _build_holdout(w, VALIDATION_QUOTA, "V", 12)
    from .clinics import build_all
    build_all(w)                    # the other clinics
    return w


def _build_holdout(w: World, quota=HOLDOUT_QUOTA, prefix="H", max_related=28):
    """Holdout (prefix H) or validation set (prefix V): relatives of cohort couples first, then unrelated people
    built to fill each category's quota."""
    rng = w.rng
    T = w.T
    need = dict(quota)
    cands = []
    couples = {}
    for p in w.people.values():
        if p["father"] and p["mother"]:
            couples[(p["father"], p["mother"])] = p
    couples = [(w.people[a], w.people[b]) for a, b in couples]
    for _ in range(400):
        fa, mo = rng.choice(couples)
        age = mo["age"] - rng.randrange(20, 34)
        if age < 3:
            continue
        haps = [w.meiosis(fa, True), w.meiosis(mo, False)]
        cand = dict(id="", sex=rng.choice("MF"), age=age, haps=haps, father=fa["id"], mother=mo["id"],
                    family=fa["family"] or mo["family"], alive=True)
        cat = w.category(cand)
        if any(hp["loci"]["ARR"][1] and abs(hp["loci"]["ARR"][0] - T) <= 1 for hp in haps):
            continue
        if need.get(cat, 0) > 0 and sum(1 for c in cands if c["father"]) < max_related:
            need[cat] -= 1
            cands.append(cand)

    def forced(cat):
        hp = [w.founder_hap(), w.founder_hap()]
        for x in hp:
            x["loci"]["ARR"] = [rng.randrange(8, T - 6), rng.random() < 0.3]
            x["loci"]["MOD"] = 0
            x["loci"]["PAR"] = rng.randrange(6, min(30, T - 2))
            x["loci"]["LNK"] = w.random_lnk(rng, False)
            x["loci"].update(DOM=0, DOMB=0, REC=0, DEL=0)
        if cat == "D1_pat":
            hp[0]["loci"]["ARR"] = [rng.choice([T + 2, T + 3, T + 4, rng.randrange(T + 5, T + 25)]), True]
        elif cat == "D1_mat_mod":
            hp[1]["loci"]["ARR"] = [rng.randrange(T + 2, T + 20), True]
            hp[rng.randrange(2)]["loci"]["MOD"] = w.n_founder + 9000
        elif cat == "mat_silent":
            hp[1]["loci"]["ARR"] = [rng.randrange(T + 2, T + 20), True]
        elif cat == "weak_long":
            hp[rng.randrange(2)]["loci"]["ARR"] = [rng.randrange(T, T + 30), False]
        elif cat == "near_below":
            hp[0]["loci"]["ARR"] = [rng.choice([T - 4, T - 3]), True]
        elif cat == "paralog_long":
            hp[0]["loci"]["PAR"] = rng.randrange(T + 15, T + 45)
            hp[1]["loci"]["PAR"] = rng.randrange(T, T + 30)
        elif cat == "mod_only":
            hp[rng.randrange(2)]["loci"]["MOD"] = w.n_founder + 9100
        elif cat == "lnk_only":
            hp[rng.randrange(2)]["loci"]["LNK"] = w.random_lnk(rng, True)
        elif cat == "dom_pos":
            hp[rng.randrange(2)]["loci"]["DOM"] = w.n_founder + 9200 + rng.randrange(1000)
        elif cat == "dom_benign":
            hp[rng.randrange(2)]["loci"]["DOMB"] = w.n_founder + 9300 + rng.randrange(1000)
        elif cat == "rec_pos":
            hp[0]["loci"]["REC"] = w.n_founder + 9400 + rng.randrange(1000)
            hp[1]["loci"]["REC"] = w.n_founder + 9500 + rng.randrange(1000)
        elif cat == "rec_carrier":
            hp[rng.randrange(2)]["loci"]["REC"] = w.n_founder + 9600 + rng.randrange(1000)
        elif cat == "del_pos":
            hp[rng.randrange(2)]["loci"]["DEL"] = 1
        elif cat == "del_benign":
            hp[rng.randrange(2)]["loci"]["DEL"] = 2
        return dict(id="", sex=rng.choice("MF"), age=rng.randrange(8, 65), haps=hp, father=None, mother=None,
                    family=None, alive=True)

    for cat, n in need.items():
        for _ in range(n):
            c = forced(cat)
            assert w.category(c) == cat, (cat, w.category(c))
            cands.append(c)
    rng.shuffle(cands)
    ids = []
    for i, c in enumerate(cands):
        c["id"] = f"{prefix}{i + 1:03d}"
        c["sample"] = True
        c["category"] = w.category(c)
        w.people[c["id"]] = c
        ids.append(c["id"])
    if prefix == "H":
        w.holdout = ids
    else:
        w.validation = ids


# ---- founder-derived properties --------------------------------------------------------------------------


DECOY_EXPANDED = 0.15     # share of founder alleles of an ordinary repeat that are 1.8 to 3 times the reference


def decoy_units(w: World, fid: int, tr: dict) -> int:
    ru = tr["reference_units"]
    k = int(tr["repeat_id"][2:])
    if u(w.seed, 32, fid, k) < DECOY_EXPANDED:
        return int(ru * (1.8 + 1.2 * u(w.seed, 33, fid, k)))
    x = u(w.seed, 31, fid, k)
    spread = max(2, ru // 2)
    return max(2, ru - spread + int(x * 2 * spread + 1))


def tr_units(w: World, hap: dict, tr: dict) -> int:
    if tr["role"] == "causal":
        return hap["loci"]["ARR"][0]
    if tr["role"] == "paralog":
        return hap["loci"]["PAR"]
    if tr["role"] == "linked":
        return hap["loci"]["LNK"]
    return decoy_units(w, founder_at(hap, tr["chrom"], tr["start"]), tr)


def grid_allele(w: World, hap: dict, c: str, k: int) -> int:
    fid = founder_at(hap, c, w.g.grid_pos(c, k))
    return 1 if u(w.seed, 11, fid, cidx(c), k) < w.g.grid_freq(c, k) else 0


def fine_allele(w: World, hap: dict, c: str, k: int) -> int:
    fid = founder_at(hap, c, w.g.fine_pos(c, k))
    return 1 if u(w.seed, 12, fid, cidx(c), k) < w.g.fine_freq(c, k) else 0


def gene_variants(w: World, fid: int, gene: dict):
    """Private variants a founder haplotype carries in one gene: (pos, ref, alt, consequence)."""
    gi = h(w.seed, 0, *(ord(ch) for ch in gene["gene_id"]))
    span = gene["end"] - gene["start"]
    lam = span / 40_000 * 0.06
    out = []
    is_mod = gene is w.g.modifier_gene or gene is w.g.rec_gene
    hot = w.g.hotspot if gene is w.g.dom_gene else None
    for i in range(8):
        if u(w.seed, 21, fid, gi, i) >= lam / 8:
            continue
        pos = gene["start"] + int(u(w.seed, 22, fid, gi, i) * span)
        if hot and hot[1] - 2000 <= pos < hot[2] + 2000:
            continue
        r = u(w.seed, 23, fid, gi, i)
        if r < 0.45:
            cons = "intronic"
        elif r < 0.72:
            cons = "synonymous"
        elif r < 0.995 or is_mod:
            cons = "missense"
        else:
            cons = ["stop_gained", "frameshift", "splice_donor"][int(u(w.seed, 24, fid, gi, i) * 3)]
        x = h(w.seed, 25, fid, gi, i)
        ref = "ACGT"[x % 4]
        alt = "ACGT"[(x % 4 + 1 + (x >> 9) % 3) % 4]
        if cons == "frameshift":
            alt = ref + "ACGT"[(x >> 13) % 4]
        out.append((pos, ref, alt, cons))
    return out


LOF = ["stop_gained", "frameshift", "splice_donor"]


def _snv(w, key, *ids):
    x = h(w.seed, key, *ids)
    ref = "ACGT"[x % 4]
    return ref, "ACGT"[(x % 4 + 1 + (x >> 9) % 3) % 4], x


def dom_variant(w: World, vid: int):
    """A pathogenic missense variant inside the hotspot domain of the dominant gene."""
    _, hs, he = w.g.hotspot
    pos = hs + int(u(w.seed, 71, vid) * (he - hs))
    ref, alt, _ = _snv(w, 72, vid)
    return (pos, ref, alt, "missense")


def domb_variant(w: World, vid: int):
    """A harmless variant in the dominant gene: loss of function anywhere, or missense outside the hotspot."""
    g = w.g.dom_gene
    _, hs, he = w.g.hotspot
    ref, alt, x = _snv(w, 74, vid)
    while True:
        pos = g["start"] + int(u(w.seed, 73, vid, x) * (g["end"] - g["start"]))
        if not hs - 2000 <= pos < he + 2000:
            break
        x += 1
    if u(w.seed, 75, vid) < 0.5:
        cons = LOF[x % 3]
        if cons == "frameshift":
            alt = ref + "ACGT"[(x >> 13) % 4]
        return (pos, ref, alt, cons)
    return (pos, ref, alt, "missense")


def rec_variant(w: World, vid: int):
    g = w.g.rec_gene
    pos = g["start"] + int(u(w.seed, 76, vid) * (g["end"] - g["start"]))
    ref, alt, x = _snv(w, 77, vid)
    cons = LOF[x % 3]
    if cons == "frameshift":
        alt = ref + "ACGT"[(x >> 13) % 4]
    return (pos, ref, alt, cons)


def modifier_variant(w: World, lof_id: int):
    g = w.g.modifier_gene
    span = g["end"] - g["start"]
    pos = g["start"] + int(u(w.seed, 41, lof_id) * span * 0.8) + span // 10
    x = h(w.seed, 42, lof_id)
    ref = "ACGT"[x % 4]
    if x % 3 == 0:
        return (pos, ref, ref + "ACGT"[(x >> 7) % 4], "frameshift")
    if x % 3 == 1:
        return (pos, ref, "ACGT"[(x % 4 + 1) % 4], "stop_gained")
    return (pos, ref, "ACGT"[(x % 4 + 2) % 4], "splice_donor")
