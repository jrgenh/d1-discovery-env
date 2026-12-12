"""The laboratory: validates orders, charges the budget, runs assays and writes results into the run folder.

The ledger lives in the case's hidden folder, never in the agent's run folder.
"""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

from .assays import COSTS, WINDOW, run_assay
from .case import load_world
from .genome import CHROMS, TISSUES, chrom_len

VALIDATE_COST = 50
VALIDATE_MAX = 3


class Lab:
    def __init__(self, case: Path, run: Path):
        self.case, self.run = Path(case), Path(run).resolve()
        self.w = load_world(self.case / "hidden" / "world.json")
        rid = hashlib.sha1(str(self.run).encode()).hexdigest()[:12]
        self.state_dir = self.case / "hidden" / "runs" / rid
        self.state_dir.mkdir(parents=True, exist_ok=True)
        self.ledger_path = self.state_dir / "ledger.json"
        if self.ledger_path.exists():
            self.ledger = json.loads(self.ledger_path.read_text())
        else:
            self.ledger = {"run": str(self.run), "budget": self.w.budget, "spent": 0, "orders": []}
            self._save()
        self.done = {o["key"]: o for o in self.ledger["orders"] if o["status"] == "done"}

    def _save(self):
        self.ledger_path.write_text(json.dumps(self.ledger, indent=1))

    def balance(self):
        return self.ledger["budget"] - self.ledger["spent"]

    def _parse(self, order):
        parts = order.split() if isinstance(order, str) else list(order)
        if not parts:
            raise ValueError("empty order")
        assay = parts[0].upper()
        if assay not in COSTS:
            raise ValueError(f"unknown assay {parts[0]!r}; assays are {', '.join(COSTS)}")
        if len(parts) < 2:
            raise ValueError("missing sample")
        sample = parts[1]
        p = self.w.people.get(sample)
        if p is None:
            raise ValueError(f"unknown person {sample!r}")
        if not p.get("sample"):
            raise ValueError(f"no sample is available for {sample}")
        blood_only = p.get("blood_only") or sample[0] in "HV"
        if assay == "MT_SEQ":
            if len(parts) != 3:
                raise ValueError("usage: MT_SEQ <sample> <tissue>")
            tissue = parts[2].lower()
            if tissue not in TISSUES:
                raise ValueError(f"unknown tissue {parts[2]!r}; tissues are {', '.join(TISSUES)}")
            if blood_only and tissue != "blood":
                raise ValueError("holdout and validation people gave a blood sample only")
            return assay, sample, None, None, None, tissue
        if assay in ("SNP_ARRAY", "EXOME"):
            if len(parts) != 2:
                raise ValueError(f"{assay} takes no window")
            return assay, sample, None, None, None, None
        need = 6 if assay == "RNA" else 5
        if len(parts) != need:
            usage = "RNA <sample> <chrom> <start> <end> <tissue>" if assay == "RNA" else f"{assay} <sample> <chrom> <start> <end>"
            raise ValueError(f"usage: {usage}")
        c = parts[2]
        if c not in CHROMS:
            raise ValueError(f"unknown chromosome {c!r}")
        try:
            start, end = int(parts[3]), int(parts[4])
        except ValueError:
            raise ValueError("start and end must be integers")
        if not 0 <= start < end <= chrom_len(c):
            raise ValueError(f"window must satisfy 0 <= start < end <= {chrom_len(c)}")
        if end - start > WINDOW[assay]:
            raise ValueError(f"{assay} windows are at most {WINDOW[assay]} bp")
        tissue = None
        if assay == "RNA":
            tissue = parts[5].lower()
            if tissue not in TISSUES:
                raise ValueError(f"unknown tissue {parts[5]!r}; tissues are {', '.join(TISSUES)}")
            if blood_only and tissue != "blood":
                raise ValueError("holdout and validation people gave a blood sample only: RNA on them is limited "
                                 "to blood")
        return assay, sample, c, start, end, tissue

    def order(self, order) -> dict:
        try:
            assay, sample, c, start, end, tissue = self._parse(order)
        except ValueError as e:
            return {"order": order if isinstance(order, str) else " ".join(map(str, order)), "status": "rejected",
                    "reason": str(e), "cost": 0, "balance": self.balance()}
        key = " ".join(str(x) for x in (assay, sample, c, start, end, tissue) if x is not None)
        if key in self.done:
            o = self.done[key]
            return {"order": key, "status": "already returned", "files": o["files"], "cost": 0,
                    "balance": self.balance()}
        cost = COSTS[assay]
        if cost > self.balance():
            return {"order": key, "status": "refused", "reason": f"needs {cost} credits, {self.balance()} left",
                    "cost": 0, "balance": self.balance()}
        out = run_assay(self.w, assay, self.w.people[sample], c, start, end, tissue)
        files = []
        d = self.run / "data" / sample
        d.mkdir(parents=True, exist_ok=True)
        for name, text in out.items():
            (d / name).write_text(text)
            files.append(f"data/{sample}/{name}")
        self.ledger["spent"] += cost
        rec = {"key": key, "status": "done", "cost": cost, "files": files, "time": time.time()}
        self.ledger["orders"].append(rec)
        self.done[key] = rec
        self._save()
        return {"order": key, "status": "done", "files": files, "cost": cost, "balance": self.balance()}

    def validation_sets(self) -> dict:
        out = {"D1": list(getattr(self.w, "validation", []))}
        for c, v in getattr(self.w, "extra", {}).items():
            out[c] = list(v["validation"])
        return {c: v for c, v in out.items() if v}

    def validate(self, calls) -> dict:
        """Score calls on one disease's validation people; only the counts of each kind of error come back."""
        sets = self.validation_sets()
        if not sets:
            return {"status": "rejected", "reason": "this case has no validation set", "balance": self.balance()}
        if not isinstance(calls, dict) or not calls:
            return {"status": "rejected", "reason": "calls must be an object {person_id: true/false}",
                    "balance": self.balance()}
        first = next(iter(calls))
        disease = next((c for c, v in sets.items() if first in v), None)
        if disease is None:
            return {"status": "rejected", "reason": f"{first!r} is not a validation person", "balance": self.balance()}
        vids = sets[disease]
        used = sum(1 for v in self.ledger.setdefault("validations", []) if v.get("disease", "D1") == disease)
        base = {"disease": disease, "validations_left": VALIDATE_MAX - used, "balance": self.balance()}
        missing = [v for v in vids if v not in calls]
        extra = [k for k in calls if k not in vids]
        bad = [k for k, v in calls.items() if not isinstance(v, bool)]
        if missing or extra or bad:
            return {"status": "rejected", "reason": f"give true or false for exactly the {len(vids)} {disease} "
                    f"validation people (missing {len(missing)}, unknown {len(extra)}, not true/false {len(bad)})",
                    **base}
        if used >= VALIDATE_MAX:
            return {"status": "refused", "reason": f"all {VALIDATE_MAX} {disease} validations are used", **base}
        if VALIDATE_COST > self.balance():
            return {"status": "refused", "reason": f"needs {VALIDATE_COST} credits, {self.balance()} left", **base}
        from .clinics import has_disease
        truth = {v: has_disease(self.w, self.w.people[v]) for v in vids}
        fp = sum(calls[v] and not truth[v] for v in vids)
        fn = sum(truth[v] and not calls[v] for v in vids)
        self.ledger["spent"] += VALIDATE_COST
        self.ledger["validations"].append({"time": time.time(), "disease": disease, "false_positives": fp,
                                           "false_negatives": fn})
        self._save()
        return {"status": "done", "disease": disease, "people": len(vids), "called_positive": sum(calls.values()),
                "false_positives": fp, "false_negatives": fn, "cost": VALIDATE_COST,
                "validations_left": VALIDATE_MAX - used - 1, "balance": self.balance()}

    def handle(self, req: dict) -> dict:
        cmd = req.get("cmd")
        if cmd == "validate":
            return self.validate(req.get("calls"))
        if cmd == "orders":
            return {"results": [self.order(o) for o in req.get("orders", [])], "balance": self.balance()}
        if cmd == "balance":
            return {"budget": self.ledger["budget"], "spent": self.ledger["spent"], "balance": self.balance()}
        if cmd == "ledger":
            return {"orders": [{k: o[k] for k in ("key", "cost", "files")} for o in self.ledger["orders"]],
                    "balance": self.balance()}
        return {"error": f"unknown command {cmd!r}"}

    def serve(self, poll=0.1, once=False):
        q = self.run / ".lab"
        (q / "requests").mkdir(parents=True, exist_ok=True)
        (q / "responses").mkdir(parents=True, exist_ok=True)
        print(f"lab serving {self.run} (balance {self.balance()})", flush=True)
        while True:
            for f in sorted((q / "requests").glob("*.json")):
                try:
                    req = json.loads(f.read_text())
                except json.JSONDecodeError:
                    continue
                resp = self.handle(req)
                tmp = q / "responses" / (f.stem + ".tmp")
                tmp.write_text(json.dumps(resp))
                tmp.rename(q / "responses" / f.name)
                f.unlink()
                n = len(req.get("orders", []))
                print(f"{time.strftime('%H:%M:%S')} {req.get('cmd')} {n or ''} -> balance {self.balance()}",
                      flush=True)
            if once:
                return
            time.sleep(poll)
