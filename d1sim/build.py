"""Case generation: world, reference solve, budget, agent files."""
from __future__ import annotations

import json
import math
import shutil
from pathlib import Path

from .case import save_world
from .grade import group_check
from .world import build_world

BUDGET_FACTOR = 1.4


def _clinic_of(problem: str):
    key = problem.split()[0].rstrip(":")
    return key if key[:1] == "D" and key[1:].isdigit() else None


def generate(out: Path, seeds, max_rounds=5):
    """Build, solve and keep cases. A clinic (other than D1) that the reference solver fails on, or whose world
    check fails, is rebuilt with its next sub-seed; D1 and the other clinics stay exactly as they were. A case
    whose D1 fails is not kept."""
    from .__main__ import write_agent_files
    from .solver import solve_case
    out.mkdir(parents=True, exist_ok=True)
    log = []
    for seed in seeds:
        case = out / f"d1_case_{seed:04d}"
        subseeds, history = {}, []
        res, w, problems = None, None, []
        for _ in range(max_rounds):
            if case.exists():
                shutil.rmtree(case)
            (case / "hidden").mkdir(parents=True)
            w = build_world(seed, subseeds)
            problems = group_check(w)
            bad = sorted({_clinic_of(p) for p in problems} - {None})
            if any(_clinic_of(p) is None for p in problems):
                break                                    # D1 itself is unusable
            if bad:
                history.append({"subseeds": dict(subseeds), "world_problems": problems})
                for k in bad:
                    subseeds[k] = subseeds.get(k, 0) + 1
                continue
            w.budget = 100_000
            save_world(w, case / "hidden" / "world.json")
            res = solve_case(case)
            if res.get("error"):
                break                                    # D1's solver failed: not kept
            failing = sorted({k.split(".")[0] for k, ok in res["critical"].items() if not ok})
            history.append({"subseeds": dict(subseeds), "failing": failing, "total": res["total"]})
            if not failing or "D1" in failing:
                break
            for k in failing:
                subseeds[k] = subseeds.get(k, 0) + 1
        if res is None or res.get("error") or not res["full_pass"] or problems:
            entry = {"case": case.name, "kept": False, "problems": problems + ([res["error"]] if res and res.get("error")
                                                                                 else []),
                     "total": res["total"] if res else 0, "history": history,
                     "critical": res.get("critical", {}) if res else {}}
            log.append(entry)
            print(json.dumps(entry), flush=True)
            continue
        spent = res["credits_spent"]
        w.budget = int(math.ceil(spent * BUDGET_FACTOR / 10) * 10)
        save_world(w, case / "hidden" / "world.json")
        write_agent_files(w, case / "agent_visible")
        res = solve_case(case)          # again, under the real budget
        (case / "hidden" / "reference_grade.json").write_text(json.dumps(res, indent=1))
        problems = group_check(w) + ([res["error"]] if res.get("error") else [])
        entry = {"case": case.name, "budget": w.budget, "spent": res["credits_spent"], "total": res["total"],
                 "full_pass": res["full_pass"], "kept": res["full_pass"] and not problems, "problems": problems,
                 "subseeds": subseeds, "history": history, "critical": res["critical"], "notes": res["notes"],
                 "totals": res.get("totals")}
        log.append(entry)
        print(json.dumps(entry), flush=True)
    (out / f"generation_log_{seeds[0]}.json").write_text(json.dumps(log, indent=1))
