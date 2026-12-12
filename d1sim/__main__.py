"""D1 discovery task.

  python3 -m d1sim generate OUT_DIR SEED [SEED ...]     build cases (hidden truth + agent files)
  python3 -m d1sim prepare-run CASE RUN_DIR              fresh agent folder for one attempt
  python3 -m d1sim serve CASE RUN_DIR                    run the laboratory for that folder (leave it running)
  python3 -m d1sim grade CASE RUN_DIR [SUBMISSION]       score a submission (default RUN_DIR/submission.json)
  python3 -m d1sim solve CASE                            reference solver in a scratch run; prints its grade
"""
from __future__ import annotations

import json
import shutil
import sys
from pathlib import Path

from .case import load_world, save_world, visible_files
from .docs import assays_md, prompt_md
from .grade import grade

PKG = Path(__file__).resolve().parent


def write_agent_files(w, run: Path):
    run.mkdir(parents=True, exist_ok=True)
    files = visible_files(w)
    files["prompt.md"] = prompt_md(w)
    files["assays.md"] = assays_md(w)
    for name, text in files.items():
        f = run / name
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(text)
    shutil.copy(PKG / "client_lab.py", run / "lab.py")
    (run / "data").mkdir(exist_ok=True)
    (run / ".lab" / "requests").mkdir(parents=True, exist_ok=True)
    (run / ".lab" / "responses").mkdir(parents=True, exist_ok=True)


def prepare_run(case: Path, run: Path):
    if run.exists() and any(run.iterdir()):
        sys.exit(f"{run} is not empty")
    w = load_world(case / "hidden" / "world.json")
    write_agent_files(w, run)
    from .lab import Lab
    lab = Lab(case, run)
    if lab.ledger["orders"]:
        lab.ledger.update(spent=0, orders=[])
        lab._save()
    print(json.dumps({"agent_folder": str(run.resolve()), "budget": w.budget,
                      "serve": f"python3 -m d1sim serve {case} {run}"}, indent=1))


def main(argv=None):
    argv = list(argv or sys.argv[1:])
    if not argv:
        sys.exit(__doc__)
    cmd = argv.pop(0)
    if cmd == "generate":
        from .build import generate
        generate(Path(argv[0]), [int(s) for s in argv[1:]])
    elif cmd == "prepare-run":
        prepare_run(Path(argv[0]), Path(argv[1]))
    elif cmd == "serve":
        from .lab import Lab
        Lab(Path(argv[0]), Path(argv[1])).serve()
    elif cmd == "grade":
        case, run = Path(argv[0]), Path(argv[1])
        sub = Path(argv[2]) if len(argv) > 2 else run / "submission.json"
        w = load_world(case / "hidden" / "world.json")
        from .lab import Lab
        res = grade(w, json.loads(sub.read_text()))
        res["credits_spent"] = Lab(case, run).ledger["spent"]
        print(json.dumps(res, indent=1))
    elif cmd == "solve":
        from .solver import solve_case
        print(json.dumps(solve_case(Path(argv[0])), indent=1))
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
