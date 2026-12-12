#!/usr/bin/env python3
"""Laboratory client. Usage:

  python3 lab.py ORDER <ASSAY> <SAMPLE> [<chrom> <start> <end>] [<tissue>]
  python3 lab.py BATCH <file>        one order per line, e.g. "LONG_READ P0012 chr3 1000000 1300000"
  python3 lab.py BALANCE
  python3 lab.py LEDGER
  python3 lab.py VALIDATE <file>     a JSON object {"V001": true, "V002": false, ...} for every validation person

Results are written under data/<sample>/. See assays.md.
"""
import json
import sys
import time
import uuid
from pathlib import Path

HERE = Path(__file__).resolve().parent
Q = HERE / ".lab"


def call(req, timeout=900):
    rid = uuid.uuid4().hex
    (Q / "requests").mkdir(parents=True, exist_ok=True)
    tmp = Q / "requests" / (rid + ".tmp")
    tmp.write_text(json.dumps(req))
    tmp.rename(Q / "requests" / (rid + ".json"))
    resp = Q / "responses" / (rid + ".json")
    t0 = time.time()
    while not resp.exists():
        if time.time() - t0 > timeout:
            sys.exit("no answer from the laboratory (is it running?)")
        time.sleep(0.05)
    out = json.loads(resp.read_text())
    resp.unlink()
    return out


def main(argv):
    if not argv:
        sys.exit(__doc__)
    cmd = argv[0].upper()
    if cmd == "ORDER":
        out = call({"cmd": "orders", "orders": [" ".join(argv[1:])]})
    elif cmd == "BATCH":
        lines = [l.strip() for l in Path(argv[1]).read_text().splitlines() if l.strip() and not l.startswith("#")]
        out = call({"cmd": "orders", "orders": lines})
    elif cmd == "BALANCE":
        out = call({"cmd": "balance"})
    elif cmd == "LEDGER":
        out = call({"cmd": "ledger"})
    elif cmd == "VALIDATE":
        out = call({"cmd": "validate", "calls": json.loads(Path(argv[1]).read_text())})
    else:
        sys.exit(__doc__)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
