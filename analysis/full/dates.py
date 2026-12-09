# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Deposition dates for the built entries, from PDBe's search index.

The updated coordinate files PDBe serves are stripped of
``_pdbx_database_status``, so the deposition date is not in the cache and has
to be asked for. It is asked for in batches rather than per entry: the
question is a property of the set, not of any one file.
"""
import json
import os
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
URL = "https://www.ebi.ac.uk/pdbe/search/pdb/select"
BATCH = 200

rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
ids = sorted({r["pdb"] for r in rows if "error" not in r})
print(f"entries {len(ids)}", flush=True)

out_path = ROOT / "full" / "dates.json"
got = json.loads(out_path.read_text()) if out_path.exists() else {}
todo = [i for i in ids if i not in got]
print(f"to ask {len(todo)}", flush=True)

for start in range(0, len(todo), BATCH):
    chunk = todo[start:start + BATCH]
    query = "pdb_id:(" + " OR ".join(chunk) + ")"
    body = urllib.parse.urlencode({
        "q": query, "fl": "pdb_id,deposition_date",
        "rows": "20000", "wt": "json"}).encode()
    req = urllib.request.Request(URL, data=body,
                                 headers={"Accept": "application/json"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=120) as fh:
                docs = json.load(fh)["response"]["docs"]
            break
        except Exception as exc:                            # noqa: BLE001
            if attempt == 3:
                print(f"  failed at {start}: {exc}", file=sys.stderr)
                docs = []
            else:
                time.sleep(2 * (attempt + 1))
    for d in docs:
        date = (d.get("deposition_date") or "")[:10]
        if d.get("pdb_id") and date:
            got[d["pdb_id"]] = date
    out_path.write_text(json.dumps(got))
    print(f"  {min(start + BATCH, len(todo))}/{len(todo)}  have {len(got)}",
          flush=True)

missing = [i for i in ids if i not in got]
print(f"dated {len(got)}   missing {len(missing)}")
if missing[:10]:
    print("  e.g.", missing[:10])
