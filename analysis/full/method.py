# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Read the experimental method and the reported resolution from the cached files.

The method is taken from the depositor's own ``_exptl.method`` rather than from a
secondary summary table, because the stratification it feeds is an argument about
what the B column of a given file means and so has to rest on that file.
Resolution comes from the refinement record for a diffraction experiment and from
the reconstruction record for a reconstruction, which are different quantities
reported under different names and are therefore read separately.
"""
import json
import os
from pathlib import Path

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
CIF = ROOT / "bench" / "cif"

WANT = {
    "_exptl.method": "method",
    "_refine.ls_d_res_high": "res_refine",
    "_reflns.d_resolution_high": "res_reflns",
    "_em_3d_reconstruction.resolution": "res_em",
    "_pdbx_database_status.recvd_initial_deposition_date": "deposited",
}


def unquote(text: str) -> str:
    text = text.strip()
    if len(text) >= 2 and text[0] == text[-1] and text[0] in "'\"":
        return text[1:-1]
    return text


def read(path: Path) -> dict:
    out: dict = {}
    loops: list = []
    with path.open(encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("_atom_site."):
                break
            if not line.startswith("_"):
                continue
            key = line.split(None, 1)[0]
            if key not in WANT:
                continue
            rest = line[len(key):].strip()
            if not rest:          # a loop header, or a value on the next line
                loops.append(WANT[key])
                continue
            out[WANT[key]] = unquote(rest)
    return out


rows = {}
for path in sorted(CIF.glob("*_updated.cif")):
    pdb_id = path.name.split("_")[0]
    rows[pdb_id] = read(path)

(ROOT / "full" / "method.json").write_text(json.dumps(rows))
print("files", len(rows))
from collections import Counter
print(Counter(r.get("method", "?") for r in rows.values()).most_common())
dep = sum(1 for r in rows.values() if r.get("deposited") not in (None, ".", "?"))
print("with a deposition date", dep)
have = sum(1 for r in rows.values()
           if any(r.get(k) not in (None, ".", "?") for k in
                  ("res_refine", "res_reflns", "res_em")))
print("with a resolution", have)
