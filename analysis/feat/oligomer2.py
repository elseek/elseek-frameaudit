# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""The same comparison, keeping the per-residue values so the cut can be read.

A count of residues crossing a single accessibility threshold cannot say
whether the threshold was crossed by a hair or by a wide margin, and the two
mean different things: the first is an artefact of where the cut was put, the
second is a residue that is not on the surface of the particle at all. This
records both accessibilities for every residue so the distribution can be
reported instead of one count.
"""
import json, os, random, sys, time
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import numpy as np

from episieve import featurise
from episieve.benchset import SURFACE_RSA

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
CIF = ROOT / "bench" / "cif"
OUT = ROOT / "feat" / "oligomer_residues.jsonl"
SAMPLE = int(os.environ.get("OLIG_SAMPLE", "120"))
WORKERS = int(os.environ.get("OLIG_WORKERS", "2"))


def cases():
    rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
    out = []
    for r in rows:
        if "error" in r:
            continue
        ags = r.get("antigens") or []
        asm = [set(a) for a in (r.get("assemblies") or [])]
        seqs = {a["chain"]: a.get("seq") for a in ags}
        seen = set()
        for a in ags:
            if not a.get("passes") or a["chain"] in seen:
                continue
            sibs = {c for s in asm if a["chain"] in s for c in s
                    if c != a["chain"] and seqs.get(c)
                    and seqs[c] == a.get("seq")}
            if not sibs or not (CIF / f"{r['pdb']}_updated.cif").exists():
                continue
            seen.add(a["chain"])
            out.append((r["pdb"], a["chain"], sorted(sibs),
                        sorted(set(a.get("contact") or [])
                               | set(a.get("buried") or []))))
    random.Random(20260101).shuffle(out)
    return out[:SAMPLE]


def one(case):
    pdb, chain, sibs, labels = case
    try:
        cif = (CIF / f"{pdb}_updated.cif").read_text()
        mono = featurise.chain_features(cif, chain, pdb_id=pdb, keep=())
        olig = featurise.chain_features(cif, chain, pdb_id=pdb, keep=sibs)
    except Exception as exc:                               # noqa: BLE001
        return {"pdb": pdb, "chain": chain,
                "error": f"{type(exc).__name__}: {exc}"[:120]}
    at = {p: i for i, p in enumerate(olig.positions)}
    keep = [(i, at[p]) for i, p in enumerate(mono.positions) if p in at]
    lab = set(labels)
    return {"pdb": pdb, "chain": chain, "siblings": len(sibs),
            "positions": [mono.positions[i] for i, _ in keep],
            "rsa_mono": [float(mono.values["rsa"][i]) for i, _ in keep],
            "rsa_olig": [float(olig.values["rsa"][j]) for _, j in keep],
            "label": [bool(mono.positions[i] in lab) for i, _ in keep]}


def main():
    jobs = cases()
    done = set()
    if OUT.exists():
        for line in OUT.open():
            try:
                rec = json.loads(line)
                done.add((rec["pdb"], rec["chain"]))
            except Exception:                              # noqa: BLE001
                pass
    jobs = [j for j in jobs if (j[0], j[1]) not in done]
    print(f"chains to measure {len(jobs)}  already done {len(done)}",
          flush=True)
    t0 = time.time()
    with OUT.open("a") as fh, Pool(WORKERS) as pool:
        for i, rec in enumerate(pool.imap_unordered(one, jobs, chunksize=1), 1):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            if i % 10 == 0:
                el = time.time() - t0
                print(f"  {i}/{len(jobs)}  {el/60:.1f} min"
                      f"  eta {(len(jobs)-i)*el/i/60:.0f} min", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
