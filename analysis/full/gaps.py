# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Internal breaks in the modelled antigen chain, by method.

A chain can be 95% modelled and still be missing a loop that runs straight
through an epitope. The count of absent residues does not show that; the
internal runs do. A residue inside such a run is not labelled anything,
positive or negative, so the hole is not noise in the labels but a silent
reduction of the surface the comparison is made over, and it has to be
reported per method because the two methods lose different parts of a chain.
"""
import json, os, random, sys, time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path
from statistics import median

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve.benchset import entity_positions

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
CIF = ROOT / "bench" / "cif"
PER = int(os.environ.get("GAP_PER_METHOD", "400"))
WORKERS = int(os.environ.get("GAP_WORKERS", "3"))
XRAY = "X-ray diffraction"
EM = "Electron Microscopy"


def one(job):
    pdb, want, chains_wanted = job
    path = CIF / f"{pdb}_updated.cif"
    if not path.exists():
        return {"pdb": pdb, "error": "not cached"}
    try:
        index = entity_positions(path.read_text())
    except Exception as exc:                               # noqa: BLE001
        return {"pdb": pdb, "error": f"{type(exc).__name__}"}
    out = {"pdb": pdb, "method": want, "chains": []}
    for chain, entry in index.items():
        if chain not in chains_wanted:
            continue
        pos = sorted(set(entry.values()))
        if len(pos) < 2:
            continue
        runs = []
        for a, b in zip(pos, pos[1:]):
            if b - a > 1:
                runs.append(b - a - 1)
        out["chains"].append({"chain": chain, "modelled": len(pos),
                              "span": pos[-1] - pos[0] + 1,
                              "runs": runs})
    return out


def main():
    rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
    meta = json.loads((ROOT / "full" / "method.json").read_text())
    by = {XRAY: [], EM: []}
    for r in rows:
        if "error" in r:
            continue
        m = (meta.get(r["pdb"], {}).get("method") or "?").strip()
        if m not in by:
            continue
        want = [a["chain"] for a in (r.get("antigens") or []) if a.get("passes")]
        if want:
            by[m].append((r["pdb"], m, want))
    jobs = []
    rng = random.Random(20260101)
    for m, items in by.items():
        rng.shuffle(items)
        jobs.extend(items[:PER])
    print(f"entries to parse {len(jobs)}", flush=True)

    t0 = time.time()
    got = []
    with Pool(WORKERS) as pool:
        for i, rec in enumerate(pool.imap_unordered(one, jobs, chunksize=4), 1):
            got.append(rec)
            if i % 200 == 0:
                print(f"  {i}/{len(jobs)}  {(time.time()-t0)/60:.1f} min",
                      flush=True)
    (ROOT / "full" / "gaps.json").write_text(json.dumps(got))

    print()
    print("## Internal breaks in the modelled antigen chain\n")
    print(f"| {'method':<22} | {'chains':>6} | {'with a break':>12} | "
          f"{'breaks each':>11} | {'median break':>12} | "
          f"{'longest':>7} | {'break >=5':>10} |")
    print(f"|{'-' * 24}|{'-' * 8}|{'-' * 14}|{'-' * 13}|{'-' * 14}|"
          f"{'-' * 9}|{'-' * 12}|")
    for want in (XRAY, EM):
        ch = [c for r in got if r.get("method") == want
              for c in r.get("chains") or []]
        if not ch:
            continue
        withbreak = [c for c in ch if c["runs"]]
        allruns = [n for c in ch for n in c["runs"]]
        big = sum(1 for c in ch if any(n >= 5 for n in c["runs"]))
        print(f"| {want:<22} | {len(ch):6} | "
              f"{len(withbreak):4} {len(withbreak)/len(ch):6.1%} | "
              f"{len(allruns)/len(ch):11.2f} | "
              f"{median(allruns) if allruns else 0:12.0f} | "
              f"{max(allruns) if allruns else 0:7} | "
              f"{big:4} {big/len(ch):5.1%} |")

    print("\n## Residues lost inside the modelled span\n")
    print(f"| {'method':<22} | {'chains':>6} | {'median lost':>11} | "
          f"{'mean lost':>9} | {'>=5% of span lost':>17} |")
    print(f"|{'-' * 24}|{'-' * 8}|{'-' * 13}|{'-' * 11}|{'-' * 19}|")
    for want in (XRAY, EM):
        ch = [c for r in got if r.get("method") == want
              for c in r.get("chains") or []]
        if not ch:
            continue
        frac = sorted(sum(c["runs"]) / c["span"] for c in ch)
        t5 = sum(1 for x in frac if x >= 0.05)
        print(f"| {want:<22} | {len(ch):6} | {median(frac):11.2%} | "
              f"{sum(frac)/len(frac):9.2%} | {t5:5} {t5/len(ch):10.1%} |")


if __name__ == "__main__":
    main()
