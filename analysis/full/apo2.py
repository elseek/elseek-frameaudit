# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Where the first antibody-free reference is found, and what a cap would cost.

The cap on how many candidates to examine per protein is not chosen: it is
read off the rank at which the first usable reference actually appears. Each
accession's candidates are walked in order until one is usable or the ceiling
is reached, and the rank is recorded, so what any cap would have yielded is a
lookup rather than a second run.

Precedent for requiring an unbound structure at all rather than capping a
search: the protein-protein docking benchmark admits a complex only when
unbound structures of its components exist (doi:10.1002/prot.22830,
doi:10.1016/j.jmb.2015.07.016). Its requirement is stricter than ours, since
it needs the unbound form of both partners and we need only the antigen's.
"""
import csv, json, os, sys, time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import complexes, structure                        # noqa: E402

CIF = ROOT / "apo" / "cif"
CIF.mkdir(parents=True, exist_ok=True)
LISTED = ROOT / "full" / "accession_entries.json"
WALKED = ROOT / "full" / "accession_walk.json"
CEILING = int(os.environ.get("APO_CEILING", "50"))
WALK_WORKERS = int(os.environ.get("APO_WALK_WORKERS", "6"))
SAMPLE = int(os.environ.get("APO_SAMPLE", "50"))

rows = [json.loads(l) for l in (ROOT / "full" / "entries.jsonl").open()]
ok = [r for r in rows if "error" not in r]

antibody_entries = {r["PDB"].lower() for r in csv.DictReader(
    open(ROOT / "abdb" / "sabdab_summary_all.csv", newline="",
         encoding="utf-8"))}
antibody_entries |= {r["pdb"].lower() for r in ok if "pdb" in r}

antigens = []
for r in ok:
    accs = r.get("accessions") or {}
    for a in r.get("antigens") or []:
        if a.get("passes"):
            antigens.append({"pdb": r["pdb"], "chain": a["chain"],
                             "accessions": accs.get(a["chain"]) or []})

# --- the three limits, kept apart because they are different facts -------
no_accession = [a for a in antigens if not a["accessions"]]
with_acc = [a for a in antigens if a["accessions"]]
wanted = sorted({acc for a in with_acc for acc in a["accessions"]})
print(f"antigen chains passing the chain filters : {len(antigens)}")
print(f"  (1) no UniProt accession               : {len(no_accession)}"
      f"   {len(no_accession)/max(len(antigens),1):.2%}")
print(f"distinct accessions                      : {len(wanted)}")

listed = json.loads(LISTED.read_text()) if LISTED.exists() else {}
todo = [a for a in wanted if a not in listed]
if todo:
    print(f"  listing {len(todo)} accessions at PDBe", flush=True)

    def enumerate_one(acc):
        try:
            return acc, [{"pdb_id": e["pdb_id"], "resolution": e.get("resolution"),
                          "method": e.get("method"), "coverage": e.get("coverage"),
                          "n_chains": e.get("n_chains")}
                         for e in complexes.unbound_candidates(
                             acc, exclude=antibody_entries)]
        except structure.StructureUnavailable as exc:
            return acc, {"error": str(exc)}
        except Exception as exc:
            return acc, {"error": f"{type(exc).__name__}: {exc}"[:160]}

    t0 = time.time()
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(enumerate_one, a): a for a in todo}
        for i, fut in enumerate(as_completed(futs), 1):
            acc, res = fut.result()
            listed[acc] = res
            if i % 250 == 0:
                LISTED.write_text(json.dumps(listed))
                el = time.time() - t0
                print(f"    {i}/{len(todo)}  {el/60:.1f} min"
                      f"  eta {(len(todo)-i)*el/i/60:.0f} min", flush=True)
    LISTED.write_text(json.dumps(listed))

unmapped = {a for a, v in listed.items() if isinstance(v, dict)}
mapped = {a: v for a, v in listed.items() if isinstance(v, list)}
print(f"  (2) no PDBe mapping for the accession   : {len(unmapped)}"
      f"   of {len(listed)} queried  {len(unmapped)/max(len(listed),1):.1%}")
print(f"accessions with candidates to walk       : "
      f"{sum(1 for v in mapped.values() if v)}")

# --- walk the candidates in order, stopping at the first usable ----------
pool = [a for a in sorted(mapped) if mapped[a]]
if SAMPLE and SAMPLE < len(pool):
    # A seeded random draw, not the first fifty alphabetically: accession
    # prefixes are not arbitrary, and a run of A0A... entries would be a sample
    # of TrEMBL rather than of this benchmark's antigens.
    import random
    pool = sorted(random.Random(20260101).sample(pool, SAMPLE))
walked = json.loads(WALKED.read_text()) if WALKED.exists() else {}
todo = [a for a in pool if a not in walked]
_chains = defaultdict(int)
for _a in with_acc:
    for _acc in _a["accessions"]:
        _chains[_acc] += 1
print(f"\nwalking {len(todo)} accessions, ceiling {CEILING} candidates each")
print(f"  the sample accounts for {sum(_chains[a] for a in pool)} of "
      f"{sum(_chains.values())} accession-chain pairs "
      f"({sum(_chains[a] for a in pool)/max(sum(_chains.values()),1):.1%})",
      flush=True)


def walk(acc):
    seen = []
    for rank, cand in enumerate(mapped[acc][:CEILING], 1):
        try:
            v = complexes.partner_state(cand["pdb_id"], acc, cache_dir=CIF,
                                        hmm_cpu=1)
            seen.append({"rank": rank, "pdb": cand["pdb_id"], "state": v.state,
                         "chain": v.chain,
                         "resolution": cand.get("resolution")})
            if v.usable:
                return acc, {"rank": rank, "state": v.state, "trail": seen}
        except Exception as exc:
            seen.append({"rank": rank, "pdb": cand["pdb_id"],
                         "state": f"error: {type(exc).__name__}"})
    return acc, {"rank": None, "state": None, "trail": seen}


if todo:
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=WALK_WORKERS) as ex:
        futs = {ex.submit(walk, a): a for a in todo}
        for i, fut in enumerate(as_completed(futs), 1):
            acc, res = fut.result()
            walked[acc] = res
            if i % 10 == 0:
                WALKED.write_text(json.dumps(walked))
                el = time.time() - t0
                print(f"    {i}/{len(todo)}  {el/60:.1f} min"
                      f"  eta {(len(todo)-i)*el/i/60:.0f} min", flush=True)
    WALKED.write_text(json.dumps(walked))

done = {a: v for a, v in walked.items() if a in set(pool)}
found = {a: v for a, v in done.items() if v["rank"]}
print()
print(f"=== where the first usable reference appears ({len(done)} accessions) ===")
print(f"found within the ceiling : {len(found)}  {len(found)/max(len(done),1):.1%}")
print(f"  as apo                 : "
      f"{sum(1 for v in found.values() if v['state'] == 'apo')}")
print(f"  as homo_oligomer       : "
      f"{sum(1 for v in found.values() if v['state'] == 'homo_oligomer')}")
ranks = sorted(v["rank"] for v in found.values())
if ranks:
    print(f"rank of the first usable candidate: median {ranks[len(ranks)//2]}"
          f"  mean {sum(ranks)/len(ranks):.1f}  max {ranks[-1]}")
    for cap in (1, 2, 3, 5, 10, 20, 50):
        n = sum(1 for r in ranks if r <= cap)
        print(f"  cap {cap:>2}: {n:4} of {len(done)} accessions resolved"
              f"  {n/max(len(done),1):.1%}"
              f"   (cap 5 would miss {len([r for r in ranks if r > 5])})")
        if cap >= CEILING:
            break
print()
states = Counter(s["state"] for v in done.values() for s in v["trail"])
print("=== states of every candidate examined ===")
for k, n in states.most_common():
    print(f"  {n:5}  {k}")
print(f"  downloads spent: {sum(len(v['trail']) for v in done.values())}")
print()
print("=== (3) no reference within the ceiling ===")
missing = [a for a, v in done.items() if not v["rank"]]
print(f"accessions: {len(missing)}")
chain_by_acc = defaultdict(list)
for a in with_acc:
    for acc in a["accessions"]:
        chain_by_acc[acc].append(a)
print(f"antigen chains they account for: "
      f"{sum(len(chain_by_acc[a]) for a in missing)}")
