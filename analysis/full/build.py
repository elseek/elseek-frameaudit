# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Read every filtered entry once, resumably, recording what the paper needs."""
import csv, json, os, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
CACHE = ROOT / "bench" / "cif"
OUT = ROOT / "full" / "entries.jsonl"
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

WORKERS = int(os.environ.get("BUILD_WORKERS", "6"))


def one(ext):
    from episieve import benchset, structure
    rec = {"ext": ext}
    try:
        code = benchset.pdb_code(ext)
        rec["pdb"] = code
        t0 = time.time()
        cif = structure.fetch_cif(code, CACHE, require_sifts=False)
        rec["fetch_s"] = round(time.time() - t0, 2)
        rec["cif_bytes"] = len(cif.encode())
        e = benchset.read_entry(code, cif, hmm_cpu=1)
        rec["read_s"] = round(time.time() - t0 - rec["fetch_s"], 2)
        # The depositor's own UniProt reference, per author chain. Recorded
        # here rather than in a second pass, because finding an unbound
        # structure of the same protein needs it for every antigen and a
        # second pass means reading 8 GB of coordinates again.
        rec["accessions"] = structure.uniprot_only(
            structure.declared_accessions(cif))
        rec.update(
            skipped=e.skipped,
            ig_chains=e.ig_chains,
            antibodies=[list(g) for g in e.antibodies],
            assemblies=[list(s) for s in e.assemblies],
            needs_symmetry=e.needs_symmetry,
            crossings=[[c, list(g), n] for c, g, n in e.crossings],
            bystanders=list(e.bystanders),
            our_ag_chains=sorted(e.our_antigen_chains),
            antigens=[{"chain": a.chain, "ab": list(a.antibody),
                       "germlines": list(a.germlines),
                       "entity": a.entity_length, "modelled": len(a.modelled),
                       "frac": round(a.modelled_fraction, 4),
                       "n_surface": len(a.surface), "n_buried": len(a.buried),
                       "n_contact": len(a.contact),
                       "buried": list(a.buried), "contact": list(a.contact),
                       "surface": list(a.surface),
                       "passes": a.passes(), "seq": a.sequence}
                      for a in e.antigens],
        )
    except Exception as exc:
        rec["error"] = f"{type(exc).__name__}: {exc}"[:300]
    return rec


def main():
    pool = json.load(open(ROOT / "bench" / "funnel_entries.json"))["b_literal"]
    done = set()
    if OUT.exists():
        with OUT.open() as fh:
            for line in fh:
                try:
                    done.add(json.loads(line)["ext"])
                except Exception:
                    pass
    todo = [e for e in pool if e not in done]
    print(f"pool {len(pool)}  done {len(done)}  todo {len(todo)}  workers {WORKERS}",
          flush=True)
    t0 = time.time()
    n = 0
    with OUT.open("a") as fh, ProcessPoolExecutor(max_workers=WORKERS) as ex:
        futs = {ex.submit(one, e): e for e in todo}
        for fut in as_completed(futs):
            rec = fut.result()
            fh.write(json.dumps(rec) + "\n")
            n += 1
            if n % 100 == 0:
                fh.flush()
                el = time.time() - t0
                print(f"  {n}/{len(todo)}  {el/60:.1f} min  "
                      f"{el/n:.2f} s/entry  eta {(len(todo)-n)*el/n/60:.0f} min",
                      flush=True)
    print(f"done {n} in {(time.time()-t0)/60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
