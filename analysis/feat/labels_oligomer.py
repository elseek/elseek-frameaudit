# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Both label definitions, with and without the antigen's own copies.

The published definition is a surface residue that loses accessibility when the
antibody binds, so it reads two accessible-area calculations and a surface gate,
and every one of those three depends on which chains are in the model. The
coordinate definition is a heavy atom within 4.5 A of an antibody atom, which
reads no accessible area at all.

The expectation is therefore that the published definition moves when the
antigen's own copies are added and the coordinate definition does not move at
all. The second half of that is true by construction rather than by luck, so
what is measured here is whether the implementation has a coupling the
reasoning does not: a non-zero change in the contact set would be a bug, not a
finding. The first half is a real quantity and is what the table is for.
"""
import json, os, random, sys, time
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import numpy as np

from episieve import benchset
from episieve.benchset import (MAX_ASA, MIN_BURIAL, SURFACE_RSA, THREE_TO_ONE,
                               _residue_sasa, entity_positions)

ROOT = Path(os.environ.get("EPISIEVE_WORK")
            or Path(__file__).resolve().parents[2] / "work")
CIF = ROOT / "bench" / "cif"
OUT = ROOT / "feat" / "labels_oligomer.jsonl"
SAMPLE = int(os.environ.get("LAB_SAMPLE", "120"))
WORKERS = int(os.environ.get("LAB_WORKERS", "2"))
from episieve.complexes import CONTACT_CUTOFF as CUTOFF


def model_of(cif_text, pdb_id, keep):
    import io, warnings
    from Bio.PDB.MMCIFParser import MMCIFParser

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        st = MMCIFParser(QUIET=True).get_structure(pdb_id, io.StringIO(cif_text))
    model = next(iter(st))
    for cid in [c.id for c in model]:
        if cid not in keep:
            model.detach_child(cid)
    return model


def published(chain, antibody, extra, index, n_entity):
    """The published definition, with ``extra`` chains in both calculations."""
    free = _residue_sasa([chain] + extra)
    bound = _residue_sasa([chain] + extra + antibody)
    surface, buried = set(), set()
    for res in chain:
        one = THREE_TO_ONE.get(res.get_resname())
        if one is None:
            continue
        pos = index.get((res.id[1], res.id[2]))
        if pos is None or not 1 <= pos <= n_entity:
            continue
        a_free = free.get((chain.id, res.id))
        a_bound = bound.get((chain.id, res.id))
        if a_free is None or a_bound is None:
            continue
        rsa_free = a_free / MAX_ASA[one]
        if rsa_free < SURFACE_RSA:
            continue
        surface.add(pos)
        if rsa_free - a_bound / MAX_ASA[one] >= MIN_BURIAL:
            buried.add(pos)
    return surface, buried


def contacts(chain, antibody, index, n_entity, cutoff=4.5):
    """The coordinate definition. No accessible area is read."""
    from Bio.PDB.NeighborSearch import NeighborSearch

    atoms = [a for c in antibody for a in c.get_atoms()
             if a.element not in ("H", "D")]
    if not atoms:
        return set()
    search = NeighborSearch(atoms)
    out = set()
    for res in chain:
        if res.get_resname() not in THREE_TO_ONE:
            continue
        pos = index.get((res.id[1], res.id[2]))
        if pos is None or not 1 <= pos <= n_entity:
            continue
        for atom in res:
            if atom.element in ("H", "D"):
                continue
            if search.search(atom.coord, cutoff, level="A"):
                out.add(pos)
                break
    return out


def one(case):
    pdb, chain_id, ab, sibs, n_entity = case
    try:
        cif = (CIF / f"{pdb}_updated.cif").read_text()
        index = entity_positions(cif).get(chain_id, {})
        keep = [chain_id, *ab, *sibs]
        model = model_of(cif, pdb, keep)
        ids = {c.id for c in model}
        if chain_id not in ids:
            return {"pdb": pdb, "chain": chain_id, "error": "subject missing"}
        chain = model[chain_id]
        antibody = [model[c] for c in ab if c in ids]
        extra = [model[c] for c in sibs if c in ids]
        if not antibody:
            return {"pdb": pdb, "chain": chain_id, "error": "antibody missing"}

        s_mono, b_mono = published(chain, antibody, [], index, n_entity)
        s_olig, b_olig = published(chain, antibody, extra, index, n_entity)
        # The contact set is computed twice over models that differ only in
        # chains the calculation never looks at, which is the check.
        c_mono = contacts(chain, antibody, index, n_entity, CUTOFF)
        model2 = model_of(cif, pdb, [chain_id, *ab])
        c_olig = contacts(model2[chain_id], [model2[c] for c in ab
                                             if c in {x.id for x in model2}],
                          index, n_entity, CUTOFF)
    except Exception as exc:                               # noqa: BLE001
        return {"pdb": pdb, "chain": chain_id,
                "error": f"{type(exc).__name__}: {exc}"[:140]}

    return {"pdb": pdb, "chain": chain_id, "siblings": len(sibs),
            "n_entity": n_entity,
            "surface_mono": len(s_mono), "surface_olig": len(s_olig),
            "surface_lost": len(s_mono - s_olig),
            "surface_gained": len(s_olig - s_mono),
            "buried_mono": len(b_mono), "buried_olig": len(b_olig),
            "buried_lost": len(b_mono - b_olig),
            "buried_gained": len(b_olig - b_mono),
            "contact_mono": len(c_mono), "contact_olig": len(c_olig),
            "contact_changed": len(c_mono ^ c_olig),
            "contact_not_surface_olig": len(c_mono - s_olig),
            "buried_not_surface_olig": len(b_mono - s_olig)}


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
            sibs = sorted({c for s in asm if a["chain"] in s for c in s
                           if c != a["chain"] and seqs.get(c)
                           and seqs[c] == a.get("seq")})
            if not sibs or not (CIF / f"{r['pdb']}_updated.cif").exists():
                continue
            seen.add(a["chain"])
            out.append((r["pdb"], a["chain"], list(a.get("ab") or []), sibs,
                        int(a.get("entity") or 0)))
    random.Random(20260101).shuffle(out)
    return out[:SAMPLE]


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
    print(f"chains to measure {len(jobs)}  done {len(done)}", flush=True)
    t0 = time.time()
    with OUT.open("a") as fh, Pool(WORKERS) as pool:
        for i, rec in enumerate(pool.imap_unordered(one, jobs, chunksize=1), 1):
            fh.write(json.dumps(rec) + "\n")
            fh.flush()
            if i % 10 == 0:
                el = time.time() - t0
                print(f"  {i}/{len(jobs)}  {el/60:.1f} min  "
                      f"eta {(len(jobs)-i)*el/i/60:.0f} min", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
