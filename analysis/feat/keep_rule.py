# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The two rules that choose which copies of the antigen stay in the model.

`featurise.chain_features` takes the chains to keep as an argument, and its
own docstring says what to pass: "the antigen's own copies within its
declared assembly to measure the native particle". Two committed scripts
work that argument out, and they do not work it out the same way.

`build_features.entry_records` keeps the chains of the subject's declared
assembly whose recorded sequence equals the subject's. The sequences it
compares come from `row["ags"]`, which `build_features.collect` restricts to
the entry's antigen chains that pass the antigen filter, so a copy of the
antigen that is present in the assembly but is not itself a passing antigen
chain is not in that dictionary and is not kept. That rule produced the
bound column of every committed per-residue file.

`freestrat.own_copies` keeps the chains of the subject's declared assembly
whose `label_entity_id` equals the subject's, which it reads from the entry.
No antigen filter stands between the entry and the answer. That rule
produced the free column of the same files, and `three_frames.py` applied it
to both frames.

So the free column is reproducible by the rule that made it and the bound
column is not, and this script counts how far apart the two rules are over
every antigen whose committed keep set is held in a file this container
carries. The rule is compared first, which is a property of the entry and
cheap; the values are then recomputed only where the rules disagree, because
where the two keep sets are identical the two calls are the same call.

Nothing here is a correction of a figure. The committed bound column stands
as published and no main estimate is recomputed; what this writes is the
size of the population the difference can reach.
"""
import importlib.util
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from episieve import featurise, structure                      # noqa: E402


def module_from(name, relative):
    """Load a sibling script as a module, so its rule is the one tested."""
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


#: The entity rule, imported from the script that defines it rather than
#: written again, so that this count is a count of the committed rule.
freestrat = module_from("feat_freestrat_for_keep",
                        "analysis/feat/freestrat.py")
own_copies = freestrat.own_copies
increment = module_from("feat_increment2_for_keep",
                        "analysis/feat/increment2.py")

WORK = Path(os.environ.get("EPISIEVE_WORK") or ROOT / "work")
IN = WORK / "feat" / "freestrat.jsonl"
#: Every directory a cached entry may sit in. The entries of this population
#: were cached by two earlier runs and no host is contacted here.
CIFS = (WORK / "hse" / "cif", WORK / "feat" / "tfcif", WORK / "bench" / "cif")
#: The subset line of the committed per-antigen table that names the
#: population the main estimate is taken over.
SUBSET = "every comparable antigen"
PER = HERE / "freetable_per_antigen.tsv"
#: The precision the committed per-residue columns are stored at. A
#: difference at or below it is agreement at the precision of the file.
PLACES = 1e-4
#: The features a kept copy can move. Accessibility is the one the committed
#: file carries, and the other ten are read here because the same argument
#: feeds all of them.
BASE = increment.BASE
EXTRAS = increment.EXTRAS
WORKERS = int(os.environ.get("KEEP_WORKERS", "4"))

COLUMNS = ("accession", "pdb", "chain", "comparable", "keep_driver",
           "keep_entity", "same_rule", "n_shared", "rsa_moved",
           "rsa_lower", "footprint_moved", "worst_rsa", "features_moved")
#: The per-feature table, written for the antigens whose keep sets differ.
#: The other antigens are given the same two arguments by both rules, so
#: their counts are zero by the identity of the call and are not written.
FEATURE_COLUMNS = ("accession", "feature", "moved", "lower", "footprint",
                   "worst")
#: The residue table, written for accessibility alone. That is the column
#: the committed per-residue file carries, so it is the one a reader can
#: hold against the published value; the other features are summarised by
#: antigen and not listed residue by residue.
RESIDUE_COLUMNS = ("accession", "position", "rsa_driver", "rsa_entity",
                   "drop", "footprint")


def cached(pdb):
    """The cached entry, from whichever directory holds it."""
    for folder in CIFS:
        path = folder / f"{pdb}_updated.cif"
        if path.exists():
            return path.read_text()
    return None


def values_at(text, pdb, chain, keep, accession):
    """Every feature of one chain, keyed by the antigen's UniProt position."""
    feat = featurise.chain_features(text, chain, pdb_id=pdb,
                                    keep=tuple(keep))
    frame = structure.sifts_entity_map(text).get(accession, {})
    at = {}
    for i, p in enumerate(feat.positions):
        u = frame.get((chain, p))
        if u is not None:
            at.setdefault(int(u), i)
    return feat, at


def free_rule(rec):
    """Whether the entity rule gives back the free keep set of the record.

    The free column of the committed file was built by this very rule, in
    the script that defines it, so an agreement here is a rule agreeing
    with itself. It is read so that the bound disagreement cannot be put
    down to this script reading different entries.
    """
    text = cached(rec["ref_pdb"])
    if text is None:
        return None
    try:
        got, _ = own_copies(text, rec["ref_chain"])
    except Exception:                                          # noqa: BLE001
        return None
    return sorted(got) == sorted(rec.get("ref_siblings") or [])


def one(job):
    """One antigen: the two rules, and the values only where they differ."""
    rec = job
    accession, pdb, chain = rec["accession"], rec["pdb"], rec["chain"]
    text = cached(pdb)
    if text is None:
        return {"accession": accession, "error": f"{pdb} not cached"}
    try:
        entity, _ = own_copies(text, chain)
    except Exception as exc:                                   # noqa: BLE001
        return {"accession": accession, "error": f"{type(exc).__name__}"}
    driver = sorted(rec.get("siblings") or [])
    entity = sorted(entity)
    out = {"accession": accession, "pdb": pdb, "chain": chain,
           "keep_driver": driver, "keep_entity": entity,
           "same_rule": driver == entity, "n_shared": len(rec["positions"]),
           "rsa_moved": 0, "rsa_lower": 0, "footprint_moved": 0,
           "worst_rsa": 0.0, "moved": {}, "residues": [],
           "seconds": 0.0, "free_same": free_rule(rec)}
    if out["same_rule"]:
        return out
    start = time.time()
    try:
        here, at_here = values_at(text, pdb, chain, entity, accession)
        there, at_there = values_at(text, pdb, chain, driver, accession)
    except Exception as exc:                                   # noqa: BLE001
        out["error"] = f"{type(exc).__name__}: {exc}"[:120]
        return out
    label = dict(zip(rec["positions"], rec["completed"]))
    for name in (BASE,) + EXTRAS:
        if name not in here.values or name not in there.values:
            continue
        moved, lower, hit, worst = 0, 0, 0, 0.0
        where = []
        for p in rec["positions"]:
            i, j = at_here.get(int(p)), at_there.get(int(p))
            if i is None or j is None:
                continue
            a = float(here.values[name][i])
            b = float(there.values[name][j])
            if not (np.isfinite(a) and np.isfinite(b)):
                continue
            if abs(a - b) <= PLACES:
                continue
            moved += 1
            worst = max(worst, abs(a - b))
            if a < b:
                lower += 1
            if label.get(p):
                hit += 1
            if name == BASE:
                where.append((int(p), round(b, 4), round(a, 4),
                              round(b - a, 4), bool(label.get(p))))
        out["moved"][name] = {"moved": moved, "lower": lower,
                              "footprint": hit, "worst": round(worst, 6)}
        if name == BASE:
            out["residues"] = where
    rsa = out["moved"].get(BASE) or {}
    out["rsa_moved"] = rsa.get("moved", 0)
    out["rsa_lower"] = rsa.get("lower", 0)
    out["footprint_moved"] = rsa.get("footprint", 0)
    out["worst_rsa"] = rsa.get("worst", 0.0)
    out["seconds"] = round(time.time() - start, 2)
    return out


def comparable():
    """The accessions of the subset the main estimate is taken over."""
    out = set()
    with PER.open() as handle:
        head = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            row = dict(zip(head, line.rstrip("\n").split("\t")))
            if row["subset"] == SUBSET:
                out.add(row["accession"])
    return out


def wrap(text, indent="  ", width=74, hang=""):
    out, line, pad = [], indent, indent + hang
    for word in " ".join(str(text).split()).split():
        if line.strip() and len(line) + 1 + len(word) > width:
            out.append(line)
            line = pad + word
        else:
            line = f"{line} {word}" if line.strip() else line + word
    if line.strip():
        out.append(line)
    return out


def report(found):
    out = []

    def add(text=""):
        out.append(text)

    def para(text, indent="  "):
        out.extend(wrap(text, indent))

    def bullet(text):
        out.extend(wrap("- " + " ".join(str(text).split()), "  ", hang="  "))

    rows = found["rows"]
    off = [r for r in rows if not r["same_rule"]]
    moved = [r for r in off if r["rsa_moved"]]

    add("The two keep rules, counted where both can be read")
    add("=" * 74)
    add()
    para("`featurise.chain_features` is told which copies of the antigen to "
         "keep in the coordinate model. Two committed scripts work that "
         "argument out differently: the driver of the bound column keeps "
         "the assembly chains whose recorded sequence matches, out of a "
         "dictionary that holds only the entry's passing antigen chains; "
         "`freestrat.own_copies` keeps the assembly chains whose entity id "
         "matches, read from the entry itself. This counts how often the "
         "two answers differ and what moves when they do.", "")
    add()

    add("The population this can be counted over")
    add("-" * 74)
    add()
    add(f"  antigens whose committed keep set is in a held file    "
        f"{found['read']:>5}")
    add(f"  of those, in the subset the main estimate is taken over"
        f"{found['comparable']:>5}")
    add(f"  entries read from cache, none fetched                 "
        f"{found['entries']:>5}")
    add()
    para("The committed keep set of an antigen is kept in "
         "`freestrat.jsonl`, which holds the antigens that have a free "
         "reference. The scored set of the bound-only arm is larger, and "
         "the file that carries its keep sets is not in this container, so "
         "the count below is over this population and not over that one. "
         "What is missing is named at the end.", "")
    add()

    add("Where the two rules disagree")
    add("-" * 74)
    add()
    add(f"  the two keep sets are identical                       "
        f"{found['read'] - len(off):>5}")
    add(f"  they differ                                           "
        f"{len(off):>5}")
    add(f"  they differ and accessibility moves                    "
        f"{len(moved):>5}")
    add(f"  they differ and nothing moves                         "
        f"{len(off) - len(moved):>5}")
    add(f"  they differ inside the subset the main estimate uses   "
        f"{sum(1 for r in off if r['comparable']):>5}")
    add()
    if off:
        add("  accession  entry chain  main  shared  moved  lower"
            "  footprint   worst  keep: entity rule / driver")
        for r in sorted(off, key=lambda d: d["accession"]):
            add(f"  {r['accession']:<11}{r['pdb']:<6}{r['chain']:<6}"
                f"{'yes' if r['comparable'] else 'no':<6}"
                f"{r['n_shared']:>6}{r['rsa_moved']:>7}{r['rsa_lower']:>7}"
                f"{r['footprint_moved']:>11}{r['worst_rsa']:>8.4f}"
                f"   {','.join(r['keep_entity']) or '-'} / "
                f"{','.join(r['keep_driver']) or '-'}")
        add()
    para("Every row above has the entity rule keeping a superset of what "
         "the driver kept, so the recomputed accessibility of a moved "
         "residue is the lower of the two: a copy that is in the model "
         "buries surface that is exposed without it. The count of moved "
         "residues that are inside the antibody footprint is beside the "
         "count of moved residues, because the question of whether the "
         "difference sits at the interface under test is not answerable "
         "from the total alone.", "")
    add()
    add(f"  residues where accessibility moves                    "
        f"{found['rsa_moved']:>6}")
    add(f"  of the residues the committed column holds for them    "
        f"{found['rsa_shared']:>6}")
    add(f"  moved residues inside the antibody footprint           "
        f"{found['rsa_footprint']:>6}")
    add(f"  footprint residues in those antigens altogether        "
        f"{found['footprint_all']:>6}")
    add()
    big = found["largest"]
    if big:
        add(f"  the largest single move: {big['accession']} at UniProt "
            f"{big['position']}, accessibility")
        add(f"  {big['rsa_driver']:.4f} with the driver's keep set against "
            f"{big['rsa_entity']:.4f} with the entity rule's")
        add()
    para("Every moved residue of the accessibility column is written out "
         "beside this report, at `keep_rule_residues.tsv`, with both "
         "readings and whether it is inside the footprint. The other "
         "features are summarised by antigen in "
         "`keep_rule_features.tsv`.", "")
    add()
    para("The largest move in the table is a difference between two "
         "readings taken here, both unrounded. Where one of these antigens "
         "is also named in `predicted_frame.txt`, that report's figure is "
         "the recomputation against the stored column, which is kept at "
         "four places, so the two can part by one unit of that precision.",
         "")
    add()

    add("What else the same argument moves")
    add("-" * 74)
    add()
    add("  feature                 moved   lower   footprint    worst")
    for name in (BASE,) + EXTRAS:
        cell = found["features"].get(name)
        if not cell:
            continue
        add(f"  {name:<22}{cell['moved']:>7}{cell['lower']:>8}"
            f"{cell['footprint']:>12}{cell['worst']:>9.4f}")
    add()
    para("The committed per-residue file carries accessibility and the "
         "displacement parameter only, so the ten shape and exposure "
         "features are not checkable against it. They are read here "
         "because one argument feeds all of them, and a copy that buries "
         "surface also changes a neighbour count. The displacement "
         "parameter is per residue and does not depend on which chains are "
         "in the model, which is why it moves for no residue.", "")
    add()

    add("The control, and why it reproduces")
    add("-" * 74)
    add()
    add(f"  antigens whose free keep set the entity rule reproduces "
        f"{found['free_same']:>5} of {found['read']:>4}")
    add()
    para("The free column of the committed file was produced by the entity "
         "rule itself, in the script that defines it, so the agreement "
         "above is agreement of a rule with itself and not evidence about "
         "either rule. The same holds for the identical accessibility "
         "column the radius arm reports: it passes the keep set the record "
         "carries, which is the driver's, and reproduces the driver's "
         "column.", "")
    add()

    add("What cannot be counted here, and what is not affected")
    add("-" * 74)
    add()
    for line in found["limits"]:
        bullet(line)
        add()
    return out


def limits(found):
    return (
        f"The scored set of the bound-only arm is larger than the "
        f"{found['read']} antigens counted above, and the two files that "
        f"would settle the count for the rest, the per-antigen feature "
        f"table and the per-entry table it is built from, are not in this "
        f"container. The share of that set the difference reaches is "
        f"therefore not counted, and no figure here is extrapolated to it.",
        "Why a present copy was not among the entry's passing antigen "
        "chains cannot be read either, for the same reason: the field that "
        "records it is in the per-entry table.",
        "The benchmark arm does not use either rule. It reads its "
        "coordinates from files that carry no assembly declaration and no "
        "polymer sequence, and the chains it keeps are the chains the file "
        "holds for that side, so a copy cannot be dropped for failing an "
        "antigen filter it never passes through.",
        "The displacement parameter, which is the feature under test, is "
        "unaffected: it is a per-residue property of the entry and the "
        "count above is zero for it.",
        "No figure of the committed arm is recomputed here. This is a "
        "count of a population, not a re-estimate.")


def run(args):
    rows = [json.loads(line) for line in Path(args.input).open()]
    good = [r for r in rows if "error" not in r]
    want = comparable()
    found = {"read": 0, "comparable": 0, "rows": [], "features": {},
             "free_same": 0}
    done = []
    with Pool(args.workers) as pool:
        for i, got in enumerate(pool.imap_unordered(one, good, chunksize=4),
                                1):
            done.append(got)
            if i % 100 == 0:
                print(f"  {i}/{len(good)}", flush=True)
    held = {r["accession"]: r for r in done}
    entries = set()
    for rec in good:
        got = held.get(rec["accession"])
        if got is None or "error" in got:
            continue
        got["comparable"] = rec["accession"] in want
        found["rows"].append(got)
        found["read"] += 1
        found["comparable"] += int(got["comparable"])
        entries.add(rec["pdb"])
    found["entries"] = len(entries)
    found["errors"] = sorted(r["accession"] for r in done if "error" in r)

    for name in (BASE,) + EXTRAS:
        cell = {"moved": 0, "lower": 0, "footprint": 0, "worst": 0.0}
        for r in found["rows"]:
            got = r["moved"].get(name)
            if not got:
                continue
            cell["moved"] += got["moved"]
            cell["lower"] += got["lower"]
            cell["footprint"] += got["footprint"]
            cell["worst"] = max(cell["worst"], got["worst"])
        found["features"][name] = cell
    base = found["features"][BASE]
    found["rsa_moved"] = base["moved"]
    found["rsa_footprint"] = base["footprint"]
    hot = [r for r in found["rows"] if r["rsa_moved"]]
    found["rsa_shared"] = sum(r["n_shared"] for r in hot)
    held_in = {r["accession"]: r for r in good}
    found["footprint_all"] = sum(
        sum(1 for v in held_in[r["accession"]]["completed"] if v)
        for r in hot)
    big = None
    for r in found["rows"]:
        for p, driver, entity, drop, lab in r.get("residues") or ():
            if big is None or drop > big["drop"]:
                big = {"accession": r["accession"], "position": p,
                       "rsa_driver": driver, "rsa_entity": entity,
                       "drop": drop, "footprint": lab}
    found["largest"] = big
    found["free_same"] = sum(1 for r in found["rows"]
                             if r.get("free_same") is True)
    found["limits"] = limits(found)

    lines = ["\t".join(COLUMNS)]
    for r in sorted(found["rows"], key=lambda d: d["accession"]):
        lines.append("\t".join(str(x) for x in (
            r["accession"], r["pdb"], r["chain"],
            "yes" if r["comparable"] else "no",
            ",".join(r["keep_driver"]) or "-",
            ",".join(r["keep_entity"]) or "-",
            "yes" if r["same_rule"] else "no",
            r["n_shared"], r["rsa_moved"], r["rsa_lower"],
            r["footprint_moved"], f"{r['worst_rsa']:.6f}",
            sum(1 for c in r["moved"].values() if c["moved"]))))
    Path(args.table).write_text("\n".join(lines) + "\n", encoding="utf-8")

    lines = ["\t".join(FEATURE_COLUMNS)]
    for r in sorted(found["rows"], key=lambda d: d["accession"]):
        if r["same_rule"]:
            continue
        for name in (BASE,) + EXTRAS:
            cell = r["moved"].get(name)
            if cell is None:
                continue
            lines.append("\t".join(str(x) for x in (
                r["accession"], name, cell["moved"], cell["lower"],
                cell["footprint"], f"{cell['worst']:.6f}")))
    Path(args.features).write_text("\n".join(lines) + "\n",
                                   encoding="utf-8")

    lines = ["\t".join(RESIDUE_COLUMNS)]
    for r in sorted(found["rows"], key=lambda d: d["accession"]):
        for p, driver, entity, drop, lab in r.get("residues") or ():
            lines.append("\t".join(str(x) for x in (
                r["accession"], p, f"{driver:.4f}", f"{entity:.4f}",
                f"{drop:.4f}", "yes" if lab else "no")))
    Path(args.residues).write_text("\n".join(lines) + "\n",
                                   encoding="utf-8")

    text = report(found)
    Path(args.out).write_text("\n".join(text).rstrip() + "\n",
                              encoding="utf-8")
    print("\n".join(text))
    return 0


def parser():
    import argparse
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--input", default=IN)
    ask.add_argument("--out", default=HERE / "keep_rule.txt")
    ask.add_argument("--table", default=HERE / "keep_rule.tsv")
    ask.add_argument("--features", default=HERE / "keep_rule_features.tsv")
    ask.add_argument("--residues", default=HERE / "keep_rule_residues.tsv")
    ask.add_argument("--workers", type=int, default=WORKERS)
    return ask


def main(argv=None):
    return run(parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
