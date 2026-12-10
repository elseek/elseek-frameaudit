# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Fetch the predicted model of each antigen of the committed pairing.

The third coordinate frame needs one model per antigen, and this is the step
that gets them. It reads the accessions out of the committed per-antigen
table, so the set is the one already published and not a set assembled here,
and it asks the database for the model it serves under each.

Nothing is measured here and nothing is excluded here. A model that will not
pass a floor of `episieve/predicted.py` is still fetched and still listed,
with the figures that will exclude it, because the count of models that
could not be used is a result and not a detail. The exclusions themselves
happen where the measurement happens.

Two things are recorded per antigen beyond the coordinates: the mean pLDDT
the database reports for the model, and the fraction of its residues in each
of the four confidence bands. Those fractions are the database's own fields,
taken under the names it gives them, so the bands are its bands and not a
re-cut of the per-residue values.

A refusal is recorded as a refusal. If the host will not serve a model, that
antigen is listed as not obtained with the reason the request gave, and no
mirror, proxy or other host is tried.
"""
import argparse
import gzip
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from episieve import predicted                                   # noqa: E402

HERE = Path(__file__).resolve().parent
TABLE = HERE / "freetable_per_antigen.tsv"
SUBSET = "every comparable antigen"
CACHE = ROOT / "work" / "feat" / "afdb"

#: The four bands are the database's own, published in Varadi et al.,
#: Nucleic Acids Res 50(D1):D439-D444 (2022), doi:10.1093/nar/gkab1061,
#: PMID 34791371, PMC8728224, and carried in these fields of its own API.
BANDS = (("fractionPlddtVeryHigh", "very high"),
         ("fractionPlddtConfident", "confident"),
         ("fractionPlddtLow", "low"),
         ("fractionPlddtVeryLow", "very low"))

#: The edge of the confident band, which is the floor the design excludes
#: a whole model at. Read from the module that already carries it, so the
#: report cannot name a different edge from the measurement.
CONFIDENT_EDGE = predicted.MIN_GLOBAL_PLDDT

COLUMNS = ("accession", "status", "entry_id", "version", "chain",
           "uniprot_start", "residues", "mean_plddt", "very_high",
           "confident", "low", "very_low", "tool", "provider",
           "cif_bytes", "reason")


def accessions(path=TABLE, subset=SUBSET):
    """The accessions of the subset, in the order the table lists them."""
    lines = path.read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    out = []
    for line in lines[1:]:
        row = dict(zip(head, line.split("\t")))
        if row.get("subset") == subset and row["accession"] not in out:
            out.append(row["accession"])
    return out


def one(accession, cache, pause):
    """Ask for one model. Returns the row to write, obtained or not."""
    row = dict.fromkeys(COLUMNS, "")
    row["accession"] = accession
    try:
        pred = predicted.metadata(accession, cache_dir=cache)
    except Exception as exc:                            # noqa: BLE001
        row["status"] = "no_metadata"
        row["reason"] = " ".join(str(exc).split())
        return row
    row.update(status="metadata_only", entry_id=pred.entry_id,
               version=str(pred.version), chain=pred.chain_id,
               uniprot_start=str(pred.start), residues=str(len(pred.sequence)),
               mean_plddt=f"{pred.global_plddt:.2f}", tool=pred.tool)
    # Which predictor made the model, and who deposited it. The database
    # serves models from more than one of each under the same API, and the
    # frame is read from whatever it serves, so the composition belongs in
    # the record rather than in a reader's assumption.
    try:
        payload = json.loads(
            (Path(cache) / f"alphafold_{accession}.json").read_text())
        row["provider"] = str(payload[0].get("providerId") or "")
    except (OSError, ValueError, IndexError):
        row["provider"] = ""
    for field, name in BANDS:
        row[name.replace(" ", "_")] = f"{pred.fractions.get(field, 0.0):.3f}"
    time.sleep(pause)
    try:
        text = predicted.fetch_cif(pred, cache_dir=cache)
    except Exception as exc:                            # noqa: BLE001
        row["status"] = "no_coordinates"
        row["reason"] = " ".join(str(exc).split())
        return row
    row["status"] = "obtained"
    row["cif_bytes"] = str(len(text.encode("utf-8")))
    keep = Path(cache) / f"{pred.entry_id}_v{pred.version}.cif.gz"
    if not keep.exists():
        with gzip.open(keep, "wt", encoding="utf-8") as handle:
            handle.write(text)
    return row


def plain(reason):
    """The reason in one phrase, so that like reasons group together.

    The request's own words are kept in the inventory beside this report;
    what a reader of the report needs is which of a few things happened,
    and a URL repeated fifty-five times is not that.
    """
    text = " ".join(str(reason).split())
    if "404" in text:
        return "the database serves no entry for this accession"
    if "403" in text or "407" in text:
        return "the host refused the request, recorded as a refusal"
    return text[:60] if text else "no reason given"


def quantiles(values):
    """The quartiles and the ends of a sorted list, as the report prints."""
    order = sorted(values)
    if not order:
        return None
    def at(fraction):
        return order[min(len(order) - 1, int(fraction * len(order)))]
    return {"min": order[0], "q1": at(0.25), "median": at(0.50),
            "q3": at(0.75), "max": order[-1]}


def report(rows, out):
    """What was obtained, what was not, and at what confidence."""
    text = []

    def add(line=""):
        text.append(line)

    got = [r for r in rows if r["status"] == "obtained"]
    add("Predicted models for the antigens of the committed pairing")
    add("=" * 74)
    add()
    add(f"  asked for                     {len(rows):>5}")
    add(f"  obtained                      {len(got):>5}")
    for status in ("no_metadata", "no_coordinates", "metadata_only"):
        n = len([r for r in rows if r["status"] == status])
        if n:
            add(f"  {status:<30}{n:>5}")
    add()
    add("  The accessions are the distinct ones the committed table lists "
        "for")
    add("  its `every comparable antigen` subset, read from that file and "
        "not")
    add("  assembled here. Nothing is excluded at this step: a model that "
        "will")
    add("  not pass a floor of `episieve/predicted.py` is fetched and "
        "listed")
    add("  with the figures that will exclude it.")
    add()

    if got:
        add("Model confidence, as the database reports it")
        add("-" * 74)
        add()
        q = quantiles([float(r["mean_plddt"]) for r in got])
        add(f"  mean pLDDT over the models obtained    "
            f"{sum(float(r['mean_plddt']) for r in got) / len(got):.2f}")
        add(f"  its quartiles    min {q['min']:.2f}  q1 {q['q1']:.2f}  "
            f"median {q['median']:.2f}  q3 {q['q3']:.2f}  max {q['max']:.2f}")
        add()
        add("  the fraction of residues in each band, averaged over models")
        for _, name in BANDS:
            key = name.replace(" ", "_")
            share = sum(float(r[key]) for r in got) / len(got)
            add(f"    {name:<12}{share:>8.3f}")
        add()
        span = [sum(float(r[n.replace(" ", "_")]) for _, n in BANDS)
                for r in got]
        add(f"  the four fractions sum to between {min(span):.3f} and "
            f"{max(span):.3f} over the models,")
        add("  so they do not always cover every residue of a model. They "
            "are")
        add("  reported as the database gives them and are not "
            "renormalised.")
        add()
        low = len([r for r in got
                   if float(r["mean_plddt"]) < CONFIDENT_EDGE])
        add(f"  models whose mean does not reach the confident band  "
            f"{low:>5}")
        add("  Those are the ones the design excludes, at the floor "
            "already set in")
        add("  `../../episieve/predicted.py`. They are fetched and listed "
            "all the same.")
        add()
        add("  The band names and the fractions are the database's own "
            "fields,")
        add("  taken under the names it gives them. The band edges are "
            "quoted in")
        add("  `../../docs/rescore_design.md`, from Varadi et al., Nucleic "
            "Acids")
        add("  Res 50(D1):D439-D444 (2022), doi:10.1093/nar/gkab1061, PMID "
            "34791371,")
        add("  PMC8728224.")
        add()
        versions = sorted({r["version"] for r in got})
        add(f"  model version served, over the models obtained: "
            f"{', '.join(versions)}")
        add()
        add("Which predictor made the models, and who deposited them")
        add("-" * 74)
        add()
        add("  The database serves predicted models from more than one "
            "pipeline and")
        add("  more than one depositor under one API, keyed on the same "
            "accessions.")
        add("  What was asked for was the model it serves for each "
            "accession, so the")
        add("  composition is what it gave and not a choice made here. It "
            "is listed")
        add("  because the frame is named for a prediction and these are "
            "not all")
        add("  predictions of one kind.")
        add()
        for key, label in (("tool", "pipeline"), ("provider", "depositor")):
            seen = {}
            for r in got:
                seen[r[key] or "not stated"] = seen.get(r[key]
                                                        or "not stated", 0) + 1
            for name, n in sorted(seen.items(), key=lambda kv: -kv[1]):
                add(f"  {label:<10}{n:>5}  {name}")
            add()

    missing = [r for r in rows if r["status"] != "obtained"]
    add("The antigens with no model, grouped by the reason")
    add("-" * 74)
    add()
    if not missing:
        add("  none: the database served a model for every accession asked "
            "for.")
    for reason in sorted({plain(r["reason"]) for r in missing}):
        here = [r["accession"] for r in missing
                if plain(r["reason"]) == reason]
        add(f"  {len(here):>4}  {reason}")
        line = "      "
        for accession in sorted(here):
            if len(line) + len(accession) > 72:
                add(line)
                line = "      "
            line += accession + " "
        if line.strip():
            add(line)
        add()
    add("Limits")
    add("-" * 74)
    add()
    add("  A model is one chain. Every surface an assembly would bury reads "
        "as")
    add("  exposed in it, which is a limit of the frame and stated wherever "
        "a")
    add("  figure of the frame is reported.")
    add()
    add("  The model is served under the antigen's own accession, which the")
    add("  committed table already carries, so no antigen is identified "
        "afresh")
    add("  here and no new mapping step enters the measurement.")
    add()
    add("  Nothing here is measured. The coordinates are cached outside the")
    add("  repository and the inventory beside this file is what the "
        "repository")
    add("  carries of them.")
    Path(out).write_text("\n".join(text).rstrip() + "\n", encoding="utf-8")
    return "\n".join(text)


def replay(inventory):
    """The rows a previous run wrote, so the report can be remade offline.

    A run asks the host once per accession; the fifty-five that have no
    entry cannot be cached, so remaking the report from the inventory is
    the only way to remake it without asking again.
    """
    lines = Path(inventory).read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    assert head == list(COLUMNS), "the inventory is not this script's"
    return [dict(zip(head, line.split("\t"))) for line in lines[1:]]


def run(args):
    if args.replay:
        print(report(replay(args.inventory), args.out))
        return 0
    cache = Path(args.cache)
    cache.mkdir(parents=True, exist_ok=True)
    asked = accessions(Path(args.table), args.subset)
    if args.first:
        asked = asked[:args.first]
    rows = []
    for n, accession in enumerate(asked, 1):
        rows.append(one(accession, cache, args.pause))
        print(f"  {n:>4}/{len(asked)}  {accession:<12}"
              f"{rows[-1]['status']}", file=sys.stderr, flush=True)
        time.sleep(args.pause)
    lines = ["\t".join(COLUMNS)]
    for row in rows:
        lines.append("\t".join(row[c] for c in COLUMNS))
    Path(args.inventory).write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(report(rows, args.out))
    Path(args.state).write_text(json.dumps(
        {"asked": len(asked),
         "obtained": len([r for r in rows if r["status"] == "obtained"])},
        indent=1) + "\n", encoding="utf-8")
    return 0


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--table", default=TABLE)
    ask.add_argument("--subset", default=SUBSET)
    ask.add_argument("--cache", default=CACHE)
    ask.add_argument("--inventory", default=HERE / "afdb_inventory.tsv")
    ask.add_argument("--out", default=HERE / "afdb_fetch.txt")
    ask.add_argument("--state", default=CACHE / "afdb_state.json")
    ask.add_argument("--pause", type=float, default=0.2)
    ask.add_argument("--first", type=int, default=0)
    ask.add_argument("--replay", action="store_true")
    return ask


def main(argv=None):
    return run(parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
