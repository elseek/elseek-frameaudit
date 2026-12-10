# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""The corrected keep set, carried through the two estimates it can reach.

`keep_rule.py` counts the antigens whose committed keep set is smaller than
the copies their entry declares, and `../corrections.txt` records that the
committed bound accessibility column is therefore the more exposed of two
readings for 757 residues. This measures what that does to the figures,
and it changes no committed figure: the pre-registered estimate stays the
estimate, and what is written here stands beside it as a sensitivity.

Two estimates can reach the bound accessibility column.

The paired bound-against-free table is the first. Its accessibility column
is the committed one, so the corrected reading is the committed column with
the moved residues replaced by their other value, both at the four places
the file keeps. Nothing is recomputed from coordinates for it and the
substitution is read from the committed residue table, so the corrected
column is reproducible from the repository alone.

The three-frame reading is the second, and it runs the other way: it was
read with the rule that meets the featuriser's docstring, so its bound
column is already the corrected one and the sensitivity is the reading with
the driver's keep set put back. That one does need coordinates, because the
ten shape and exposure features of the bound frame move with the argument
too and no committed file carries them; the bound frame of the affected
antigens is read again with the driver's set and every other frame is left
exactly as the committed file has it.

Where a figure moves, it is printed as it comes out. Nothing here decides
which of the two readings the manuscript takes: the design fixed the
pre-registered one as the estimate and this is the size of the question.
"""
import argparse
import importlib.util
import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from episieve import featscore                                 # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))


def module_from(name, relative):
    """Load a sibling script, so its own functions make both readings."""
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


freetable = module_from("feat_freetable_for_sens",
                        "analysis/feat/freetable.py")
frames = module_from("feat_three_frames_for_sens",
                     "analysis/feat/three_frames.py")
scored = module_from("feat_predicted_frame_for_sens",
                     "analysis/feat/predicted_frame.py")

WORK = Path(os.environ.get("EPISIEVE_WORK") or ROOT / "work")
PAIRED = WORK / "feat" / "freestrat.jsonl"
THREE = WORK / "feat" / "three_frames.jsonl"
#: The reading with the driver's keep set, built here and cached, because
#: it is the only part of this that needs coordinates.
DRIVER = WORK / "feat" / "three_frames_driver.jsonl"
RULE = HERE / "keep_rule.tsv"
RESIDUES = HERE / "keep_rule_residues.tsv"
CACHE = WORK / "feat" / "tfcif"
#: The subsets of the paired table, named as that table names them.
SUBSETS = ("every comparable antigen", "reference state: apo",
           "reference state: homo_oligomer")
#: The places the table writes every figure at, and so the places a move
#: between two of its figures can be taken at.
WRITTEN = 6
COLUMNS = ("estimate", "subset", "table", "feature", "reading", "antigens",
           "auc_bound", "auc_free", "auc_predicted", "gain_bound",
           "gain_free", "gain_predicted", "drop", "lo", "hi", "signs")
#: The two readings, named as the report names them. The committed
#: three-frame reading is the one with the rule's keep set, so it is the
#: corrected one there and the driver's set is what is put back.
READINGS = ("as committed", "driver keep set")


def moved_by(one, two):
    """How far a figure moves, as the committed table carries the two.

    The table writes every figure at six places, so the move is taken
    from the written values and not from the unrounded ones. The sentence
    that reports a move is then recomputable from that table alone, which
    is where a reader goes to check it.
    """
    return round(two, WRITTEN) - round(one, WRITTEN)


def table(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, row.split("\t"))) for row in lines[1:]]


def moved():
    """The corrected accessibility, by antigen and UniProt position."""
    out = {}
    for row in table(RESIDUES):
        out.setdefault(row["accession"], {})[int(row["position"])] = (
            float(row["rsa_driver"]), float(row["rsa_entity"]))
    return out


def corrected(rows, swap):
    """The committed records with the moved accessibility put right.

    Only the bound accessibility column is touched, and only at the
    positions the residue table names. The value written is the one that
    table carries, so this substitution needs no coordinates and can be
    checked against the file it comes from.
    """
    out, hit = [], 0
    for rec in rows:
        if "error" in rec or rec["accession"] not in swap:
            out.append(rec)
            continue
        fresh = json.loads(json.dumps(rec))
        want = swap[rec["accession"]]
        column = fresh["bound"]["rsa"]
        for i, p in enumerate(fresh["positions"]):
            got = want.get(int(p))
            if got is None or column[i] is None:
                continue
            was, now = got
            if abs(float(column[i]) - was) > 1e-9:
                raise SystemExit(
                    f"{rec['accession']} position {p} carries "
                    f"{column[i]} where the residue table has {was}")
            column[i] = now
            hit += 1
        out.append(fresh)
    return out, hit


def paired(rows, swap):
    """The paired table's figures, both readings, subset by subset."""
    fixed, hit = corrected(rows, swap)
    good = [r for r in rows if "error" not in r]
    done = [r for r in fixed if "error" not in r]
    out = {"substituted": hit, "subsets": {}}
    for name in SUBSETS:
        if name.startswith("reference state: "):
            state = name.split(": ", 1)[1]
            take = [r for r in good if r.get("ref_state") == state]
            also = [r for r in done if r.get("ref_state") == state]
        else:
            take, also = good, done
        cell = {}
        for tag, recs in (("preregistered", take), ("corrected", also)):
            pairs, got = freetable.figures(recs)
            s_b, i_b, _ = got["bound"]
            s_f, i_f, _ = got["free"]
            cell[tag] = {
                "n": len(pairs),
                "auc_bound": s_b["auc"], "auc_free": s_f["auc"],
                "gain_bound": i_b["gain"], "gain_free": i_f["gain"],
                "drop": i_f["gain"] - i_b["gain"],
                "mask_bound": s_b["n_residues"],
                "mask_free": s_f["n_residues"],
                "labelled_bound": s_b["n_positive"]}
        out["subsets"][name] = cell
    return out


def driver_keep():
    """The keep set the driver worked out, where it differs from the rule."""
    return {row["accession"]: ([] if row["keep_driver"] == "-"
                               else row["keep_driver"].split(","))
            for row in table(RULE) if row["same_rule"] == "no"}


def rebuild(path, out, keep_of, cache):
    """The three-frame file with the bound frame on the driver's keep set.

    Only the affected antigens' bound frame is read again, and only the
    `keep` argument differs from the committed reading. The mapping from a
    chain's own positions to the antigen's numbering does not depend on
    which copies are in the model, so the residue set, the labels and the
    other two frames are the committed file's, untouched.
    """
    rows = [json.loads(line) for line in Path(path).open()]
    names = frames.FEATURES + frames.ALSO
    done, built = [], 0
    for rec in rows:
        acc = rec.get("accession")
        if "error" in rec or acc not in keep_of:
            done.append(rec)
            continue
        fresh = json.loads(json.dumps(rec))
        feat, at, keep = frames.deposited(acc, rec["pdb"], rec["chain"],
                                          cache, keep=keep_of[acc])
        got = frames.values_at(feat, at, [int(p) for p in rec["positions"]],
                               names)
        fresh["bound"] = {
            k: [None if v is None else round(v, 4 if k != "bfactor" else 2)
                for v in column] for k, column in got.items()}
        fresh["siblings"]["bound"] = list(keep)
        fresh["keep_put_back"] = list(keep)
        done.append(fresh)
        built += 1
    Path(out).write_text(
        "\n".join(json.dumps(r) for r in done) + "\n", encoding="utf-8")
    return built


def three(path):
    """Every three-frame table's figures, for one reading of the frames."""
    rows, excluded = scored.records(path)
    keep = scored.scorable(rows)
    out = {"scorable": len(keep), "tables": {}}
    for pair in scored.COMPARISONS + (scored.FRAMES,):
        name = scored.label_of(pair)
        cell = {}
        for feature in scored.EXTRAS:
            data = scored.together(rows, pair, feature)
            gain, area = scored.read_frames(data, feature)
            # The arithmetic of the committed report, repeated rather than
            # varied: the antigens are the pair's own, and for the table
            # of three they are the first two frames', which is the set
            # that report takes its means over.
            antigens, diffs = scored.difference(gain[pair[0]], gain[pair[1]])
            row = {"n": len(antigens),
                   "auc": {w: area[w] for w in pair},
                   "gain": {w: float(np.mean([gain[w][x] for x in antigens]))
                            for w in pair}}
            if len(pair) == 2:
                stat = featscore.cluster_mean(diffs, antigens)
                pos, neg, tie, p = scored.sign_test(diffs)
                row.update({"drop": stat["mean"], "lo": stat["lo"],
                            "hi": stat["hi"], "pos": pos, "neg": neg,
                            "p": p})
            cell[feature] = row
        out["tables"][name] = cell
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


def fmt(value, width=10, places=4):
    return "-".rjust(width) if value is None else f"{value:+{width}.{places}f}"


def plain(value, width=10, places=4):
    return "-".rjust(width) if value is None else f"{value:{width}.{places}f}"


def report(found):
    out = []

    def add(text=""):
        out.append(text)

    def para(text, indent="  "):
        out.extend(wrap(text, indent))

    def bullet(text):
        out.extend(wrap("- " + " ".join(str(text).split()), "  ", hang="  "))

    add("The corrected keep set, carried through the figures it reaches")
    add("=" * 74)
    add()
    para("The committed bound accessibility column was built with a keep "
         "set that can be smaller than the copies the entry declares, "
         "which `keep_rule.txt` counts and `../corrections.txt` records. "
         "This is what the correction does to the two estimates that read "
         "that column. The pre-registered figure stays the estimate; the "
         "corrected column is a sensitivity and is labelled as one "
         "throughout.", "")
    add()

    add("What was substituted")
    add("-" * 74)
    add()
    add(f"  antigens whose two keep sets differ                    "
        f"{found['differ']:>5}")
    add(f"  of those, whose accessibility moves                    "
        f"{found['moved_antigens']:>5}")
    add(f"  accessibility values replaced in the paired file       "
        f"{found['paired']['substituted']:>5}")
    add(f"  antigens of the three-frame file read again            "
        f"{found['rebuilt']:>5}")
    add()
    para("In the paired file the substitution is a lookup: the committed "
         "column carries one of the two readings at four places and the "
         "residue table carries both, so the corrected column is the "
         "committed one with those cells exchanged and nothing else "
         "touched. In the three-frame file the bound frame of the "
         "affected antigens is read again from coordinates with the "
         "driver's keep set, because the ten shape and exposure features "
         "move with that argument too and no committed file carries them. "
         "Every other frame is the committed file's own.", "")
    add()

    add("The paired estimate, bound against free")
    add("-" * 74)
    add()
    for name, cell in found["paired"]["subsets"].items():
        add(f"  {name}")
        add("    reading          antigens  AUROC bound   AUROC free"
            "   gain bound    gain free   difference")
        for tag in ("preregistered", "corrected"):
            row = cell[tag]
            add(f"    {tag:<17}{row['n']:>6}"
                f"{plain(row['auc_bound'], 13)}{plain(row['auc_free'], 13)}"
                f"{fmt(row['gain_bound'], 13)}{fmt(row['gain_free'], 13)}"
                f"{fmt(row['drop'], 13)}")
        move = moved_by(cell["preregistered"]["drop"],
                        cell["corrected"]["drop"])
        add(f"    the difference moves by {move:+.6f}")
        add(f"    residues in the bound mask "
            f"{cell['preregistered']['mask_bound']} against "
            f"{cell['corrected']['mask_bound']}, labelled "
            f"{cell['preregistered']['labelled_bound']} against "
            f"{cell['corrected']['labelled_bound']}")
        add()
    para("The feature is the displacement parameter and the control is "
         "accessibility, so the correction reaches this table twice: "
         "through the control column of the bound fit, and through the "
         "mask, which is that column against the committed gate. The free "
         "side cannot move and is printed to show that it does not.", "")
    add()

    add("The three-frame reading")
    add("-" * 74)
    add()
    for pair in scored.COMPARISONS:
        name = scored.label_of(pair)
        other = pair[1]
        add(f"  {name}")
        add(f"    feature              reading            antigens"
            f"    gain pred{'   gain ' + other:>13}         drop"
            f"       95% CI of the drop    signs")
        for feature in scored.EXTRAS:
            for tag in READINGS:
                row = found["three"][tag]["tables"][name][feature]
                add(f"    {feature:<21}{tag:<17}{row['n']:>7}"
                    f"{fmt(row['gain']['predicted'], 13)}"
                    f"{fmt(row['gain'][other], 13)}"
                    f"{fmt(row['drop'], 13)}  "
                    f"[{fmt(row['lo'], 9)},{fmt(row['hi'], 9)}]"
                    f"{row['pos']:>7}/{row['neg']:<4}")
            add()
        add()
    name = scored.label_of(scored.FRAMES)
    add(f"  {name}")
    add("    feature              reading            antigens"
        "   gain bound    gain free    gain pred")
    for feature in scored.EXTRAS:
        for tag in READINGS:
            row = found["three"][tag]["tables"][name][feature]
            add(f"    {feature:<21}{tag:<17}{row['n']:>7}"
                f"{fmt(row['gain']['bound'], 13)}"
                f"{fmt(row['gain']['free'], 13)}"
                f"{fmt(row['gain']['predicted'], 13)}")
        add()
    add()
    add("  the absolute areas, by frame and reading")
    add()
    add("    feature              reading           AUROC bound"
        "   AUROC free   AUROC pred")
    for feature in scored.EXTRAS:
        for tag in READINGS:
            row = found["three"][tag]["tables"][name][feature]
            add(f"    {feature:<21}{tag:<17}"
                f"{plain(row['auc']['bound'], 12)}"
                f"{plain(row['auc']['free'], 13)}"
                f"{plain(row['auc']['predicted'], 13)}")
        add()
    add()
    para("The committed reading is the one with the rule's keep set, so "
         "it is the corrected one here and the sensitivity is the driver's "
         "set put back. The comparison against the free frame and the ten "
         "controls against it are unaffected by construction: neither "
         "touches the bound frame.", "")
    add()

    add("What this does and does not decide")
    add("-" * 74)
    add()
    for line in found["reading"]:
        bullet(line)
        add()
    return out


def reading(found):
    """What the figures say, written as the comparison they are."""
    main = found["paired"]["subsets"][SUBSETS[0]]
    move = moved_by(main["preregistered"]["drop"],
                    main["corrected"]["drop"])
    name = scored.label_of(scored.COMPARISONS[0])
    held = found["three"]
    subject = {tag: held[tag]["tables"][name][scored.SUBJECT]
               for tag in READINGS}
    shift = moved_by(subject[READINGS[0]]["drop"],
                     subject[READINGS[1]]["drop"])
    return (
        f"The paired estimate the design pre-registered is "
        f"{main['preregistered']['drop']:+.4f} and the same estimate on "
        f"the corrected column is {main['corrected']['drop']:+.4f}, a "
        f"move of {move:+.6f}. The pre-registered figure stays the "
        f"estimate.",
        f"The three-frame difference of the displacement parameter "
        f"against the bound frame is {subject[READINGS[0]]['drop']:+.4f} "
        f"as committed and {subject[READINGS[1]]['drop']:+.4f} with the "
        f"driver's keep set put back, a move of {shift:+.6f}. The "
        f"committed reading is the one the design's rule gives.",
        "The comparison against the free frame and the ten controls "
        "against it do not touch the bound frame, so they are the same "
        "in both readings by construction and are not a result of this "
        "sensitivity.",
        "No direction, threshold or conclusion is changed here. Which "
        "reading the manuscript carries is a decision about the keep "
        "rule, not about these figures, and the figures are printed so "
        "that the decision can be taken with the size of it in view.")


def rows_for(found):
    """Every figure printed, one line each, so the report is recomputable."""
    out = []
    for subset, cell in found["paired"]["subsets"].items():
        for tag, row in cell.items():
            out.append(("paired", subset, "bound against free",
                        scored.SUBJECT, tag, row["n"],
                        row["auc_bound"], row["auc_free"], None,
                        row["gain_bound"], row["gain_free"], None,
                        row["drop"], None, None, None))
    for name in found["three"]["order"]:
        for feature in scored.EXTRAS:
            for tag in READINGS:
                row = found["three"][tag]["tables"][name][feature]
                out.append((
                    "three frames", "scorable in all three frames", name,
                    feature, tag, row["n"],
                    row["auc"].get("bound"), row["auc"].get("free"),
                    row["auc"].get("predicted"),
                    row["gain"].get("bound"), row["gain"].get("free"),
                    row["gain"].get("predicted"),
                    row.get("drop"), row.get("lo"), row.get("hi"),
                    f"{row['pos']}/{row['neg']}" if "pos" in row else None))
    return out


def run(args):
    swap = moved()
    keep_of = driver_keep()
    rows = [json.loads(line) for line in Path(args.paired).open()]
    found = {"moved_antigens": len(swap), "differ": len(keep_of),
             "rebuilt": 0}
    print("the paired estimate, both readings", flush=True)
    found["paired"] = paired(rows, swap)

    if args.rebuild or not Path(args.driver).exists():
        print(f"reading the bound frame again for {len(keep_of)} antigens",
              flush=True)
        found["rebuilt"] = rebuild(args.three, args.driver, keep_of,
                                   args.cache)
    else:
        found["rebuilt"] = sum(
            1 for line in Path(args.driver).open()
            if "keep_put_back" in line)
    print("the three-frame reading, both readings", flush=True)
    order = [scored.label_of(p) for p in scored.COMPARISONS]
    order.append(scored.label_of(scored.FRAMES))
    found["three"] = {"order": order,
                      READINGS[0]: three(args.three),
                      READINGS[1]: three(args.driver)}
    found["reading"] = reading(found)

    lines = ["\t".join(COLUMNS)]
    for row in rows_for(found):
        lines.append("\t".join(
            "" if v is None else
            (f"{v:.{WRITTEN}f}" if isinstance(v, float) else str(v))
            for v in row))
    Path(args.table).write_text("\n".join(lines) + "\n", encoding="utf-8")

    text = report(found)
    Path(args.out).write_text("\n".join(text).rstrip() + "\n",
                              encoding="utf-8")
    print("\n".join(text))
    return 0


def parser():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--paired", default=PAIRED)
    ask.add_argument("--three", default=THREE)
    ask.add_argument("--driver", default=DRIVER)
    ask.add_argument("--cache", default=CACHE)
    ask.add_argument("--out", default=HERE / "keep_sensitivity.txt")
    ask.add_argument("--table", default=HERE / "keep_sensitivity.tsv")
    ask.add_argument("--rebuild", action="store_true",
                     help="read the bound frame again even if it is cached")
    return ask


def main(argv=None):
    return run(parser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
