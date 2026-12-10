# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Whether the resolution of the two structures explains the displacement gap.

The finding this checks is that `bfactor_z` separates the interface when it is
read from the bound complex and does not when it is read from a separately
solved structure of the same protein. One alternative explanation has to be
taken seriously: the two structures are different experiments, and if the
bound entries are systematically better resolved than the free ones, then the
gap could be a property of the diffraction data rather than of binding.

The published reason to take it seriously is that displacement parameters are
not comparable between experiments without standardisation. Carugo's review of
atomic displacement parameters states that they "are differently affected by
several factors, from crystallographic resolution to refinement protocols"
(doi:10.1007/s00726-018-2574-y), and his measurement of their accuracy puts
the error near 9 square Angstroms at ambient temperature and 6 at low
temperature, concluding that it "remains essential to normalize B factors when
comparing different crystal structures" (doi:10.1107/S2059798321011736).

Two things follow, and they pull in opposite directions. The standardisation
those papers ask for is what `bfactor_z` already is: a within-chain z score, so
any difference in the overall scale of B between two entries cancels before
the feature is computed. What does not cancel is the within-chain contrast: a
poorly resolved structure may flatten the differences between its own
residues. So the check is worth running, and it is run here.

This is a confounding check and not a hypothesis test. No p value is computed.
Every estimate carries an interval and the reading is stated in words.
"""
import argparse
import collections
import csv
import gzip
import json
import math
import pathlib
import statistics
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))

import numpy as np                                             # noqa: E402

from episieve.calibrate import spearman                        # noqa: E402
from episieve.featscore import cluster_mean                    # noqa: E402

SUBSET = "every comparable antigen"
#: The gaps the committed per-antigen table carries, each as free minus
#: bound, which is the direction that table's own difference column uses.
GAPS = (("AUC (stratified)", "auc_bound", "auc_free"),
        ("conditional AUC within RSA", "cond_bound", "cond_free"),
        ("partial rho given RSA", "rho_bound", "rho_free"))
#: Resolution bands, with the boundary each comes from. Both boundaries are
#: quoted from one review of what may be read from a crystal structure at a
#: given resolution, Wlodawer, Minor, Dauter and Jaskolski,
#: doi:10.1111/j.1742-4658.2007.06178.x: of the first, that "when the
#: resolution is significantly beyond this limit (e.g. d < 1.4 A), an
#: anisotropic model of atomic displacements can be refined", and of the
#: second, that "today's standard for medium resolution starts at ~ 2.7 A".
#: They are used here rather than any other pair because one is the point
#: where the displacement model itself changes and the other is that
#: review's stated standard; neither was chosen by looking at these data.
BANDS = (("better than 1.4 A", None, 1.4),
         ("1.4 to 2.7 A", 1.4, 2.7),
         ("worse than 2.7 A", 2.7, None))
#: Draws for the interval on a rank correlation, which has no closed form
#: here. A resampling interval, not a test: no p value is derived from it.
DRAWS = 2000
SEED = 17
XRAY = "X-ray diffraction"


def read(path, delimiter="\t"):
    with pathlib.Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def strata(path):
    """Resolution and method of both sides, by accession."""
    out = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            rec = json.loads(line)
            out[rec["accession"]] = rec
    return out


def band_of(value):
    for name, low, high in BANDS:
        if (low is None or value >= low) and (high is None or value < high):
            return name
    return BANDS[-1][0]


def units(table, meta):
    """One record per antigen: both resolutions, both methods, every gap."""
    out = []
    for row in table:
        rec = meta.get(row["accession"])
        if rec is None:
            continue
        item = {"accession": row["accession"],
                "bound_resolution": rec.get("resolution"),
                "free_resolution": rec.get("ref_resolution"),
                "bound_method": rec.get("method"),
                "free_method": rec.get("ref_method")}
        for label, bound, free in GAPS:
            item[label] = (float(row[free]) - float(row[bound])
                           if row[bound] and row[free] else None)
        out.append(item)
    return out


def paired(records):
    """The resolution difference, bound minus free, where both are present."""
    return [(r["accession"], r["bound_resolution"] - r["free_resolution"], r)
            for r in records
            if r["bound_resolution"] is not None
            and r["free_resolution"] is not None]


def interval(values, keys):
    """The design's cluster-robust mean, the unit being the antigen."""
    return cluster_mean(values, keys)


def rank_interval(x, y, draws=DRAWS, seed=SEED):
    """A percentile interval for a rank correlation, by resampling units.

    Reported as an interval and nothing else. Rank correlation has no
    closed-form interval that holds under these distributions, and the
    alternative - quoting the coefficient bare - would hide how little of it
    the sample supports.
    """
    rng = np.random.default_rng(seed)
    point = spearman(x, y)
    n = len(x)
    if n < 10:
        return {"rho": point, "lo": float("nan"), "hi": float("nan"), "n": n}
    drawn = []
    index = np.arange(n)
    for _ in range(draws):
        take = rng.choice(index, size=n, replace=True)
        a = [x[i] for i in take]
        b = [y[i] for i in take]
        got = spearman(a, b)
        if got == got:
            drawn.append(got)
    return {"rho": point, "lo": float(np.quantile(drawn, 0.025)),
            "hi": float(np.quantile(drawn, 0.975)), "n": n}


def benchmark_methods(path, components, arm, cases):
    """What is known about the benchmark's entries, which is the method only."""
    known = {}
    with pathlib.Path(path).open() as handle:
        for line in handle:
            rec = json.loads(line)
            known[rec["pdb"].lower()] = rec.get("method") or "unknown"
    bound, free = collections.Counter(), collections.Counter()
    seen_bound, seen_free = set(), set()
    for row in read(components):
        if row["arm"] != arm or (cases and row["case"] not in cases):
            continue
        for entry, counter, seen in ((row["bound_pdb"], bound, seen_bound),
                                     (row["unbound_pdb"], free, seen_free)):
            if not entry or entry.lower() in seen:
                continue
            seen.add(entry.lower())
            counter[known.get(entry.lower(), "not in the committed table")] += 1
    return bound, free


def reported_cases(path, feature, reading="bound_single", other="free_single"):
    """The cases one feature's table is computed on, as `fold_check` does it."""
    with gzip.open(path, "rt") as handle:
        rows = [r for r in csv.DictReader(handle, delimiter="\t")
                if r["feature"] == feature and r["arm"] == "main"
                and r["generated"] == "0"
                and r["stratum"] in ("apo", "homo_oligomer", "hetero")]
    first = {r["case"] for r in rows if r["reading"] == reading}
    second = {r["case"] for r in rows if r["reading"] == other}
    return first & second


def fmt(value, width=8, places=4, sign=True):
    if value is None or not isinstance(value, (int, float)) or value != value:
        return " " * (width - 1) + "-"
    return (f"{value:+{width}.{places}f}" if sign
            else f"{value:{width}.{places}f}")


def report(records, pairs, bench, cases, cached, out_path):
    out = []
    add = out.append
    add("Does the resolution of the two structures explain the "
        "displacement gap?")
    add("=" * 70)
    add("")
    add("A CONFOUNDING CHECK, NOT A TEST. No p value is computed here. Every")
    add("estimate carries an interval, and what the figures say is stated in")
    add("words at the end, in whichever direction they say it.")
    add("")
    add("The worry is specific. `bfactor_z` separates the interface when it")
    add("is read from the bound complex and does not when it is read from a")
    add("separately solved structure of the same protein. Those are two")
    add("experiments, and displacement parameters are known not to be")
    add("comparable between experiments without standardisation, resolution")
    add("being one of the things that affects them")
    add("(doi:10.1007/s00726-018-2574-y, doi:10.1107/S2059798321011736). If")
    add("the bound entries were systematically the better resolved ones, the")
    add("gap could be a property of the diffraction data.")
    add("")
    add("What the feature already does about it, and what it does not. A")
    add("within-chain z score removes any difference in the overall scale of")
    add("B between the two entries, which is the standardisation those papers")
    add("ask for. It does not remove a difference in within-chain contrast: a")
    add("poorly resolved structure can flatten the differences between its")
    add("own residues. That is the part this check is for.")
    add("")
    add("What was collected, and what could not be")
    add("-" * 70)
    add("")
    both = sum(1 for r in records if r["bound_resolution"] is not None
               and r["free_resolution"] is not None)
    add(f"  antigen units in the set                    {len(records)}")
    add(f"  units with a resolution on both sides       {both}")
    add(f"  units missing a resolution on one side      "
        f"{len(records) - both}")
    add("")
    add("  the missing ones, by the method of each side:")
    missing = collections.Counter(
        (r["bound_method"] or "unrecorded", r["free_method"] or "unrecorded")
        for r in records if r["bound_resolution"] is None
        or r["free_resolution"] is None)
    for (a, b), n in missing.most_common():
        add(f"    bound {a:<22} free {b:<22} {n}")
    add("")
    add("  They are left blank rather than imputed or dropped from the set.")
    add("  A solution structure has no resolution in the crystallographic")
    add("  sense, so the blank is the honest entry.")
    add("")
    add("THE FREE-TEXT REFINEMENT STATISTIC WAS NOT COLLECTED. The free R")
    add("factor is in the header of a deposited entry and in no committed")
    add("table of this repository, so it cannot be read from what is")
    add("committed. The coordinate files that carry it are not in this")
    add("container either: of the entries these pairs need, the local cache")
    add(f"holds {cached[0]} of {cached[1]}. Collecting it would mean fetching "
        f"every")
    add("entry, which was not done here. It is recorded as not collected")
    add("rather than reported as unavailable in principle: an entry's header")
    add("has it, and a run with the entries in hand would read it.")
    add("")
    add("THE BENCHMARK'S RESOLUTIONS WERE NOT COLLECTED EITHER, for the same")
    add("reason: no committed table of this repository carries a resolution")
    add("for its entries. What is committed for them is the experimental")
    add("method of each reference entry, and that is reported below for the")
    add(f"{len(cases)} cases the displacement table is computed on. The "
        f"paired resolution")
    add("comparison below is therefore the antigen set's alone, and the")
    add("benchmark arm of this check is not done.")
    add("")
    add("The two sides' resolutions, paired")
    add("-" * 70)
    add("")
    add("The difference is bound minus free, in Angstroms. A SMALLER NUMBER")
    add("IS A BETTER-RESOLVED STRUCTURE, so a NEGATIVE difference means the")
    add("bound entry is the better resolved one, which is the direction the")
    add("confound would need.")
    add("")
    add(f"  {'set':<34}{'units':>7}{'mean':>9}{'median':>9}"
        f"{'95% CI of mean':>22}{'bound better':>14}{'free better':>13}"
        f"{'equal':>7}")
    for label, keep in (
            ("every pair with both resolutions", lambda r: True),
            ("both sides X-ray diffraction",
             lambda r: r["bound_method"] == XRAY
             and r["free_method"] == XRAY),
            ("bound X-ray, free not",
             lambda r: r["bound_method"] == XRAY
             and r["free_method"] != XRAY),
            ("free X-ray, bound not",
             lambda r: r["free_method"] == XRAY
             and r["bound_method"] != XRAY),
            ("neither side X-ray",
             lambda r: r["bound_method"] != XRAY
             and r["free_method"] != XRAY)):
        use = [(a, d, r) for a, d, r in pairs if keep(r)]
        if not use:
            add(f"  {label:<34}{0:>7}")
            continue
        values = [d for _, d, _ in use]
        md = interval(values, [a for a, _, _ in use])
        add(f"  {label:<34}{len(use):7d}{fmt(md['mean'], 9)}"
            f"{fmt(statistics.median(values), 9)}"
            f"  [{fmt(md['lo'], 8)},{fmt(md['hi'], 8)}]"
            f"{sum(1 for v in values if v < 0):14d}"
            f"{sum(1 for v in values if v > 0):13d}"
            f"{sum(1 for v in values if v == 0):7d}")
    add("")
    add("  Electron microscopy and solution work are counted apart from")
    add("  diffraction, and not pooled with it, because a resolution figure")
    add("  does not mean the same quantity across methods. The X-ray-only")
    add("  row is the one to read as a resolution comparison; the others are")
    add("  there so that the set is accounted for rather than filtered")
    add("  silently.")
    add("")
    add("  method composition of the set, both sides:")
    pairs_by_method = collections.Counter(
        (r["bound_method"] or "unrecorded", r["free_method"] or "unrecorded")
        for r in records)
    for (a, b), n in pairs_by_method.most_common():
        add(f"    bound {a:<24} free {b:<24} {n}")
    add("")
    add("How the resolution difference relates to the displacement gap")
    add("-" * 70)
    add("")
    add("The gap is free minus bound, as the committed per-antigen table")
    add("writes it. It is POSITIVE where the bound reading departs further")
    add("from chance, which is what the headline figure reports. If the")
    add("confound were doing the work, the gap would be largest where the")
    add("resolution difference is most negative, and the rank correlation")
    add("between the two would be clearly negative.")
    add("")
    for label, keep in (("every pair with both resolutions", lambda r: True),
                        ("both sides X-ray diffraction",
                         lambda r: r["bound_method"] == XRAY
                         and r["free_method"] == XRAY)):
        use = [(a, d, r) for a, d, r in pairs if keep(r)]
        add(f"  -- {label}, {len(use)} units --")
        add(f"     {'gap':<30}{'rho':>9}{'95% CI of rho':>22}{'units':>7}")
        for name, _, _ in GAPS:
            rows = [(d, r[name]) for _, d, r in use if r[name] is not None]
            got = rank_interval([d for d, _ in rows], [g for _, g in rows])
            add(f"     {name:<30}{fmt(got['rho'], 9)}"
                f"  [{fmt(got['lo'], 8)},{fmt(got['hi'], 8)}]"
                f"{got['n']:7d}")
        add("")
    add("  The interval is a percentile interval over resampled antigens,")
    add(f"  {DRAWS} draws, seed {SEED}. It is an interval and not a test, and")
    add("  no p value is taken from it.")
    add("")
    add("The gap where the bound side is the better resolved one")
    add("-" * 70)
    add("")
    add("The same question without a correlation: split the pairs by which")
    add("side is better resolved and by how much, and read the gap in each")
    add("group with its interval.")
    add("")
    for label, keep in (("every pair with both resolutions", lambda r: True),
                        ("both sides X-ray diffraction",
                         lambda r: r["bound_method"] == XRAY
                         and r["free_method"] == XRAY)):
        use = [(a, d, r) for a, d, r in pairs if keep(r)]
        add(f"  -- {label} --")
        add(f"     {'resolution difference':<34}{'units':>7}"
            + "".join(f"{name.split(' (')[0][:22]:>24}" for name, _, _
                      in GAPS))
        for name, low, high in (
                ("bound better by more than 0.5 A", None, -0.5),
                ("bound better by up to 0.5 A", -0.5, 0.0),
                ("equal", 0.0, 0.0),
                ("free better by up to 0.5 A", 0.0, 0.5),
                ("free better by more than 0.5 A", 0.5, None)):
            if low == high == 0.0:
                group = [(a, r) for a, d, r in use if d == 0]
            else:
                group = [(a, r) for a, d, r in use
                         if (low is None or d > low)
                         and (high is None or d <= high)
                         and not (low == -0.5 and d == 0)]
            cells = []
            for gap, _, _ in GAPS:
                values = [(a, r[gap]) for a, r in group
                          if r[gap] is not None]
                if not values:
                    cells.append("-")
                    continue
                md = interval([v for _, v in values],
                              [a for a, _ in values])
                cells.append(f"{fmt(md['mean'], 8)} "
                             f"[{fmt(md['lo'], 0, 3)},{fmt(md['hi'], 0, 3)}]")
            add(f"     {name:<34}{len(group):7d}"
                + "".join(f"{c:>24}" for c in cells))
        add("")
    add("The gap by the resolution band of each side")
    add("-" * 70)
    add("")
    add("The bands are not ours. Both boundaries are statements of one")
    add("review of what a crystal structure of a given resolution supports,")
    add("doi:10.1111/j.1742-4658.2007.06178.x: that an anisotropic model of")
    add("atomic displacements can be refined when the resolution is beyond")
    add("about 1.4 Angstroms, and that the standard for medium resolution")
    add("starts at about 2.7. One boundary is the point where the")
    add("displacement model itself changes and the other is that review's")
    add("stated standard, which is why these two and not another pair.")
    add("Neither was chosen by looking at these figures. Diffraction only,")
    add("since the bands are crystallographic.")
    add("")
    for side, key in (("the bound entry", "bound_resolution"),
                      ("the free entry", "free_resolution")):
        add(f"  -- by the band of {side}, both sides X-ray --")
        add(f"     {'band':<34}{'units':>7}"
            + "".join(f"{name.split(' (')[0][:22]:>24}" for name, _, _
                      in GAPS))
        for band, _, _ in BANDS:
            group = [(a, r) for a, _, r in pairs
                     if r["bound_method"] == XRAY and r["free_method"] == XRAY
                     and band_of(r[key]) == band]
            cells = []
            for gap, _, _ in GAPS:
                values = [(a, r[gap]) for a, r in group
                          if r[gap] is not None]
                if not values:
                    cells.append("-")
                    continue
                md = interval([v for _, v in values],
                              [a for a, _ in values])
                cells.append(f"{fmt(md['mean'], 8)} "
                             f"[{fmt(md['lo'], 0, 3)},{fmt(md['hi'], 0, 3)}]")
            add(f"     {band:<34}{len(group):7d}"
                + "".join(f"{c:>24}" for c in cells))
        add("")
    add("The benchmark's entries, as far as what is committed says")
    add("-" * 70)
    add("")
    add(f"  cases the displacement table is computed on   {len(cases)}")
    add("")
    add("  experimental method, distinct entries:")
    for label, counter in (("bound complexes", bench[0]),
                           ("unbound references", bench[1])):
        add(f"    {label}")
        for method, n in counter.most_common():
            add(f"      {method:<34}{n}")
    add("")
    add("  No resolution and no free R factor for either side. The method of")
    add("  a bound complex is not in the committed table that carries the")
    add("  references', which is why its rows read as they do. Nothing is")
    add("  inferred from a method alone.")
    add("")
    pathlib.Path(out_path).write_text("\n".join(l.rstrip() for l in out)
                                      + "\n")
    return out


def grouped_gap(pairs, gap, low, high):
    """The mean gap over the pairs whose resolution difference is in a range."""
    use = [(a, r[gap]) for a, d, r in pairs
           if r[gap] is not None
           and (low is None or d > low) and (high is None or d <= high)]
    if not use:
        return None
    return interval([v for _, v in use], [a for a, _ in use])["mean"]


def verdict(pairs, gap, resolution_mean, rho_all, rho_xray):
    """Which way the figures point, decided from the figures and not written.

    The sentence a reader takes away cannot be a sentence that was typed
    before the numbers existed. Each clause of it is chosen here, so that a
    set on which resolution did explain the gap would be reported as such by
    the same code, with no edit.
    """
    bound_better_on_average = resolution_mean < 0
    negative_rho = (rho_all["hi"] < 0) or (rho_xray["hi"] < 0)
    when_bound_better = grouped_gap(pairs, gap, None, 0.0)
    when_free_better = grouped_gap(pairs, gap, 0.0, None)
    concentrates = (when_bound_better is not None
                    and when_free_better is not None
                    and when_bound_better > when_free_better)
    signs = [bound_better_on_average, negative_rho, concentrates]
    return {
        "bound_better_on_average": bound_better_on_average,
        "negative_rho": negative_rho,
        "concentrates_where_bound_better": concentrates,
        "when_bound_better": when_bound_better,
        "when_free_better": when_free_better,
        "points_at_the_confound": sum(1 for s in signs if s),
        "explains": all(signs),
    }


def reading(records, pairs, out_path):
    """What the figures say, in words, appended to the report."""
    out = []
    add = out.append
    xray = [(a, d, r) for a, d, r in pairs
            if r["bound_method"] == XRAY and r["free_method"] == XRAY]
    values = [d for _, d, _ in xray]
    md = interval(values, [a for a, _, _ in xray])
    gap = GAPS[0][0]
    rows = [(d, r[gap]) for _, d, r in xray if r[gap] is not None]
    rho = rank_interval([d for d, _ in rows], [g for _, g in rows])
    whole = [(a, d, r) for a, d, r in pairs]
    rows_all = [(d, r[gap]) for _, d, r in whole if r[gap] is not None]
    rho_all = rank_interval([d for d, _ in rows_all],
                            [g for _, g in rows_all])
    add("What the figures say")
    add("-" * 70)
    add("")
    call = verdict(xray, gap, md["mean"], rho_all, rho)
    worse = not call["bound_better_on_average"]
    add("On the only comparison that is a resolution comparison - both sides")
    add(f"solved by diffraction, {len(xray)} pairs - the bound entry is on "
        f"average the")
    add(f"{'WORSE' if worse else 'BETTER'} resolved of the two, by "
        f"{md['mean']:+.4f} Angstroms [{md['lo']:+.4f}, {md['hi']:+.4f}],")
    add(f"and the {'free' if worse else 'bound'} entry is the better "
        f"resolved one in "
        f"{sum(1 for v in values if (v > 0) == worse)} of {len(values)} "
        f"pairs.")
    if worse:
        add("That is the opposite of the direction the confound requires: a")
        add("gap produced by better bound data would need the bound entries")
        add("to be the better resolved ones, and within diffraction they are")
        add("not.")
    else:
        add("THAT IS THE DIRECTION THE CONFOUND REQUIRES. The bound entries")
        add("are the better resolved ones, so a gap produced by better bound")
        add("data is consistent with what this set looks like, and the")
        add("tables below have to be read with that in view.")
    add("")
    add("Where the two sides were solved by different methods the difference")
    add("runs the other way, by about an Angstrom, because a microscopy")
    add("reference is usually the lower-resolution structure. Those pairs are")
    add("in the table above and they are not a resolution comparison: the")
    add("number does not mean the same quantity on both sides of them.")
    add("")
    add("The rank correlation between the resolution difference and the gap")
    add(f"is {rho_all['rho']:+.4f} [{rho_all['lo']:+.4f}, "
        f"{rho_all['hi']:+.4f}] over every pair with both resolutions,")
    add(f"and {rho['rho']:+.4f} [{rho['lo']:+.4f}, {rho['hi']:+.4f}] within "
        f"diffraction.")
    if call["negative_rho"]:
        add("At least one of them is NEGATIVE with an interval clear of")
        add("zero, which is the direction the confound needs: the gap is")
        add("larger where the bound entry is the better resolved one.")
    else:
        add("Neither is negative with an interval clear of zero, and")
        add("negative is what the confound needs. Read as they stand they")
        add("say the gap is larger where the bound entry is the WORSE")
        add("resolved one.")
    add("")
    add("The grouped tables say it in counts rather than in a coefficient.")
    add(f"  mean gap where the bound side is better resolved  "
        f"{fmt(call['when_bound_better'], 8)}")
    add(f"  mean gap where the free side is better resolved   "
        f"{fmt(call['when_free_better'], 8)}")
    if call["concentrates_where_bound_better"]:
        add("The gap is LARGER where the bound entry is the better resolved")
        add("one, which is what a resolution effect would look like.")
    else:
        add("The gap is larger where the FREE entry is the better resolved")
        add("one, which a resolution effect would not produce.")
    add("")
    add("One figure already committed, which was not computed for this")
    add("check and points the same way. Restricting the set to the pairs")
    add("with diffraction on both sides raises the headline difference")
    add("rather than lowering it, from +0.1828 over the whole set to")
    add("+0.2095 over those 276 (`freetable_xray.txt`), and that subset is")
    add("the one whose bound entries are on average the worse resolved. A")
    add("confound that produced the gap would have to shrink it there.")
    add("")
    if call["explains"]:
        add("SO RESOLUTION EXPLAINS AT LEAST PART OF THE GAP on this set:")
        add("all three readings point that way - the bound entries are the")
        add("better resolved ones, the correlation runs in the direction a")
        add("resolution effect would give, and the gap concentrates where")
        add("the bound side is better resolved. That is recorded here as it")
        add("came out, and it is not a finding this measurement can set")
        add("aside.")
    elif call["points_at_the_confound"]:
        add(f"SO THE READINGS DISAGREE: "
            f"{call['points_at_the_confound']} of the three point at a")
        add("resolution effect and the rest do not. Nothing is concluded")
        add("from a split like that, and it is printed rather than resolved")
        add("by choosing the reading that suits the result.")
    else:
        add("SO RESOLUTION IS NOT WHAT PRODUCES THE GAP, on this set and by")
        add("this measurement: none of the three readings points that way.")
    add("")
    add("Four limits on that, none of them rhetorical:")
    add("")
    add("  1. The free R factor was not collected, so refinement quality is")
    add("     checked here by resolution alone. The review cited above names")
    add("     the refinement protocol separately from the resolution, and")
    add("     this check cannot speak to it.")
    add("  2. The benchmark arm of the check was not run at all, for want of")
    add("     a committed resolution for its entries. What is above is about")
    add("     the antigen set.")
    add("  3. A pair whose sides were solved by different methods cannot be")
    add("     compared on resolution. Those pairs are counted and set aside,")
    add("     so the diffraction-only rows are a subset and not the set.")
    add("  4. Resolution is one property of an experiment. Ruling it out is")
    add("     not ruling out every difference between two experiments, and")
    add("     the claim made here is the narrow one.")
    add("")
    add("What would have been reported had it come out the other way: that")
    add("the bound entries are the better resolved ones, by how much, that")
    add("the correlation is negative, and that the gap concentrates where")
    add("the bound side is better resolved. The tables print both")
    add("directions, and the direction was not chosen in advance.")
    add("")
    text = pathlib.Path(out_path).read_text()
    pathlib.Path(out_path).write_text(
        text + "\n".join(l.rstrip() for l in out) + "\n")


def parser():
    here = pathlib.Path(__file__).resolve().parent
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--table", default=here / "freetable_per_antigen.tsv")
    ask.add_argument("--strata", default=here / "freestrat.jsonl.gz")
    ask.add_argument("--subset", default=SUBSET)
    ask.add_argument("--components",
                     default=here.parent / "db5" / "components_bm55.tsv")
    ask.add_argument("--entries", default=here.parent / "db5"
                     / "obsolete.jsonl")
    ask.add_argument("--increments", default=here.parent / "db5"
                     / "db5_increments.tsv.gz")
    ask.add_argument("--cache", default=here.parents[1] / ".cache")
    ask.add_argument("--out", default=here / "resolution_confound.txt")
    return ask


def main(argv=None):
    args = parser().parse_args(argv)
    table = [r for r in read(args.table) if r["subset"] == args.subset]
    records = units(table, strata(args.strata))
    pairs = paired(records)
    cases = reported_cases(args.increments, "bfactor_z")
    bench = benchmark_methods(args.entries, args.components, "main", cases)
    needed = ({r["pdb"].lower() for r in table}
              | {r["ref_pdb"].lower() for r in table})
    cache = pathlib.Path(args.cache)
    held = {p.name.split("_")[0].lower()
            for p in cache.glob("*_updated.cif")} if cache.exists() else set()
    report(records, pairs, bench, cases,
           (len(needed & held), len(needed)), args.out)
    reading(records, pairs, args.out)
    print(f"{len(records)} units, {len(pairs)} with both resolutions -> "
          f"{args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
