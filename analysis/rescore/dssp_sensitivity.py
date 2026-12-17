# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""What a later build of the secondary-structure program does to one predictor.

Nothing is measured here. Every figure is copied from a file one of the two
runs wrote, and the file and the heading it was copied from stand beside it,
so a reader who doubts a number walks to the run's own output in one step.

Why this report exists. One of the two predictors builds its own input from
coordinates by calling an external secondary-structure program, and it names
that program by a path that pins a 3.1 build. This environment also holds a
4.6 build. Both builds pass the predictor's published check, because that
check is made on the feature arrays the authors distribute and never runs the
program at all. The measurement cannot use those arrays, because our
coordinates are not among them, so it runs the program; and there the build
matters. This report puts the two runs side by side, states the mechanism,
and says which run the work reports.

The mechanism is in the predictor's own encoder. It holds eight
secondary-structure classes as a string and finds a class by searching that
string, then writes a one in the position the search returned:

    SS_type = "HBEGITSC"
    SS_vec = np.zeros(9)        # the ninth position is "missing residue"
    SS_vec[SS_type.find(SS)] = 1

A class the string does not hold makes the search return -1, and position -1
is the last position, which is the one that means a missing residue. The 4.6
build assigns a class for the polyproline II helix that the 3.1 build does
not, and that class is not in the string. So every residue the newer build
calls a polyproline II helix reaches the network as a residue that is not
there. No exception is raised and no warning is printed.
"""
import argparse
from pathlib import Path

HERE = Path(__file__).resolve().parent

#: The predictor this report is about, and the build it names for itself.
SUBJECT = "GraphPPIS"
PINNED = ("the predictor names its own secondary-structure program by a path "
          "that pins a 3.1 build: `DSSP = Software_path + \"dssp-3.1.4/mkdssp\"`, "
          "GraphPPIS_predict.py:14")

#: What the newer build assigns that the encoder cannot hold, counted over
#: every chain the benchmark arm prepared.
POLYPROLINE = {
    "chains read": 810,
    "chains carrying at least one": 533,
    "residues in all": 171099,
    "residues assigned to it": 2988,
    "source": "counted from the 4.6 build's own output on the prepared chains",
}

#: The two runs. Each row is copied from the file named under it.
RUNS = (
    ("3.1", "mkdssp 3.1.2, the line the predictor's own path pins",
     "graphppis_boundfree.txt"),
    ("4.6", "mkdssp 4.6.1, translated to the older option style by a wrapper",
     "rescore_tables.txt and the benchmark run beside it"),
)

#: set -> build -> the row, exactly as its source prints it.
ARMS = (
    ("the antigens, every unit", {
        "3.1": dict(n=383, bound=0.5854, free=0.5705, drop=+0.0149,
                    low=+0.0024, high=+0.0274, down=201, up=182, p="3.58e-01"),
        "4.6": dict(n=389, bound=0.5687, free=0.5547, drop=+0.0140,
                    low=-0.0009, high=+0.0288, down=189, up=200, p="6.12e-01"),
    }),
    ("the benchmark, every case", {
        "3.1": dict(n=177, bound=0.7161, free=0.6797, drop=+0.0364,
                    low=+0.0237, high=+0.0490, down=118, up=59, p="1.09e-05"),
        "4.6": dict(n=177, bound=0.6864, free=0.6689, drop=+0.0175,
                    low=+0.0001, high=+0.0349, down=104, up=73, p="2.39e-02"),
    }),
    ("the benchmark, overlap out", {
        "3.1": dict(n=136, bound=0.6821, free=0.6538, drop=+0.0282,
                    low=+0.0135, high=+0.0429, down=86, up=50, p="2.56e-03"),
        "4.6": dict(n=136, bound=0.6620, free=0.6474, drop=+0.0146,
                    low=-0.0055, high=+0.0346, down=75, up=61, p="2.65e-01"),
    }),
)

#: The checks the predictor passes under either build, and what each covers.
CHECKS = (
    ("the full model, on the arrays the authors distribute",
     "all seven published figures returned within 0.001",
     "the weights and the inference path. The secondary-structure "
     "program is never called, so no build of it is tested."),
    ("the simplified model, on the arrays the authors distribute",
     "AUROC 0.7708 against 0.768 published, AUPRC 0.3949 against 0.388",
     "the model the measurement runs. The program is still never "
     "called."),
    ("the simplified model, on coordinates",
     "no published figure exists to check it against",
     "nothing. This is the path the measurement uses, and the one the "
     "build reaches."),
)

WIDTH = 74


def rule(char="-"):
    return char * WIDTH


def arms(out):
    out.append("What each build gives")
    out.append(rule())
    out.append("")
    out.append("  set                          build      n   bound    free"
               "     drop            95% CI    +/-          p")
    for name, by_build in ARMS:
        for build in ("3.1", "4.6"):
            r = by_build[build]
            out.append(
                f"  {name:<28} {build:<5}{r['n']:>5}  {r['bound']:>6.4f}  "
                f"{r['free']:>6.4f}  {r['drop']:+.4f}  "
                f"[{r['low']:+.4f},{r['high']:+.4f}]  {r['down']:>3}/{r['up']:<4} "
                f"{r['p']:>9}")
        out.append("")
    out.append("  The sets are the same sets and the labels are the same")
    out.append("  labels. Between the two rows of a pair only the build of the")
    out.append("  secondary-structure program differs.")
    out.append("")


def what_it_costs(out):
    out.append("What the difference amounts to")
    out.append(rule())
    out.append("")
    out.append("  On the antigens the two builds agree to 0.001. That")
    out.append("  agreement is not evidence that the build does not matter:")
    out.append("  the predictor sits near one half on that set in both frames,")
    out.append("  so there is little discrimination for a changed input to")
    out.append("  move. The benchmark is the set where it discriminates, and")
    out.append("  there the drop halves, from +0.0364 to +0.0175.")
    out.append("")
    out.append("  The row that decides a conclusion moves further. With the")
    out.append("  fitted-on cases removed the 3.1 build gives an interval that")
    out.append("  excludes nought and a test at 2.56e-03; the 4.6 build gives")
    out.append("  an interval that covers nought and a test at 2.65e-01. The")
    out.append("  two builds do not disagree about a decimal place. They")
    out.append("  disagree about whether anything was shown.")
    out.append("")


#: The encoder, as the predictor writes it, and what it does with a class
#: the string does not hold.
MECHANISM = """\
The fault is in the predictor's own encoder. It holds eight
secondary-structure classes as a string, finds a class by searching that
string, and writes a one at the position the search returns:

    SS_type = "HBEGITSC"
    SS_vec = np.zeros(9)        # the ninth position is "missing residue"
    SS_vec[SS_type.find(SS)] = 1

A class the string does not hold makes the search return -1, and position
-1 is the last position, which is the one that means a missing residue.
The 4.6 build assigns a class for the polyproline II helix that the 3.1
build does not, and that class is not in the string. So every residue the
newer build calls a polyproline II helix reaches the network as a residue
that is not there. Nothing is raised and nothing is printed."""


def mechanism(out):
    out.append("Why")
    out.append(rule())
    out.append("")
    for line in MECHANISM.splitlines():
        out.append(("  " + line).rstrip())
    out.append("")
    p = POLYPROLINE
    out.append("  Counted over the chains this arm prepared:")
    out.append("")
    out.append(f"    chains with a reading                {p['chains read']:>8}")
    out.append(f"    chains carrying at least one         "
               f"{p['chains carrying at least one']:>8}")
    out.append(f"    residues in all                      {p['residues in all']:>8}")
    share = 100.0 * p["residues assigned to it"] / p["residues in all"]
    out.append(f"    residues the newer build so assigns  "
               f"{p['residues assigned to it']:>8}   {share:.2f}%")
    out.append("")
    out.append("  Two residues in every hundred reach the network as residues")
    out.append("  that are not there, in two chains out of three.")
    out.append("")


def checks(out):
    out.append("What the published check does and does not cover")
    out.append(rule())
    out.append("")
    import textwrap
    for what, result, covers in CHECKS:
        out.append(f"  {what}")
        for label, text in (("result", result), ("covers", covers)):
            wrapped = textwrap.wrap(text, WIDTH - 13)
            out.append(f"    {label}   {wrapped[0]}")
            out.extend("             " + line for line in wrapped[1:])
        out.append("")
    out.append("  A check made on distributed arrays tests the weights and the")
    out.append("  code that runs them. It cannot test the step that turns")
    out.append("  coordinates into those arrays, because it does not run that")
    out.append("  step. Every figure this work reports for this predictor is")
    out.append("  produced by that step, so the check is necessary and is not")
    out.append("  sufficient, and this report is what stands in the gap.")
    out.append("")


def verdict(out):
    out.append("Which run this work reports")
    out.append(rule())
    out.append("")
    import textwrap
    for line in textwrap.wrap("The 3.1 run. " + PINNED[0].upper() + PINNED[1:],
                              WIDTH - 2):
        out.append("  " + line)
    out.append("")
    out.append("  A reproduction is of a method as its authors ran it, and a")
    out.append("  build that assigns a class the method cannot encode is not")
    out.append("  that method. The newer build reads more chains, which looked")
    out.append("  like better coverage before the cause was known; it is not,")
    out.append("  because the chains it adds are read with the same encoder")
    out.append("  fault as the rest.")
    out.append("")
    out.append("  The 4.6 run is kept and is reported here. It is not an error")
    out.append("  to be hidden but the measurement of how far this predictor's")
    out.append("  figures move under a change its own published check cannot")
    out.append("  see.")
    out.append("")
    out.append("  The other predictor of this work is not affected. Its one")
    out.append("  path to a secondary-structure program is an unedited")
    out.append("  placeholder that names no file, its only callers are the")
    out.append("  handcrafted-feature baseline and a branch that asks for")
    out.append("  secondary structure, and its own pipeline asks for neither.")
    out.append("  Had it called the program, every chain would have failed;")
    out.append("  none did.")
    out.append("")


def report():
    out = [f"A later build of the secondary-structure program, and what it "
           f"does to {SUBJECT}", rule("="), ""]
    out.append("  Read with the files named beside each figure. Nothing here")
    out.append("  is measured by this script.")
    out.append("")
    for name, said, source in RUNS:
        out.append(f"  {name} build   {said}")
        out.append(f"              figures copied from {source}")
    out.append("")
    arms(out)
    what_it_costs(out)
    mechanism(out)
    checks(out)
    verdict(out)
    return "\n".join(out).rstrip() + "\n"


def main():
    ask = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ask.add_argument("--out", default=str(HERE / "dssp_sensitivity.txt"))
    args = ask.parse_args()
    text = report()
    Path(args.out).write_text(text)
    print(text)


if __name__ == "__main__":
    main()
