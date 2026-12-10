# Copyright (c) 2026 ELSEEK Inc. Released under the MIT License.
"""Running ScanNet on the antibody model, with the model proved and not assumed.

ScanNet's prediction script answers three different questions from one entry
point. Its mode argument chooses between a protein-protein model, a
protein-antibody model and a disordered-protein model, and the default is the
protein-protein one. The antigens of this measurement are antibody-antigen,
so the only correct model is the protein-antibody one, `ScanNet_PAI`, and
`docs/rescore_design.md` fixes that before any score is read.

A default is not a thing to rely on for that. It is one word in an argument
parser in somebody else's repository; it is not the choice this work needs;
and a later version of that repository may move it without telling anyone.
Running the default here would score a different quantity and would be a
mistake of ours rather than a property of the method. So the mode is written
down here, and the tool is not taken at its word about what it then loaded.

Four checks, each independent of the others, and all four recorded:

1. **The mode cannot be passed in.** It is a constant of this module, this
   module's command line has no option that sets it, and the built argument
   list is asserted to carry it.
2. **The mapping is read from the tool's own source.** The assignment binding
   the epitope mode to a list of model names is parsed out of the prediction
   script and evaluated, and the run stops unless every name it yields begins
   with `ScanNet_PAI`. The same read checks that the interface mode maps to
   something else, because a source that answered `ScanNet_PAI` for every mode
   would pass a check that looked at one mode only.
3. **The model folder handed to the run holds nothing else.** ScanNet
   resolves that folder relative to the working directory, so each run gets a
   directory of its own holding only the files named in step two. A load of
   any other model then cannot go wrong quietly: the file is not there.
4. **The tool's own log has to say so, and the output has to look like its
   output.** The run stops unless the log names the epitope model and no
   other, and unless the per-residue file carries the header that model's
   writer produces.

What each check is worth is worth stating. Step two reads intent from source
and would miss a mapping changed at run time. Step three is the only one that
constrains the process rather than describing it, and it is the reason a
wrong model is an error and not a number. Step four reads the tool's own
report, which is evidence and not proof. Together they make a silently
substituted model a failure at the point of substitution.

Every run writes down what was loaded: the model names, each file's size and
SHA-256 digest, the command as issued, and the tool's own matching log lines.
That record is as much the point of this module as the prediction is, because
a figure from the wrong model is worse than no figure at all.

Nothing here scores, aggregates or tests. It runs one chain of one structure
and writes one record, so that the measurement can be assembled from records
that each say which model produced them.
"""
import argparse
import ast
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

#: The mode this module runs, and the only one. Not an argument.
MODE = "epitope"
#: Every model file the mode may resolve to has to begin with this.
REQUIRED_PREFIX = "ScanNet_PAI"
#: The variable in the tool's source that the mode resolves through. The
#: alignment-free variant is the one `docs/rescore_design.md` fixed, because
#: the alignment variant needs a sequence database this work cannot obtain.
MODE_VARIABLE = "epitope_model_noMSA"
#: Read as well, and required to disagree with the one above. A source in
#: which every mode mapped to the antibody model would satisfy a check that
#: only looked at the mode being used.
CONTROL_VARIABLE = "interface_model_noMSA"
#: The two files ScanNet stores a network as.
SUFFIXES = (".h5", ".data")
#: What the tool prints when it loads a network, and the name it prints for
#: each mode. The log is required to name the first and neither of the rest.
LOG_MARK = "Loading model "
EXPECTED_LOG_NAME = "ScanNet_epitope"
FORBIDDEN_LOG_NAMES = ("ScanNet_interface", "ScanNet_idp")
#: The header the tool's own writer puts on a per-residue prediction file.
EXPECTED_HEADER = "Model,Chain,Residue Index,Sequence,Binding site probability"


class WrongModel(RuntimeError):
    """Raised where the model in play is not, or cannot be shown to be, PAI.

    Every failure of the four checks raises this and nothing else, so that a
    caller cannot catch a narrower error and carry on with a prediction of
    unknown provenance.
    """


def _evaluate(node, where):
    """Evaluate one assignment's right-hand side with almost nothing in scope.

    The tool writes its model lists as comprehensions over `range`, so a
    literal evaluation will not do. Compiling the single expression with no
    builtins but `range` keeps the read to what the source says.
    """
    try:
        code = compile(ast.Expression(body=node), str(where), "eval")
        value = eval(code, {"__builtins__": {"range": range}}, {})   # noqa: S307
    except Exception as exc:                                  # pragma: no cover
        raise WrongModel(
            f"the assignment in {where} could not be read: {exc}") from exc
    if isinstance(value, str):
        return (value,)
    if isinstance(value, (list, tuple)) and all(
            isinstance(item, str) for item in value):
        return tuple(value)
    raise WrongModel(
        f"the assignment in {where} is not a model name or a list of them: "
        f"{value!r}")


def read_mapping(script, variable):
    """The model names a variable of the tool's prediction script resolves to.

    Read from the source rather than from a note of what it used to say.
    """
    script = Path(script)
    try:
        source = script.read_text()
    except OSError as exc:
        raise WrongModel(f"the prediction script {script} is not readable: "
                         f"{exc}") from exc
    try:
        tree = ast.parse(source, filename=str(script))
    except SyntaxError as exc:
        raise WrongModel(f"the prediction script {script} does not parse: "
                         f"{exc}") from exc
    found = [node for node in tree.body
             if isinstance(node, ast.Assign)
             and any(isinstance(target, ast.Name) and target.id == variable
                     for target in node.targets)]
    if not found:
        raise WrongModel(
            f"{script} assigns no {variable}, so which model the mode loads "
            "cannot be read from it")
    if len(found) > 1:
        raise WrongModel(
            f"{script} assigns {variable} more than once, so which assignment "
            "is in force cannot be read from it")
    return _evaluate(found[0].value, script)


def epitope_models(script):
    """The model names the epitope mode loads, refused unless all are PAI."""
    names = read_mapping(script, MODE_VARIABLE)
    if not names:
        raise WrongModel(f"{MODE_VARIABLE} resolves to no model at all")
    wrong = [name for name in names if not name.startswith(REQUIRED_PREFIX)]
    if wrong:
        raise WrongModel(
            f"{MODE_VARIABLE} resolves to {sorted(wrong)}, and this "
            f"measurement runs only models whose name begins "
            f"{REQUIRED_PREFIX}")
    control = read_mapping(script, CONTROL_VARIABLE)
    if any(name.startswith(REQUIRED_PREFIX) for name in control):
        raise WrongModel(
            f"{CONTROL_VARIABLE} also resolves to a {REQUIRED_PREFIX} model, "
            "so the mapping does not distinguish the modes and the check on "
            f"{MODE_VARIABLE} proves nothing")
    return names


def digest(path):
    """A file's SHA-256 digest, read in pieces so a large network fits."""
    sha = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            sha.update(block)
    return sha.hexdigest()


def prepare_model_folder(source, names, destination, link=True):
    """A model folder holding the named networks and nothing else.

    ScanNet reads its model folder relative to the working directory, so
    giving the run a folder of its own is what turns a wrong model from a
    number into a missing file. Returns one record per file.
    """
    source, destination = Path(source), Path(destination)
    if destination.exists():
        shutil.rmtree(destination)
    destination.mkdir(parents=True)
    records = []
    for name in names:
        for suffix in SUFFIXES:
            origin = source / f"{name}{suffix}"
            if not origin.is_file():
                raise WrongModel(
                    f"the model file {origin} is missing, so {name} cannot be "
                    "the model that runs")
            target = destination / origin.name
            if link:
                target.symlink_to(origin.resolve())
            else:
                shutil.copy2(origin, target)
            records.append({"file": origin.name,
                            "bytes": origin.stat().st_size,
                            "sha256": digest(origin)})
    stray = sorted(item.name for item in destination.iterdir()
                   if item.name not in {record["file"] for record in records})
    if stray:                                                 # pragma: no cover
        raise WrongModel(
            f"the prepared model folder also holds {stray}, so it does not "
            "constrain which model loads")
    return records


def argv(script, query, predictions):
    """The command this module issues, with the mode in it and not optional."""
    built = [sys.executable, str(Path(script).resolve()),
             query,
             "--mode", MODE,
             "--noMSA",
             "--pdb",
             "--predictions_folder", str(Path(predictions)) + "/"]
    if "--mode" not in built or built[built.index("--mode") + 1] != MODE:
        raise WrongModel(                                     # pragma: no cover
            "the command was built without the mode, which is the one thing "
            "it may not be built without")
    return built


def check_log(text):
    """The tool's own report of what it loaded, required to name PAI alone."""
    lines = [line.strip() for line in text.splitlines() if LOG_MARK in line]
    if not lines:
        raise WrongModel(
            f"the run printed no {LOG_MARK.strip()!r} line, so it did not say "
            "which model it loaded")
    for forbidden in FORBIDDEN_LOG_NAMES:
        named = [line for line in lines if forbidden in line]
        if named:
            raise WrongModel(
                f"the run reports loading {forbidden}: {named}")
    named = [line for line in lines if EXPECTED_LOG_NAME in line]
    if not named:
        raise WrongModel(
            f"no {LOG_MARK.strip()!r} line names {EXPECTED_LOG_NAME}: {lines}")
    return named


def check_header(path):
    """The per-residue file, required to carry the header that writer makes."""
    path = Path(path)
    if not path.is_file():
        raise WrongModel(f"the run wrote no per-residue file at {path}")
    with open(path) as handle:
        header = handle.readline().strip()
    if header != EXPECTED_HEADER:
        raise WrongModel(
            f"{path} carries the header {header!r}, not the one the "
            "per-residue writer of this model produces")
    return header


def query_name(pdb, chain):
    """The tool's own way of naming a chain of a local file: path, then chain."""
    return f"{Path(pdb).resolve()}_{chain}"


def run(scannet, pdb, chain, out, link=True, execute=True):
    """One chain of one structure, with the four checks around it.

    With `execute` false the first three checks are made and nothing is run,
    which is how the guard is exercised before the tool is installed.
    """
    scannet, out = Path(scannet).resolve(), Path(out).resolve()
    script = scannet / "predict_bindingsites.py"
    names = epitope_models(script)
    out.mkdir(parents=True, exist_ok=True)
    files = prepare_model_folder(scannet / "models", names, out / "models",
                                 link=link)
    command = argv(script, query_name(pdb, chain), out / "predictions")
    record = {"mode": MODE,
              "models": list(names),
              "model_files": files,
              "command": command,
              "scannet": str(scannet),
              "input": str(Path(pdb).resolve()),
              "chain": chain,
              "executed": bool(execute)}
    if not execute:
        return record
    finished = subprocess.run(command, cwd=out, capture_output=True, text=True)
    text = finished.stdout + finished.stderr
    (out / "scannet.log").write_text(text)
    record["returncode"] = finished.returncode
    if finished.returncode != 0:
        raise WrongModel(
            f"the run failed with status {finished.returncode}; its log is at "
            f"{out / 'scannet.log'}")
    record["log"] = check_log(text)
    predictions = sorted((out / "predictions").rglob("predictions_*.csv"))
    if len(predictions) != 1:
        raise WrongModel(
            f"the run wrote {len(predictions)} per-residue files, and one "
            "chain of one structure makes one")
    record["predictions"] = str(predictions[0])
    record["header"] = check_header(predictions[0])
    return record


def parser():
    """This module's own command line, which cannot set the mode."""
    built = argparse.ArgumentParser(
        description="Run ScanNet's antibody model on one chain, and record "
                    "which model file it loaded. The mode is not an option.")
    built.add_argument("--scannet", required=True,
                       help="the ScanNet checkout")
    built.add_argument("--pdb", required=True,
                       help="the coordinate file, antibody already removed")
    built.add_argument("--chain", required=True, help="the antigen chain")
    built.add_argument("--out", required=True,
                       help="where the model folder, log and record go")
    built.add_argument("--copy", action="store_true",
                       help="copy the model files instead of linking them")
    built.add_argument("--checks-only", action="store_true",
                       help="make the checks that need no run, and stop")
    offered = {option for action in built._actions
               for option in action.option_strings}
    if any("mode" in option for option in offered):           # pragma: no cover
        raise WrongModel(
            "this command line must not be able to set the mode, and it "
            f"offers {sorted(offered)}")
    return built


def main(arguments=None):
    parsed = parser().parse_args(arguments)
    record = run(parsed.scannet, parsed.pdb, parsed.chain, parsed.out,
                 link=not parsed.copy, execute=not parsed.checks_only)
    out = Path(parsed.out) / "scannet_record.json"
    out.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    print(json.dumps(record, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
