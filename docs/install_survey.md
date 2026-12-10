# Whether the three subjects can be installed and run here

Kwangkook Lee

`rescore_design.md` names three primary subjects and makes two of its own
rules turn on installability: EquiPPIS may be dropped if its preprocessing
cannot be installed, and every subject must first reproduce a figure its own
authors report. Neither rule can be applied on an opinion, so this document
records what happened when each repository was actually fetched and each
dependency actually installed, with the point of failure quoted where there
was one.

**Nothing here is the measurement.** No method was run on the bound-free
pairs, no AUC was computed, and no reproduction figure was read. What was run
is a smoke test for each method: one structure, or the example set the
repository itself ships, enough to say whether the installed thing produces a
per-residue score at all. No number from any of those runs appears in this
work's results, and none is quoted here.

## What this environment provides, and what it refuses

| Thing | State |
|---|---|
| Interpreters | the system's own, none older |
| Interpreter downloads | the host that serves the version manager's builds is refused by the network policy |
| Distribution packages | current long-term-support Ubuntu; it offers no interpreter old enough for either pinned stack, and no older TLS library to build one against |
| Package index | reachable, and every Python dependency below came from it |
| The framework's own wheel index | the host is refused by the network policy |
| Container daemon | the daemon starts, and an image pull is refused by this session's permission layer rather than by the network |
| Compilers and build tools | present, and used below |
| Processors, memory, writable disk | four, fifteen gigabytes, tens of gigabytes |

Two of those deserve a sentence each, because they decide the result.

The interpreter situation is not a matter of effort. The version manager can
install many interpreter versions, but the host it downloads them from
answers this environment with a policy denial, so the available interpreters
are the system's own and nothing older. The distribution's archive carries no
older interpreter either, and building one from source would need a TLS
library that the archive no longer carries.

The container daemon could be started, and the pull of an authors' image was
then refused by this session's own permission layer, with the reason given as
unauthorised. That is a decision for the user and not a property of the
network, so it is reported as a question rather than as a blocker.

## The three in one table

| Method | Installs | Runs on a structure | Can featurise our antigens | Where it stops |
|---|---|---|---|---|
| GraphPPIS | yes | yes, end to end | yes, in its default model | nothing; the full model needs two sequence databases |
| EquiPPIS | yes | yes, on the example set it ships | no | its preprocessing needs a sequence database and an embedding, neither obtainable |
| ScanNet | no | no | no | its network code is written against the first-generation framework API |

## GraphPPIS

**Installed and run end to end.** The repository was cloned, three Python
packages were installed from the index, one external program was built from
source, and the method then produced a per-residue probability for every
residue of a chain handed to it, in its own output format, to the four
decimal places its own writer produces.

What it needed, in the order the obstacles appeared:

1. **Python packages.** Its stated requirement is an interpreter and a
   framework generation older than anything available here. Installed
   instead: the current versions of the three packages it imports. Its two
   weight files both load into the architecture its own module builds, and a
   forward pass returns a probability per residue for each. Nothing was
   changed to make that happen.
2. **The secondary-structure program.** The script invokes it with the option
   letters of the generation the authors used, and the one in the
   distribution archive is a later generation that takes its arguments
   differently and refuses a coordinate file without a header record. Both
   problems disappear on the version the authors name, so that version was
   built from its own source at its own tag. Two things were needed that the
   archive does not provide by default: the unit-test library that its
   configuration step requires, and relief from treating compiler warnings as
   errors, since a current compiler warns about code a much older one did
   not. Neither touches the program's logic. Worth recording: the source at
   the tag the authors name builds a binary that reports a slightly earlier
   version of itself.
3. **One configuration edit, which the authors instruct.** Their README says
   to set the path variables at the top of the prediction script. The
   secondary-structure path was set. Nothing else in their code was touched.
4. **Two shipped executables.** A compiled distance-map program and a Perl
   script, both in the repository. Both run here as they are.

Three things about it are worth writing down before it is used in anger.

**Its default model is the one that can run on new antigens.** The full model
reads two sequence profiles, which need a reference database and a clustered
database the environment cannot obtain. The simplified model reads a
substitution matrix and secondary structure, and that is the model
`rescore_design.md` already fixed for the measurement. The full model can
still be run on the method's own test sets, because the profiles for those
ship precomputed, which is what makes the reproduction check possible for
both.

**It moves the file it is given.** The function that prepares a user's
coordinate file renames that file rather than copying it. A wrapper must hand
it a copy, and never the only copy of anything.

**The versions it ran under are not the versions it was published under.**
The interpreter, the tensor library, the array library and the dataframe
library are all generations newer, and the secondary-structure program is the
authors' own version built with a newer compiler. Every one of those is a
reason the reproduction check exists, and the check is where that question
gets settled rather than argued.

## EquiPPIS

**Installed, and run on the example set it ships, and it cannot featurise our
antigens.** The distinction is the whole finding.

The install worked, with one dependency puzzle. Its graph library has a
compiled component built against particular tensor-library versions, and the
newest tensor library is not among them, so the library refuses to load. The
versions it was built for are on the index, and with one of those the library
loads and builds a graph. Two more dependencies had to be pinned rather than
taken latest: the data-pipeline package, because the graph library imports a
module later versions removed, and the packaging package, because the graph
library imports an attribute later versions removed. All four are version
choices, not code changes.

With that environment the method ran on every target in the preprocessing
directory it ships, and wrote one probability per residue for each, matching
the length of each shipped sequence exactly. One thing had to be arranged to
get there: the shipped checkpoint was saved on a graphics device, and the line
that loads it names no mapping, so on a machine without one the load fails
even though the next line of the same script asks for the processor. Giving
the load a mapping in the calling process, without editing the distributed
file, was enough; nothing else blocked.

**But the preprocessing cannot be run on a new antigen here.** The
instructions in the repository name two inputs per chain that must be built
before the method sees anything: a profile from a reference database served
over a protocol this environment cannot use, and an embedding whose weights
come from hosts the network policy refuses. Those are exactly the two things
`rescore_design.md` named when it wrote the rule that may drop this method,
and the survey finds them as that rule anticipated. The shipped example set
is unaffected, because its features ship with it, so the reproduction check
remains possible even if the method itself cannot be applied to our antigens.

The decision the rule calls for is therefore available and its ground is
installability alone: **the preprocessing is not installable here, so the
method cannot be applied to our antigens, and the reason is a database served
over an unusable protocol and weights behind a refused host.** No number from
this method or any other has been read.

## ScanNet

**Not installable here as shipped.** This is the serious finding, because it
is the subject whose training target matches our labels.

Its pinned stack is an interpreter and a first-generation framework. The
framework's first generation publishes no built package for any interpreter
available here, and no source package at all, so it cannot be installed on
any interpreter this environment can obtain. That was checked against the
index itself rather than from memory.

The next thing to try is the newest framework generation whose companion
library still provides the internal module the code imports, and that
combination does install. Every module of the repository then imports
without error, including its network definitions. The failure is one step
further in, when the network is rebuilt from the shipped description so that
the weights can be loaded into it, and it is a failure of the numerical code
rather than of packaging:

> `network/embeddings.py:463`, in a custom normalisation layer:
> `TypeError: list indices must be integers or slices, not ListWrapper`

That one is shallow: the layer deletes an axis from a list using an attribute
the older companion library kept as an integer and the newer one keeps as a
tracked list. Coercing it in the calling process, to see how deep the
incompatibility goes and without editing the repository, moves the failure
to a second and deeper one:

> `network/embeddings.py:417`, in the masked-moments helper:
> `TypeError: name_scope_v2.__init__() takes 2 positional arguments but 4
> were given`

That is the three-argument naming call of the first-generation framework,
which the second generation removed. It is inside the computation of the
masked mean and variance, not in a wrapper. Two independent failures were
found before the search was stopped, and there is no reason to believe they
are the last.

So the honest statement is that running this method as its authors published
it needs the first-generation framework, which cannot be installed here, and
that making it run on what can be installed means rewriting parts of its
numerical code. `rescore_design.md` says our own implementation of a step of
a method is never reported as that method, and a rewrite of its normalisation
is a step of the method.

**Two routes remain, and both are the user's to choose.**

- **The authors' own container image**, which their README names. The daemon
  starts here; the pull was refused by this session's permission layer. If
  that is allowed, this is the faithful route: the authors' interpreter, the
  authors' framework, the authors' weights, nothing of ours in the
  numerical path.
- **A compatibility port**, kept to the smallest set of changes that let the
  shipped weights load and run, with every change recorded line by line. The
  argument for it is that the reproduction check already in the design is
  exactly the instrument that would decide whether such a port preserves the
  method: a port that reproduces the authors' published figure within the
  tolerance already fixed is doing what the method does, and one that does
  not is discarded. The argument against it is that the design forbids
  reporting our implementation of a step as the method, and a reader cannot
  be asked to accept a port on our word.

The first route is preferable on every ground except that it needs
permission. Neither was taken.

## What this leaves

One of the three primary subjects can be applied to the antigens today, and
it is one of the two whose training target does not match our labels. That is
a weaker position than the amended design assumed, and it is stated here
rather than discovered later:

- **GraphPPIS**: runnable on the antigens, in the model the design fixed.
- **EquiPPIS**: not runnable on the antigens; the drop rule's condition is
  met, on installability alone, before any number was read.
- **ScanNet**: not runnable as shipped; it needs either the container image,
  which needs permission, or a port, which needs a decision.

`rescore_design.md` is not edited for this. Its one permitted edit is spent,
it already carries the rule that governs EquiPPIS, and what to do about
ScanNet is a decision about what counts as running the method rather than a
change to the analysis. The reproduction check stands as written for whatever
subjects survive.

## What was not done

No method was run on the bound-free pairs. No reproduction figure was read
from any paper or computed from any run. No weights or data were fetched from
any host the policy refuses, and no refused host was retried or substituted.
No file in any of the three repositories was edited except the one path
variable their own README instructs, and the two diagnostic coercions above
were made in the calling process and are recorded as diagnostics rather than
as a build. The container image was not pulled.

## 실행 불가, as a status

`실행 불가` here says one thing: **the method cannot be run in this
environment as its authors published it, and nothing of ours was substituted
for it.** It is a statement about an installation in one environment. It is
not a statement about the method, its correctness or its standing, and it is
not a statement that the method cannot be run elsewhere: one of the two
carries a container image its authors publish, which this session was not
permitted to pull.

| Method | Status | On what ground |
|---|---|---|
| GraphPPIS | runnable, and run | installed from the package index, one external program built from source, and it scored every chain handed to it |
| EquiPPIS | 실행 불가 on our antigens, runnable on the example set it ships | its preprocessing needs a sequence database served over a protocol this environment cannot use and an embedding release behind a refused host |
| ScanNet | 실행 불가 | three grounds, below: the pinned stack cannot be obtained, the compatibility port breaks inside the numerical code, and the design excludes the one thing that would make a port reportable |

### The pinned dependencies, as the repository ships them

Its own dependency file, quoted entire, and the interpreter its README names
beside it:

```
numpy==1.19.5
h5py==2.10.0
keras==2.2.5
tensorflow==1.14.0
biopython==1.78
numba==0.52.0
pandas==1.1.5
scipy==1.5.4
matplotlib==3.3.3
scikit-learn==0.24.2
pythreejs
ipywidgets==7.5.1
ipywebrtc==0.5.0

README: "ScanNet is implemented using Python 3.6.12"
```

What the index holds for the pinned framework, and what this environment has
to offer it:

```
tensorflow 1.14.0 at the package index
  files: 15, every one a built wheel
  interpreter tags: cp27, cp33, cp34, cp35, cp36, cp37
  source distribution: none

numpy 1.19.5 at the package index
  interpreter tags: cp36, cp37, cp38, cp39, pp36, and a source distribution

this environment: Python 3.13.18, and no other interpreter obtainable
```

So the pin is not unmet for want of trying. There is no file at the index
that any interpreter available here can install, and no source package to
build one from, so the framework generation the code is written against
cannot be put on this machine at all. The two reasons no older interpreter
can be had are in the first table of this document: the version manager
downloads its builds from a host the network policy refuses, and the
distribution's archive carries neither an interpreter old enough nor an
older TLS library to build one against. Of the pins, only the framework is
decisive; the rest would follow an interpreter if one existed.

### Where the compatibility port breaks

The stack that does install is the newest framework generation whose
companion library still provides the internal module the code imports. Every
module of the repository imports under it, including the network
definitions. The failures are one step further in, when the network is
rebuilt from the shipped description so the published weights can be loaded
into it:

```
network/embeddings.py:463, in a custom normalisation layer
  TypeError: list indices must be integers or slices, not ListWrapper

network/embeddings.py:417, in the masked-moments helper
  TypeError: name_scope_v2.__init__() takes 2 positional arguments but 4
  were given
```

Both sit in the numerical path and not in a wrapper around it: the first in
a normalisation layer, the second inside the computation of the masked mean
and variance. The first was reached by loading the shipped description, the
second by coercing the first in the calling process to see how deep the
incompatibility goes, without editing the repository. The search stopped at
two, and two is not a count of the incompatibilities; it is where looking
stopped, with no reason to believe they are the last.

### Why a port is not simply made

The design's exclusion list carries this, and it is what a port would have
to answer:

> **Our own implementation of a step of any method.** It is not a substitute
> for the method, and no figure from it is ever reported as a figure from the
> tool.

What that forbids is not the act of editing. It is the thing the edit would
be for: a rewritten normalisation layer is our implementation of a step of
the method, so a figure produced through it is not a figure from the method,
and reporting it as one is the one use a port would have here. The section
above sets out the argument on both sides and leaves the choice where it
belongs; this status records only the position as it stands, which is that no
port exists, nothing was edited, and no reproduction check was run on this
method, there being nothing installed to run one on.

### What this status does not decide

- **The container image.** The daemon starts here and the pull was refused by
  this session's permission layer rather than by the network. That is a
  decision for the user and it is not made in this document.
- **A port.** Not begun, not planned here, and not costed. The two coercions
  above were made in the calling process and are diagnostics, not a build.
- **Anything by another route.** No mirror, proxy or substitute host was
  tried for any refused host, and no refusal was retried.
