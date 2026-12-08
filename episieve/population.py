# Copyright (c) 2026 Kwangkook Lee. Released under the MIT License.
"""Projected population coverage of an epitope set.

The fraction of the allele panel an epitope binds is not the fraction of
people who can respond to it. HLA alleles differ in frequency by more than an
order of magnitude between populations, individuals carry two alleles per
locus, and the loci combine. A set of epitopes that covers eight of
twenty-seven reference alleles may reach most of one population and a minority
of another.

This module implements the estimator of Bui et al. (2006), which is the method
behind the IEDB population coverage tool, from the published equations:

1. For each locus, allele genotypic frequencies G(m) are normalised. If they
   sum to less than one an unidentified allele carrying the residual is added;
   if to more than one they are scaled down proportionately.
2. H(m) counts the epitopes restricted to allele m.
3. Each diploid combination (m_i, m_j) has phenotypic frequency
   G(m_i) x G(m_j) and hit count H(m_i) + H(m_j), or H(m_i) when i = j,
   because a homozygote presents one allele's epitopes, not twice as many.
4. F(h) sums the phenotypic frequencies of the combinations giving h hits.
5. Loci are combined by convolving their F(h) distributions, which assumes
   linkage equilibrium between loci.
6. Coverage C is the probability of at least one hit, 1 - P(0).
7. PC90 is the number of epitope/HLA combinations that 90 % of the population
   reach, by linear interpolation of the cumulative distribution.

One detail is corrected rather than copied. Equation 6 of the paper is printed
with the convolution indices starting at one, which would require every locus
to contribute a hit and would make the distributions sum to less than one.
Taken as written it contradicts equation 7, which defines coverage as at least
one hit overall. The convolution is therefore taken from zero, and the
implementation is checked against the worked example the paper gives in
prose: with HLA-A1 at a genotypic frequency of 0.1518 and HLA-B8 at 0.0941,
individual coverages of 28.06 % and 17.93 % and a combined coverage of about
41 %, which this code reproduces to the rounding of the published figures.

No allele frequency table is bundled. The frequencies the method needs are
population genetics data with their own provenance, sample sizes and
resolution, and the source the original tool used, the NCBI dbMHC database,
has been retired; its successor, the Allele Frequency Net Database, is a
curated resource to be cited and exported from rather than guessed at. A
table is therefore supplied by the user, and a run without one reports allele
counts only and says so. Inventing frequencies to make the number appear would
be worse than not reporting it.

References
----------
Bui, H.H. et al. (2006) Predicting population coverage of T-cell epitope-based
    diagnostics and vaccines. BMC Bioinformatics 7, 153.
Gonzalez-Galarza, F.F. et al. (2020) Allele frequency net database (AFND) 2020
    update. Nucleic Acids Res. 48, D783-D788.
"""

from __future__ import annotations

import csv
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

# An allele name carries its locus before the star: HLA-A*02:01 is locus A,
# HLA-DRB1*01:01 is locus DRB1. Class II alpha/beta pairs are written with a
# slash and are keyed on the beta chain's locus, which is where the
# polymorphism that matters sits.
_ALLELE = re.compile(r"^(?:HLA-)?([A-Z0-9]+)\*?")

UNIDENTIFIED = "unidentified"

# Coverage is reported at this level as well as in full, because it is the
# figure the method's own name refers to.
PC_LEVEL = 0.90


class CoverageUnavailable(RuntimeError):
    """Coverage needs allele frequencies, and none were supplied."""


def locus_of(allele: str) -> str:
    """The locus an allele name belongs to.

    A class II heterodimer named as a pair is assigned to its beta locus;
    DPA1*01:03/DPB1*02:01 is a DPB1 entry, because treating the two chains as
    independent loci would double-count the same molecule.
    """
    name = allele.strip()
    if "/" in name:
        name = name.split("/")[-1]
    m = _ALLELE.match(name.upper())
    return m.group(1) if m else name.upper()


@dataclass
class AlleleFrequencies:
    """Genotypic allele frequencies for one population."""

    population: str
    frequencies: Dict[str, float] = field(default_factory=dict)

    def by_locus(self) -> Dict[str, Dict[str, float]]:
        out: Dict[str, Dict[str, float]] = defaultdict(dict)
        for allele, freq in self.frequencies.items():
            out[locus_of(allele)][allele] = freq
        return dict(out)

    def summary(self) -> str:
        loci = sorted(self.by_locus())
        return (f"{self.population}: {len(self.frequencies)} allele(s) across "
                f"{len(loci)} locus/loci ({', '.join(loci)})")


def read_frequencies(path: Path) -> List[AlleleFrequencies]:
    """Read a frequency table.

    Tab- or comma-separated, with a header naming at least an allele column
    and a frequency column; a population column splits the file into several
    populations. Column names are matched case-insensitively against
    'allele', 'frequency' (or 'freq'), and 'population' (or 'pop').
    """
    text = Path(path).read_text()
    delim = "\t" if "\t" in text.splitlines()[0] else ","
    rows = list(csv.DictReader(text.splitlines(), delimiter=delim))
    if not rows:
        raise CoverageUnavailable(f"{path}: no rows")
    keys = {k.strip().lower(): k for k in rows[0] if k}

    def pick(*names: str) -> Optional[str]:
        for n in names:
            if n in keys:
                return keys[n]
        return None

    a_col = pick("allele", "hla", "name")
    f_col = pick("frequency", "freq", "genotypic_frequency")
    p_col = pick("population", "pop", "ethnicity")
    if a_col is None or f_col is None:
        raise CoverageUnavailable(
            f"{path}: needs an allele column and a frequency column; "
            f"found {sorted(keys)}")

    groups: Dict[str, Dict[str, float]] = defaultdict(dict)
    for row in rows:
        allele = (row.get(a_col) or "").strip()
        if not allele:
            continue
        try:
            freq = float((row.get(f_col) or "").strip())
        except ValueError:
            continue
        pop = (row.get(p_col) or "all").strip() if p_col else "all"
        # A table given in percent is detected and converted once, per
        # population, rather than per row, so a mixed file cannot be half
        # converted.
        groups[pop][allele] = freq
    out = []
    for pop, freqs in groups.items():
        total = sum(freqs.values())
        if total > 1.5:
            freqs = {k: v / 100.0 for k, v in freqs.items()}
        out.append(AlleleFrequencies(population=pop, frequencies=freqs))
    return out


# --- the estimator --------------------------------------------------------

def _normalise(freqs: Dict[str, float]) -> Dict[str, float]:
    """Equation 1 of the paper: complete the locus or scale it down."""
    clean = {k: max(0.0, float(v)) for k, v in freqs.items()}
    total = sum(clean.values())
    if total <= 0:
        return {}
    if total > 1.0:
        return {k: v / total for k, v in clean.items()}
    if total < 1.0:
        clean[UNIDENTIFIED] = 1.0 - total
    return clean


def _locus_distribution(freqs: Dict[str, float],
                        hits: Dict[str, int]) -> np.ndarray:
    """F(h) for one locus: equations 3 to 5."""
    alleles = sorted(freqs)
    g = np.array([freqs[a] for a in alleles], dtype=float)
    h = np.array([int(hits.get(a, 0)) for a in alleles], dtype=int)
    n = len(alleles)
    pair_hits = h[:, None] + h[None, :]
    np.fill_diagonal(pair_hits, h)            # equation 4
    pair_freq = np.outer(g, g)                # equation 3
    size = int(pair_hits.max()) + 1 if n else 1
    dist = np.zeros(size, dtype=float)
    np.add.at(dist, pair_hits.ravel(), pair_freq.ravel())
    return dist


def _convolve(dists: Sequence[np.ndarray]) -> np.ndarray:
    """Equation 6, taken from zero so the result is a distribution."""
    out = np.array([1.0])
    for d in dists:
        out = np.convolve(out, d)
    return out


@dataclass
class Coverage:
    """Projected coverage of one epitope set in one population."""

    population: str
    coverage: float
    average_hits: float
    pc90: float
    distribution: np.ndarray = field(default_factory=lambda: np.zeros(1))
    loci: Tuple[str, ...] = ()
    n_epitopes: int = 0
    n_alleles_used: int = 0
    n_alleles_unknown: Tuple[str, ...] = ()

    @property
    def cumulative(self) -> np.ndarray:
        """Y(n): the fraction reaching at least n hits, equation 8."""
        return np.cumsum(self.distribution[::-1])[::-1]

    def summary(self) -> str:
        miss = ""
        if self.n_alleles_unknown:
            shown = ", ".join(self.n_alleles_unknown[:4])
            more = (f" and {len(self.n_alleles_unknown) - 4} more"
                    if len(self.n_alleles_unknown) > 4 else "")
            miss = (f"; {len(self.n_alleles_unknown)} bound allele(s) absent "
                    f"from the frequency table and therefore contributing "
                    f"nothing ({shown}{more})")
        return (f"{self.population}: {self.coverage:.1%} of individuals "
                f"projected to respond to at least one of {self.n_epitopes} "
                f"epitope(s) across {'/'.join(self.loci)}; "
                f"{self.average_hits:.2f} epitope/HLA combination(s) on "
                f"average, PC90 {self.pc90:.2f}{miss}")


def coverage(hits: Dict[str, Iterable[int]], freqs: AlleleFrequencies, *,
             loci: Optional[Sequence[str]] = None) -> Coverage:
    """Projected coverage of an epitope set.

    ``hits`` maps an allele name to the epitopes it binds (any iterable; only
    the count is used, as in the paper). ``loci`` restricts the calculation,
    which is how the paper's class I / class II separation is obtained.
    """
    counts = {a: len(set(v)) for a, v in hits.items()}
    n_epitopes = len({e for v in hits.values() for e in v})
    table = freqs.by_locus()
    wanted = [locus for locus in sorted(table)
              if loci is None or locus in set(loci)]
    if not wanted:
        raise CoverageUnavailable(
            f"{freqs.population}: no locus of the frequency table matches "
            f"{sorted(set(loci or []))}")

    dists: List[np.ndarray] = []
    used = 0
    for locus in wanted:
        normalised = _normalise(table[locus])
        locus_hits = {a: c for a, c in counts.items()
                      if locus_of(a) == locus and a in normalised}
        used += len(locus_hits)
        dists.append(_locus_distribution(normalised, locus_hits))

    dist = _convolve(dists)
    total = float(dist.sum())
    if total > 0:
        dist = dist / total
    cov = float(dist[1:].sum()) if len(dist) > 1 else 0.0
    avg = float(sum(n * p for n, p in enumerate(dist)))

    # Equation 9, with the paper's own consequence kept: when coverage is
    # below the level asked for, PC90 is less than one rather than undefined.
    cum = np.cumsum(dist[::-1])[::-1]
    pc = 0.0
    for n in range(len(cum) - 1):
        if cum[n] >= PC_LEVEL > cum[n + 1]:
            denom = cum[n] - cum[n + 1]
            pc = n + ((cum[n] - PC_LEVEL) / denom if denom else 0.0)
            break
    else:
        pc = float(len(cum) - 1) if len(cum) and cum[-1] >= PC_LEVEL else pc

    known = {a for locus in wanted for a in _normalise(table[locus])}
    unknown = tuple(sorted(a for a, c in counts.items()
                           if c and a not in known
                           and (loci is None or locus_of(a) in set(wanted))))
    return Coverage(population=freqs.population, coverage=cov,
                    average_hits=avg, pc90=pc, distribution=dist,
                    loci=tuple(wanted), n_epitopes=n_epitopes,
                    n_alleles_used=used, n_alleles_unknown=unknown)


def hits_from_run(run, *, mhc_class: Optional[str] = None
                  ) -> Dict[str, List[int]]:
    """Map each allele to the candidate epitopes it is predicted to bind.

    The unit is the candidate the pipeline reports, not the nine-mer the
    predictor scored: a 15-residue candidate containing a binder for an allele
    is one epitope covering that allele, and counting its internal registers
    separately would inflate the hit count without adding a target. A binding
    counts when it lies inside the candidate's span.
    """
    out: Dict[str, List[int]] = defaultdict(list)
    if not (run.tcell and run.tcell.available):
        return {}
    spans = [(e.start, e.end) for e in run.epitopes]
    for b in run.tcell.bindings:
        if mhc_class and b.mhc_class != mhc_class:
            continue
        for k, (lo, hi) in enumerate(spans):
            if b.start >= lo and b.end <= hi and k not in out[b.allele]:
                out[b.allele].append(k)
    return {a: v for a, v in out.items() if v}


@dataclass
class CoverageReport:
    """Coverage across several populations, with the spread between them."""

    results: List[Coverage] = field(default_factory=list)
    note: str = ""

    @property
    def mean(self) -> float:
        return (float(np.mean([r.coverage for r in self.results]))
                if self.results else float("nan"))

    @property
    def worst(self) -> Optional[Coverage]:
        return min(self.results, key=lambda r: r.coverage) if self.results else None

    def summary(self) -> str:
        if not self.results:
            return self.note or "no population coverage computed"
        lo = self.worst
        return (f"mean projected coverage {self.mean:.1%} over "
                f"{len(self.results)} population(s); lowest "
                f"{lo.coverage:.1%} in {lo.population}")

    def table(self) -> str:
        lines = [f"  {'population':28s} {'coverage':>9s} {'avg hits':>9s} "
                 f"{'PC90':>6s}"]
        for r in sorted(self.results, key=lambda r: -r.coverage):
            lines.append(f"  {r.population[:28]:28s} {r.coverage:9.1%} "
                         f"{r.average_hits:9.2f} {r.pc90:6.2f}")
        return "\n".join(lines)


def report(hits: Dict[str, Iterable[int]],
           populations: Sequence[AlleleFrequencies], *,
           loci: Optional[Sequence[str]] = None) -> CoverageReport:
    """Coverage in every supplied population.

    The spread between populations is the point of the calculation: a vaccine
    whose coverage is 95 % in one and 55 % in another is not a 75 % vaccine.
    """
    out: List[Coverage] = []
    notes: List[str] = []
    for pop in populations:
        try:
            out.append(coverage(hits, pop, loci=loci))
        except CoverageUnavailable as exc:
            notes.append(str(exc))
    return CoverageReport(results=out, note="; ".join(notes))
