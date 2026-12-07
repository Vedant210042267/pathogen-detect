"""Turning per-taxon read evidence into a presence call.

Counting reads is not enough.  In a metagenomic sample a handful of
reads will align convincingly to almost any reference, because the
background contains relatives of everything, conserved domains, and
contamination from library preparation.  The characteristic signature of
such a false positive is that its reads pile into one or two short spots
of the genome: the conserved region that attracted them.

A genuine infection looks different.  Its reads are scattered over the
whole genome, because the sample contained the whole genome.  So the
call is based on three quantities:

*Depth* - how many reads were uniquely assigned.  Sets a floor below
which nothing is claimed at all.

*Breadth* - what fraction of the genome is covered.  Distinguishes a
genome that is present from a conserved fragment that is not.

*Spread* - whether the covered positions are scattered over the genome
or stacked in one place.  A fixed breadth threshold cannot test this,
because the breadth a real genome produces depends on how many reads
there are: twenty reads of a true positive cover only a little of the
genome, and demanding more would reject them.

What can be tested is breadth against the breadth those same reads
*ought* to have produced.  Reads falling at independent random positions
cover a predictable fraction of the genome, rising with depth as
`1 - exp(-depth)`; this is the standard Lander-Waterman expectation.
Reads stacked on one conserved region fall far short of it.  The ratio
of observed to expected breadth is therefore a scale-free measure of
clustering, usable at any abundance, and it is this ratio rather than
breadth itself that the rule tests.

A taxon is called present when depth, spread and evenness all clear
their thresholds.  The quantities are reported alongside the call, so a
borderline sample can be inspected rather than merely believed.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, asdict

from assign import AssignmentCounts
from panel import PANEL, read_fasta, taxon_by_key


@dataclass
class DetectionRule:
    """Thresholds for calling a taxon present."""

    min_unique_reads: int = 10
    min_breadth: float = 0.005  # fraction of the genome covered
    min_windows: int = 3  # distinct 500 bp windows containing a read
    min_evenness: float = 0.30  # observed breadth / Lander-Waterman expectation
    window_size: int = 500


@dataclass
class Call:
    taxon: str
    name: str
    present: bool
    unique_reads: int
    ambiguous_reads: int
    breadth: float
    expected_breadth: float
    evenness: float
    windows: int
    mean_depth: float
    mean_identity: float
    reads_per_million: float
    reason: str

    def as_dict(self) -> dict:
        return asdict(self)


def _covered_bases(intervals: list[tuple[int, int]], length: int) -> int:
    """Total genome positions covered by at least one interval."""
    if not intervals:
        return 0
    merged_total = 0
    current_start, current_end = None, None
    for start, end in sorted(intervals):
        start = max(0, start)
        end = min(length, end)
        if end <= start:
            continue
        if current_start is None:
            current_start, current_end = start, end
        elif start <= current_end:
            current_end = max(current_end, end)
        else:
            merged_total += current_end - current_start
            current_start, current_end = start, end
    if current_start is not None:
        merged_total += current_end - current_start
    return merged_total


def evaluate_taxon(
    taxon_key: str,
    counts: AssignmentCounts,
    genome_lengths: dict[str, int],
    total_reads: int,
    rule: DetectionRule,
) -> Call:
    taxon = taxon_by_key(taxon_key)
    length = sum(genome_lengths.get(a, 0) for a in taxon.accessions)

    covered = 0
    windows: set[tuple[str, int]] = set()
    aligned_bases = 0
    for accession, intervals in counts.positions.items():
        acc_len = genome_lengths.get(accession, 0)
        covered += _covered_bases(intervals, acc_len)
        for start, end in intervals:
            aligned_bases += max(0, min(end, acc_len) - max(0, start))
            windows.add((accession, start // rule.window_size))

    breadth = covered / length if length else 0.0
    mean_depth = aligned_bases / length if length else 0.0
    mean_identity = (
        sum(counts.identities) / len(counts.identities) if counts.identities else 0.0
    )
    rpm = (counts.unique * 1e6 / total_reads) if total_reads else 0.0

    # Breadth these reads would have produced had they landed at random.
    expected_breadth = 1.0 - math.exp(-mean_depth) if mean_depth > 0 else 0.0
    evenness = breadth / expected_breadth if expected_breadth > 0 else 0.0

    failures = []
    if counts.unique < rule.min_unique_reads:
        failures.append(f"only {counts.unique} unique reads")
    if breadth < rule.min_breadth:
        failures.append(f"breadth {breadth:.4f}")
    if len(windows) < rule.min_windows:
        failures.append(f"reads in {len(windows)} window(s)")
    if evenness < rule.min_evenness:
        failures.append(f"clustered (evenness {evenness:.2f})")

    return Call(
        taxon=taxon_key,
        name=taxon.name,
        present=not failures,
        unique_reads=counts.unique,
        ambiguous_reads=counts.ambiguous,
        breadth=breadth,
        expected_breadth=expected_breadth,
        evenness=evenness,
        windows=len(windows),
        mean_depth=mean_depth,
        mean_identity=mean_identity,
        reads_per_million=rpm,
        reason="passed" if not failures else "; ".join(failures),
    )


def detect(
    counts: dict[str, AssignmentCounts],
    panel_fasta: str,
    total_reads: int,
    rule: DetectionRule | None = None,
) -> list[Call]:
    """Produce a call for every taxon in the panel."""
    rule = rule or DetectionRule()
    genome_lengths = {k: len(v) for k, v in read_fasta(panel_fasta).items()}
    calls = [
        evaluate_taxon(t.key, counts[t.key], genome_lengths, total_reads, rule)
        for t in PANEL
    ]
    calls.sort(key=lambda c: (not c.present, -c.unique_reads))
    return calls


def format_calls(calls: list[Call], show_all: bool = False) -> str:
    header = (
        f"{'taxon':<12} {'call':<8} {'uniq':>6} {'ambig':>6} "
        f"{'breadth':>8} {'even':>6} {'wins':>5} {'depth':>7} "
        f"{'ident':>6}  reason"
    )
    rows = [header, "-" * len(header)]
    for c in calls:
        if not show_all and not c.present and c.unique_reads == 0:
            continue
        rows.append(
            f"{c.taxon:<12} {'PRESENT' if c.present else 'absent':<8} "
            f"{c.unique_reads:>6} {c.ambiguous_reads:>6} "
            f"{c.breadth:>8.4f} {c.evenness:>6.2f} {c.windows:>5} "
            f"{c.mean_depth:>7.2f} {c.mean_identity:>6.3f}  {c.reason}"
        )
    if len(rows) == 2:
        rows.append("(no taxon had any accepted read)")
    return "\n".join(rows)
