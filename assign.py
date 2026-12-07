"""Deciding which taxon, if any, a read came from.

A raw alignment is not evidence.  Three things have to be established
before a read may be counted towards a pathogen:

1. *The alignment is good enough.*  Measured by how much of the read
   aligned and at what identity, rather than by the mapper's own quality
   score, which conflates alignment quality with uniqueness and is
   therefore useless on a panel full of close relatives.

2. *The read is not uninformative.*  Low-complexity sequence (poly-A,
   short tandem repeats) aligns to almost anything.  Such reads are
   rejected on sight by a sequence-entropy test.

3. *The read belongs to one taxon.*  Every alignment of the read is
   compared.  If the best alignments all point at one taxon the read is
   assigned to it.  If they point at several relatives the read is
   genuinely ambiguous, and the taxon it is "really" from cannot be
   recovered from this read alone; it is recorded against the family
   instead of being given to an arbitrary winner.  If the tie spans
   unrelated families the read is discarded as untrustworthy.

The separation of unique from ambiguous evidence is what the detection
rule later relies on, so the two counts are always kept apart.
"""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass, field

import pysam

from panel import PANEL, accession_to_taxon

# CIGAR operation codes used by pysam.
CIGAR_MATCH, CIGAR_INS, CIGAR_DEL = 0, 1, 2
CIGAR_SOFT, CIGAR_HARD = 4, 5
CIGAR_EQUAL, CIGAR_DIFF = 7, 8


@dataclass
class Thresholds:
    """Everything tunable about read acceptance, in one place."""

    min_identity: float = 0.90  # fraction of aligned bases matching
    min_query_fraction: float = 0.60  # fraction of the read aligned
    min_aligned_length: int = 50  # absolute aligned bases
    min_entropy: float = 1.4  # bits per base over 3-mers
    score_margin: int = 10  # alignment-score gap for "clear winner"


@dataclass
class Hit:
    """One accepted alignment of one read."""

    accession: str
    score: int
    identity: float
    query_fraction: float
    ref_start: int
    ref_end: int


@dataclass
class AssignmentCounts:
    """Evidence gathered for one taxon."""

    unique: int = 0  # reads assigned to this taxon alone
    ambiguous: int = 0  # reads tied with a relative in the same family
    positions: dict[str, list[tuple[int, int]]] = field(default_factory=dict)
    identities: list[float] = field(default_factory=list)

    def add_interval(self, accession: str, start: int, end: int) -> None:
        self.positions.setdefault(accession, []).append((start, end))


# ------------------------------------------------------------- read tests


def sequence_entropy(seq: str, k: int = 3) -> float:
    """Shannon entropy per base of the read's k-mer composition.

    Random sequence approaches 2 bits per base; poly-A is 0.  Real
    biological sequence sits above about 1.6, so a threshold of 1.4
    removes obvious junk without touching genuine reads.
    """
    if len(seq) <= k:
        return 0.0
    counts: dict[str, int] = defaultdict(int)
    total = 0
    for i in range(len(seq) - k + 1):
        kmer = seq[i : i + k]
        if "N" in kmer:
            continue
        counts[kmer] += 1
        total += 1
    if total == 0:
        return 0.0
    entropy = -sum((c / total) * math.log2(c / total) for c in counts.values())
    return entropy / k


def alignment_stats(aln: pysam.AlignedSegment) -> tuple[int, int, float]:
    """Return (aligned query bases, alignment span, identity).

    Identity is computed from the edit distance tag against the number of
    aligned columns, so mismatches *and* gap bases both count against
    it.  Soft- and hard-clipped bases are excluded from the alignment but
    do reduce the query fraction, which is reported separately.
    """
    aligned_query = 0
    columns = 0
    for op, length in aln.cigartuples or []:
        if op in (CIGAR_MATCH, CIGAR_EQUAL, CIGAR_DIFF):
            aligned_query += length
            columns += length
        elif op == CIGAR_INS:
            aligned_query += length
            columns += length
        elif op == CIGAR_DEL:
            columns += length
    if columns == 0:
        return 0, 0, 0.0
    nm = aln.get_tag("NM") if aln.has_tag("NM") else 0
    identity = max(0.0, 1.0 - nm / columns)
    return aligned_query, columns, identity


def read_length(aln: pysam.AlignedSegment) -> int:
    """Full read length including clipped bases.

    `infer_read_length` accounts for hard clips, which matter because
    secondary alignments from bwa are hard-clipped by default.
    """
    return aln.infer_read_length() or aln.query_length or 0


# ------------------------------------------------------------- assignment


def accept(
    aln: pysam.AlignedSegment, thresholds: Thresholds, entropy_cache: dict
) -> Hit | None:
    """Apply the per-alignment filters, returning a Hit or None."""
    if aln.is_unmapped:
        return None
    aligned_query, columns, identity = alignment_stats(aln)
    if aligned_query < thresholds.min_aligned_length:
        return None
    if identity < thresholds.min_identity:
        return None
    total = read_length(aln)
    if total <= 0:
        return None
    query_fraction = aligned_query / total
    if query_fraction < thresholds.min_query_fraction:
        return None

    # Entropy is a property of the read, so compute it once per read.
    name = aln.query_name
    if name not in entropy_cache:
        seq = aln.query_sequence
        entropy_cache[name] = sequence_entropy(seq) if seq else 0.0
    if entropy_cache[name] < thresholds.min_entropy:
        return None

    score = aln.get_tag("AS") if aln.has_tag("AS") else aligned_query
    return Hit(
        accession=aln.reference_name,
        score=int(score),
        identity=identity,
        query_fraction=query_fraction,
        ref_start=aln.reference_start,
        ref_end=aln.reference_end or aln.reference_start + columns,
    )


def assign_read(hits: list[Hit], thresholds: Thresholds):
    """Resolve one read's hits to (taxon_key, status).

    Status is "unique" when the winning alignments belong to a single
    taxon, "ambiguous" when they tie across a family, and the read is
    dropped (None) when the tie crosses families.
    """
    if not hits:
        return None
    acc2tax = accession_to_taxon()
    best = max(h.score for h in hits)
    # Alignments close to the best score are treated as indistinguishable.
    contenders = [h for h in hits if h.score >= best - thresholds.score_margin]
    taxa = {acc2tax[h.accession].key for h in contenders if h.accession in acc2tax}
    if not taxa:
        return None
    if len(taxa) == 1:
        return next(iter(taxa)), "unique"
    families = {acc2tax[h.accession].family for h in contenders
                if h.accession in acc2tax}
    if len(families) == 1:
        # Ambiguous but informative: report against the family's members.
        return tuple(sorted(taxa)), "ambiguous"
    return None


def assign_bam(
    bam_path: str, thresholds: Thresholds | None = None
) -> tuple[dict[str, AssignmentCounts], dict[str, int]]:
    """Walk a BAM read by read and gather per-taxon evidence.

    Returns the per-taxon counts and a tally of how reads were resolved,
    which is useful for diagnosing an unexpected result.
    """
    thresholds = thresholds or Thresholds()
    counts: dict[str, AssignmentCounts] = {t.key: AssignmentCounts() for t in PANEL}
    stats = defaultdict(int)
    acc2tax = accession_to_taxon()

    # Alignments of one read are not adjacent in a coordinate-sorted BAM,
    # so group by read name.  Only mapped reads survive in the file, and
    # a swab yields few of those, so holding them in memory is safe.
    by_read: dict[str, list[Hit]] = defaultdict(list)
    entropy_cache: dict[str, float] = {}
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for aln in bam.fetch(until_eof=True):
            stats["alignments"] += 1
            hit = accept(aln, thresholds, entropy_cache)
            if hit is None:
                stats["alignments_rejected"] += 1
                continue
            by_read[aln.query_name].append(hit)

    for name, hits in by_read.items():
        stats["reads_with_hits"] += 1
        result = assign_read(hits, thresholds)
        if result is None:
            stats["reads_dropped_cross_family"] += 1
            continue
        taxa, status = result
        best = max(h.score for h in hits)
        winners = [h for h in hits if h.score >= best - thresholds.score_margin]
        if status == "unique":
            stats["reads_unique"] += 1
            counts[taxa].unique += 1
            for h in winners:
                if acc2tax.get(h.accession) and acc2tax[h.accession].key == taxa:
                    counts[taxa].add_interval(h.accession, h.ref_start, h.ref_end)
                    counts[taxa].identities.append(h.identity)
                    break
        else:
            stats["reads_ambiguous"] += 1
            for key in taxa:
                counts[key].ambiguous += 1

    return counts, dict(stats)
