"""Synthetic samples with a known answer.

To measure whether the detector is right we need samples whose true
contents we know.  Entirely synthetic data would be too easy: the hard
part of a real swab is the overwhelming background of host and bacterial
sequence, which no simulator reproduces convincingly.

So samples are built the other way round.  The background is a real
sequencing run from a nasopharyngeal swab, taken as given.  Into it we
spike a known number of reads drawn from chosen panel genomes.  The
truth is then exactly "these taxa, at these read counts", while the
background keeps whatever messy content it already had.

Two complications are simulated deliberately, because both are the
usual causes of wrong answers:

*Divergence.*  A patient's virus is never identical to the reference.
Each spiked taxon is drawn from a mutated copy of its genome, so reads
carry a realistic number of mismatches and the detector cannot rely on
perfect alignments.

*Low abundance.*  Spike counts span several orders of magnitude, down to
a handful of reads, because the interesting question is where detection
breaks down.
"""

from __future__ import annotations

import gzip
import json
import os
import random
from dataclasses import dataclass

from panel import read_fasta, taxon_by_key

BASES = "ACGT"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


@dataclass
class Spike:
    """A taxon planted in a sample, and how many reads of it."""

    taxon: str
    reads: int
    divergence: float = 0.0  # substitutions per base versus the reference


# --------------------------------------------------------------- mutation


def mutate(
    seq: str,
    divergence: float,
    rng: random.Random,
    indel_fraction: float = 0.02,
) -> str:
    """Return a diverged copy of a genome.

    `divergence` is the substitution rate, applied at that many distinct
    positions so the realised rate equals the requested one exactly.

    `indel_fraction` adds short insertions and deletions, as a fraction
    of the substitution count, so that alignments contain gaps and the
    identity calculation has to cope with them.  It is kept small and can
    be set to zero: indels shift every downstream position, so a caller
    that needs positions to correspond between the original and the copy
    must switch them off.
    """
    if divergence <= 0:
        return seq
    out = list(seq)
    n_sub = min(int(len(seq) * divergence), len(seq))
    for pos in rng.sample(range(len(seq)), n_sub):
        alt = [b for b in BASES if b != out[pos]]
        out[pos] = rng.choice(alt)
    for _ in range(max(0, int(n_sub * indel_fraction))):
        pos = rng.randrange(len(out))
        if rng.random() < 0.5:
            del out[pos : pos + rng.randint(1, 3)]
        else:
            out[pos:pos] = [rng.choice(BASES) for _ in range(rng.randint(1, 3))]
    return "".join(out)


# ------------------------------------------------------------------ reads


def simulate_reads(
    genome: str,
    n: int,
    read_len: int = 150,
    error_rate: float = 0.002,
    rng: random.Random | None = None,
    name_prefix: str = "sim",
) -> list[tuple[str, str, str]]:
    """Draw `n` reads at uniform random positions from `genome`.

    Reads come from either strand with equal probability.  Sequencing
    error is applied as independent substitutions, and the quality string
    reports the error probability actually used, so that a mapper reading
    the qualities is not misled.
    """
    rng = rng or random.Random()
    if len(genome) < read_len:
        raise ValueError("genome shorter than read length")
    good_q = chr(33 + 37)
    bad_q = chr(33 + 12)
    out: list[tuple[str, str, str]] = []
    for i in range(n):
        start = rng.randrange(0, len(genome) - read_len + 1)
        frag = genome[start : start + read_len]
        if rng.random() < 0.5:
            frag = revcomp(frag)
        bases = list(frag)
        quals = [good_q] * read_len
        for pos in range(read_len):
            if rng.random() < error_rate:
                alt = [b for b in BASES if b != bases[pos]]
                bases[pos] = rng.choice(alt)
                quals[pos] = bad_q
        out.append((f"{name_prefix}|{i}", "".join(bases), "".join(quals)))
    return out


def simulate_junk(
    n: int, read_len: int = 150, rng: random.Random | None = None
) -> list[tuple[str, str, str]]:
    """Low-complexity reads of the kind a real library really contains.

    Homopolymer runs, short tandem repeats and adapter-like sequence
    align to whatever happens to resemble them; coronavirus genomes end
    in a poly-A tract, so poly-A reads find a home there.  Such reads are
    evidence of nothing and the entropy filter exists to remove them.
    """
    rng = rng or random.Random()
    out = []
    motifs = ["A", "T", "AT", "GC", "AAT", "CAG", "TA", "GGC"]
    for i in range(n):
        motif = rng.choice(motifs)
        seq = (motif * (read_len // len(motif) + 1))[:read_len]
        # a little noise so the reads are not all identical
        bases = list(seq)
        for _ in range(rng.randint(0, 4)):
            bases[rng.randrange(read_len)] = rng.choice(BASES)
        out.append((f"junk|{i}", "".join(bases), chr(33 + 37) * read_len))
    return out


# ------------------------------------------------------------- background


def iter_fastq(path: str):
    """Yield (name, sequence, quality) from a FASTQ file."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        while True:
            header = fh.readline()
            if not header:
                return
            seq = fh.readline().strip()
            fh.readline()  # the '+' separator
            qual = fh.readline().strip()
            if not qual:
                return
            yield header[1:].strip().split()[0], seq, qual


def write_fastq(path: str, records) -> int:
    opener = gzip.open if path.endswith(".gz") else open
    n = 0
    with opener(path, "wt") as out:
        for name, seq, qual in records:
            out.write(f"@{name}\n{seq}\n+\n{qual}\n")
            n += 1
    return n


# ---------------------------------------------------------------- samples


def build_sample(
    out_fastq: str,
    panel_fasta: str,
    background_fastq: str,
    spikes: list[Spike],
    background_reads: int = 200_000,
    read_len: int = 150,
    error_rate: float = 0.002,
    seed: int = 0,
    decoys: list[Spike] | None = None,
    decoy_fasta: str | None = None,
    junk_reads: int = 0,
) -> dict:
    """Write one synthetic sample and return its truth record.

    Spiked reads are named `sim|<taxon>|<n>`, decoy reads `dec|...`,
    junk reads `junk|...` and background reads keep their original names
    prefixed with `bkg|`, so every alignment can be traced back to its
    origin without a separate lookup table.

    Only `spikes` enter the truth record.  Decoys and junk are present in
    the sample but no panel taxon is present on their account, so a
    detector that reports one is wrong.
    """
    # Building a sample means writing a few hundred thousand reads, which
    # dominates the run time.  The truth record is cached beside the
    # FASTQ so that re-running the benchmark rebuilds only what is new.
    cache = out_fastq + ".json"
    if os.path.exists(out_fastq) and os.path.exists(cache):
        with open(cache) as fh:
            return json.load(fh)

    rng = random.Random(seed)
    genomes = read_fasta(panel_fasta)

    records: list[tuple[str, str, str]] = []
    truth: dict[str, int] = {}
    for spike in spikes:
        taxon = taxon_by_key(spike.taxon)
        for acc in taxon.accessions:
            # Segmented genomes are spiked in proportion to segment length.
            total = sum(len(genomes[a]) for a in taxon.accessions)
            share = int(round(spike.reads * len(genomes[acc]) / total))
            if share == 0:
                continue
            source = mutate(genomes[acc], spike.divergence, rng)
            if len(source) < read_len:
                continue
            records.extend(
                simulate_reads(
                    source,
                    share,
                    read_len=read_len,
                    error_rate=error_rate,
                    rng=rng,
                    name_prefix=f"sim|{spike.taxon}|{acc}",
                )
            )
        truth[spike.taxon] = spike.reads

    planted_decoys: dict[str, int] = {}
    if decoys:
        if decoy_fasta is None:
            raise ValueError("decoy_fasta is required when decoys are given")
        decoy_genomes = read_fasta(decoy_fasta)
        for decoy in decoys:
            source = mutate(decoy_genomes[decoy.taxon], decoy.divergence, rng)
            records.extend(
                simulate_reads(
                    source,
                    decoy.reads,
                    read_len=read_len,
                    error_rate=error_rate,
                    rng=rng,
                    name_prefix=f"dec|{decoy.taxon}",
                )
            )
            planted_decoys[decoy.taxon] = decoy.reads

    if junk_reads:
        records.extend(simulate_junk(junk_reads, read_len=read_len, rng=rng))

    n_bkg = 0
    for name, seq, qual in iter_fastq(background_fastq):
        if n_bkg >= background_reads:
            break
        if len(seq) < 30:
            continue
        records.append((f"bkg|{name}", seq, qual))
        n_bkg += 1

    rng.shuffle(records)
    os.makedirs(os.path.dirname(out_fastq) or ".", exist_ok=True)
    written = write_fastq(out_fastq, records)
    info = {
        "fastq": out_fastq,
        "reads": written,
        "background_reads": n_bkg,
        "truth": truth,
        "decoys": planted_decoys,
        "junk_reads": junk_reads,
        "divergence": {s.taxon: s.divergence for s in spikes},
        "seed": seed,
    }
    with open(cache, "w") as fh:
        json.dump(info, fh)
    return info


def benchmark_suite(
    out_dir: str,
    panel_fasta: str,
    background_fastq: str,
    taxa: list[str],
    decoy_fasta: str,
    counts: tuple[int, ...] = (5, 20, 100, 500, 2500),
    divergence: float = 0.02,
    background_reads: int = 200_000,
    decoy_doses: tuple[int, ...] = (800, 5_000, 30_000),
    seed: int = 1,
) -> list[dict]:
    """The full set of synthetic samples.

    Four kinds of sample, each asking a different question.

    *Negative* - nothing spiked.  Anything reported is a false positive
    arising from the background alone.

    *Dilution* - one taxon at a known count, from 5 reads to 2,500.
    Gives the limit of detection directly.

    *Decoy* - reads from an off-panel relative of a panel member, and
    nothing else.  The panel member is absent, so reporting it is a
    false positive.  These are the samples that make the benchmark hard:
    a decoy's reads align to the conserved parts of its relative exactly
    as the real rhinovirus reads did, and only the evenness test can
    tell the difference.

    *Junk* - low-complexity reads, which align wherever the genome
    happens to contain a repeat.

    Divergent copies of two taxa are included as well, to check that a
    strain far from the reference is still found.
    """
    from panel import DECOYS

    os.makedirs(out_dir, exist_ok=True)
    manifest = []

    def add(name: str, **kwargs):
        manifest.append(
            build_sample(
                os.path.join(out_dir, name + ".fastq.gz"),
                panel_fasta,
                background_fastq,
                kwargs.pop("spikes", []),
                background_reads=background_reads,
                **kwargs,
            )
        )

    add("negative", seed=seed)
    add("junk", junk_reads=20_000, seed=seed + 1)

    for taxon in taxa:
        for n in counts:
            add(f"dil_{taxon}_{n}",
                spikes=[Spike(taxon, n, divergence)], seed=seed + n)

    # Decoys are spiked across a range of abundances.  A conserved region
    # only becomes a convincing false positive once enough reads pile on
    # to it, so a single faint dose would leave the rule untested: the
    # depth floor would reject the decoy before evenness was consulted.
    for decoy in DECOYS:
        for dose in decoy_doses:
            add(f"decoy_{decoy.resembles}_{decoy.accession}_{dose}",
                decoys=[Spike(decoy.accession, dose, 0.0)],
                decoy_fasta=decoy_fasta,
                seed=seed + 7)

    # A strain well away from the reference should still be detected.
    for taxon in ("sars2", "rsvA"):
        for div in (0.05, 0.10):
            add(f"diverged_{taxon}_{int(div * 100)}pc",
                spikes=[Spike(taxon, 500, div)], seed=seed + 3)

    return manifest


#: Retained under its original name for callers that only want the
#: dilution part of the suite.
def dilution_series(out_dir, panel_fasta, background_fastq, taxa,
                    counts=(5, 20, 100, 500, 2500), divergence=0.02,
                    background_reads=200_000, seed=1) -> list[dict]:
    os.makedirs(out_dir, exist_ok=True)
    manifest = [
        build_sample(os.path.join(out_dir, "negative.fastq.gz"), panel_fasta,
                     background_fastq, [], background_reads=background_reads,
                     seed=seed)
    ]
    for taxon in taxa:
        for n in counts:
            manifest.append(build_sample(
                os.path.join(out_dir, f"{taxon}_{n}.fastq.gz"), panel_fasta,
                background_fastq, [Spike(taxon, n, divergence)],
                background_reads=background_reads, seed=seed + n))
    return manifest
