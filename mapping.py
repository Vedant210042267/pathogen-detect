"""Running the read mappers.

Both supported mappers are asked for *all* alignments of each read, not
just the best one.  That is deliberate: a read from a conserved region
of a coronavirus genome aligns about equally well to several panel
members, and the decision of what to do about that belongs to the
assignment step, not to the mapper's own tie-breaking.  A mapper left to
choose silently would hand us one arbitrary winner per read and hide the
ambiguity that matters most.
"""

from __future__ import annotations

import os
import shutil
import subprocess


#: Suffixes stripped when turning a path into a sample name.
_READ_EXTENSIONS = (".fastq", ".fq", ".bam", ".sam", ".cram")
_MAPPER_TAGS = (".bwa", ".bowtie2")


def sample_name(path: str) -> str:
    """The sample identifier a read or alignment file belongs to.

    Splitting on the first dot would be shorter but is wrong: accession
    numbers contain dots, so `decoy_sars2_NC_014470.1_800.fastq.gz` and
    its 5,000-read sibling would both reduce to the same name, collide on
    one BAM path, and silently be scored twice from a single alignment.
    Only known suffixes are removed.
    """
    base = os.path.basename(path)
    if base.endswith(".gz"):
        base = base[: -len(".gz")]
    for ext in _READ_EXTENSIONS:
        if base.endswith(ext):
            base = base[: -len(ext)]
            break
    for tag in _MAPPER_TAGS:
        if base.endswith(tag):
            base = base[: -len(tag)]
            break
    return base


def require(tool: str) -> str:
    path = shutil.which(tool)
    if path is None:
        raise RuntimeError(f"{tool} not found on PATH")
    return path


def map_reads(
    fastq: str,
    panel_fasta: str,
    out_bam: str,
    mapper: str = "bwa",
    threads: int = 4,
    force: bool = False,
) -> str:
    """Align `fastq` against the panel, writing a sorted, indexed BAM."""
    if os.path.exists(out_bam) and os.path.exists(out_bam + ".bai") and not force:
        return out_bam
    os.makedirs(os.path.dirname(out_bam) or ".", exist_ok=True)
    require("samtools")

    if mapper == "bwa":
        require("bwa")
        # -a   report all alignments, not only the primary one
        # -k19 default seed; viral reads are short and diverged, so the
        #      default is already permissive enough
        align = ["bwa", "mem", "-a", "-t", str(threads), panel_fasta, fastq]
    elif mapper == "bowtie2":
        require("bowtie2")
        # --local tolerates reads that overhang a genome end or carry
        # adapter; -k 20 reports up to 20 alignments per read
        align = [
            "bowtie2", "--local", "--very-sensitive-local",
            "-k", "20", "-p", str(threads),
            "-x", panel_fasta, "-U", fastq,
        ]
    else:
        raise ValueError(f"unknown mapper {mapper!r}")

    tmp = out_bam + ".tmp"
    with open(os.devnull, "w") as devnull:
        aligner = subprocess.Popen(align, stdout=subprocess.PIPE, stderr=devnull)
        # -F 4 discards unmapped reads: the background is almost entirely
        # unmapped and keeping it would inflate the BAM enormously.
        view = subprocess.Popen(
            ["samtools", "view", "-b", "-F", "4", "-"],
            stdin=aligner.stdout, stdout=subprocess.PIPE, stderr=devnull,
        )
        aligner.stdout.close()
        sort = subprocess.Popen(
            ["samtools", "sort", "-@", "2", "-o", tmp, "-"],
            stdin=view.stdout, stderr=devnull,
        )
        view.stdout.close()
        sort.communicate()
        for proc, name in ((aligner, mapper), (view, "samtools view")):
            if proc.wait() not in (0, None):
                raise RuntimeError(f"{name} failed")
        if sort.returncode != 0:
            raise RuntimeError("samtools sort failed")

    os.replace(tmp, out_bam)
    subprocess.run(["samtools", "index", out_bam], check=True)
    return out_bam


def count_reads_fastq(path: str) -> int:
    """Total reads in a FASTQ, needed to turn hit counts into rates."""
    import gzip

    opener = gzip.open if path.endswith(".gz") else open
    lines = 0
    with opener(path, "rb") as fh:
        for _ in fh:
            lines += 1
    return lines // 4
