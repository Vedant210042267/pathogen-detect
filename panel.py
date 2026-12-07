"""The pathogen reference panel.

A panel is a set of reference genomes that reads are screened against.
Each entry belongs to a *taxon* (the thing we want to report, e.g.
"Influenza A virus") and may consist of several *references* (e.g. the
eight influenza segments, which are separate sequences in NCBI but one
organism as far as a diagnostic answer is concerned).

Entries are also assigned to a *family*.  Members of one family are
similar enough that reads can cross-map between them, which is the main
source of false positives; the assignment step uses the family to decide
whether an ambiguous read is merely ambiguous within a family (harmless,
report the family) or ambiguous across families (suspicious, discard).
"""

from __future__ import annotations

import gzip
import os
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from dataclasses import dataclass, field

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# Set a contact address: NCBI asks for one and throttles anonymous users.
ENTREZ_EMAIL = os.environ.get("ENTREZ_EMAIL", "")


@dataclass(frozen=True)
class Taxon:
    """One reportable organism."""

    key: str  # short identifier used in output tables
    name: str  # human readable name
    family: str  # group of cross-mapping relatives
    accessions: tuple[str, ...]  # one or more RefSeq sequences


PANEL: tuple[Taxon, ...] = (
    # --- Coronaviridae -------------------------------------------------
    # Seven human coronaviruses.  SARS-CoV-2 against the four seasonal
    # ones is the hardest discrimination in the panel.
    Taxon("sars2", "SARS-CoV-2", "coronaviridae", ("NC_045512.2",)),
    # SARS-CoV-1 is about 79% identical to SARS-CoV-2.  It is in the panel
    # as a specificity control: reads from one must not be credited to the
    # other, and whether that holds is measurable.
    Taxon("sars1", "SARS-CoV-1", "coronaviridae", ("NC_004718.3",)),
    Taxon("hcov229e", "Human coronavirus 229E", "coronaviridae", ("NC_002645.1",)),
    Taxon("hcovoc43", "Human coronavirus OC43", "coronaviridae", ("NC_006213.1",)),
    Taxon("hcovnl63", "Human coronavirus NL63", "coronaviridae", ("NC_005831.2",)),
    Taxon("hcovhku1", "Human coronavirus HKU1", "coronaviridae", ("NC_006577.2",)),
    Taxon("mers", "MERS coronavirus", "coronaviridae", ("NC_019843.3",)),
    # --- Orthomyxoviridae ----------------------------------------------
    # Segmented genomes: eight references per taxon.
    Taxon(
        "fluA",
        "Influenza A virus",
        "orthomyxoviridae",
        (
            "NC_026431.1",
            "NC_026432.1",
            "NC_026433.1",
            "NC_026434.1",
            "NC_026435.1",
            "NC_026436.1",
            "NC_026437.1",
            "NC_026438.1",
        ),
    ),
    Taxon(
        "fluB",
        "Influenza B virus",
        "orthomyxoviridae",
        (
            "NC_002204.1",
            "NC_002205.1",
            "NC_002206.1",
            "NC_002207.1",
            "NC_002208.1",
            "NC_002209.1",
            "NC_002210.1",
            "NC_002211.1",
        ),
    ),
    # --- Pneumoviridae -------------------------------------------------
    # RSV A and RSV B are ~80% identical, so they cross-map heavily.
    Taxon("rsvA", "Respiratory syncytial virus A", "pneumoviridae", ("NC_001803.1",)),
    Taxon("rsvB", "Respiratory syncytial virus B", "pneumoviridae", ("NC_001781.1",)),
    Taxon("hmpv", "Human metapneumovirus", "pneumoviridae", ("NC_039199.1",)),
    # --- Paramyxoviridae -----------------------------------------------
    Taxon("hpiv1", "Human parainfluenza virus 1", "paramyxoviridae", ("NC_003461.1",)),
    Taxon("hpiv3", "Human parainfluenza virus 3", "paramyxoviridae", ("NC_001796.2",)),
    Taxon("measles", "Measles virus", "paramyxoviridae", ("NC_001498.1",)),
    # --- Picornaviridae ------------------------------------------------
    Taxon("rhinovirus", "Human rhinovirus", "picornaviridae", ("NC_001617.1",)),
    # --- Adenoviridae --------------------------------------------------
    # DNA virus, included to show the panel is not restricted to RNA.
    Taxon("adenovirus", "Human adenovirus C", "adenoviridae", ("NC_001405.1",)),
)


@dataclass(frozen=True)
class Decoy:
    """An off-panel genome used to attack the detector.

    Decoys are never used as references.  They are organisms a real
    sample might plausibly contain that resemble a panel member without
    being one: another serotype, an animal counterpart, a related genus.
    Reads from them are spiked into test samples, and the detector is
    expected to stay silent, because the panel member really is absent.

    `expect_absent` is False where the decoy and the panel member are the
    same species under a different name.  Calling the panel member is
    then defensible rather than wrong, so that pair is reported on its
    own instead of being scored.
    """

    accession: str
    name: str
    resembles: str  # panel taxon key
    expect_absent: bool = True


DECOYS: tuple[Decoy, ...] = (
    # Rhinovirus has over 160 serotypes; a panel holding one of them is
    # the situation seen in the real data.
    Decoy("NC_001490.1", "Rhinovirus B14", "rhinovirus"),
    Decoy("NC_038311.1", "Human rhinovirus 1", "rhinovirus"),
    # Animal counterparts of human respiratory viruses.
    Decoy("NC_014470.1", "Bat coronavirus BM48-31", "sars2"),
    Decoy("NC_001552.1", "Sendai virus", "hpiv1"),
    Decoy("NC_001989.1", "Bovine orthopneumovirus", "rsvA"),
    Decoy("NC_007652.1", "Avian metapneumovirus", "hmpv"),
    Decoy("NC_011203.1", "Human adenovirus B1", "adenovirus"),
    Decoy("NC_006307.2", "Influenza C virus PB2", "fluA"),
    # Bovine coronavirus and human coronavirus OC43 are both
    # Betacoronavirus 1: the same species.  Reporting OC43 for a sample
    # containing BCoV is not a mistake, so this pair is excluded from
    # scoring and reported separately.
    Decoy("NC_003045.1", "Bovine coronavirus", "hcovoc43", expect_absent=False),
)


def taxon_by_key(key: str) -> Taxon:
    for t in PANEL:
        if t.key == key:
            return t
    raise KeyError(key)


def accession_to_taxon() -> dict[str, Taxon]:
    """Map every reference sequence name back to its taxon."""
    out: dict[str, Taxon] = {}
    for t in PANEL:
        for acc in t.accessions:
            out[acc] = t
    return out


# ---------------------------------------------------------------- download


def _efetch(accessions: list[str], retries: int = 4) -> str:
    """Fetch FASTA records for a batch of accessions."""
    params = {
        "db": "nuccore",
        "id": ",".join(accessions),
        "rettype": "fasta",
        "retmode": "text",
    }
    if ENTREZ_EMAIL:
        params["email"] = ENTREZ_EMAIL
    url = EUTILS + "?" + urllib.parse.urlencode(params)
    last = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=120) as fh:
                text = fh.read().decode()
            if text.lstrip().startswith(">"):
                return text
            last = RuntimeError(f"unexpected reply: {text[:200]!r}")
        except Exception as exc:  # network flakiness is expected
            last = exc
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"efetch failed for {accessions}: {last}")


def build_panel_fasta(path: str, force: bool = False) -> str:
    """Download every panel reference into one FASTA file.

    Sequence names are reduced to the bare accession so that alignment
    records can be mapped back to a taxon by dictionary lookup.
    """
    if os.path.exists(path) and not force:
        return path
    accessions = [acc for t in PANEL for acc in t.accessions]
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".part"
    written = 0
    with open(tmp, "w") as out:
        for i in range(0, len(accessions), 10):  # modest batches
            batch = accessions[i : i + 10]
            for record in _efetch(batch).split(">"):
                if not record.strip():
                    continue
                header, _, body = record.partition("\n")
                acc = header.split()[0]
                out.write(f">{acc}\n{body.strip()}\n")
                written += 1
            time.sleep(0.4)  # stay within NCBI's rate limit
    if written != len(accessions):
        os.unlink(tmp)
        raise RuntimeError(f"expected {len(accessions)} records, got {written}")
    os.replace(tmp, path)
    return path


def build_decoy_fasta(path: str, force: bool = False) -> str:
    """Download the off-panel decoy genomes.

    Written to a separate file from the panel so that it can never be
    indexed as a reference by accident.
    """
    if os.path.exists(path) and not force:
        return path
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".part"
    written = 0
    with open(tmp, "w") as out:
        for record in _efetch([d.accession for d in DECOYS]).split(">"):
            if not record.strip():
                continue
            header, _, body = record.partition("\n")
            out.write(f">{header.split()[0]}\n{body.strip()}\n")
            written += 1
    if written != len(DECOYS):
        os.unlink(tmp)
        raise RuntimeError(f"expected {len(DECOYS)} decoys, got {written}")
    os.replace(tmp, path)
    return path


def read_fasta(path: str) -> dict[str, str]:
    """Read a FASTA file (optionally gzipped) into {name: sequence}."""
    opener = gzip.open if path.endswith(".gz") else open
    seqs: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip().upper())
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def index_panel(fasta: str, mapper: str = "bwa") -> None:
    """Build the mapper's index next to the FASTA file."""
    if mapper == "bwa":
        if os.path.exists(fasta + ".bwt"):
            return
        subprocess.run(["bwa", "index", fasta], check=True)
    elif mapper == "bowtie2":
        if os.path.exists(fasta + ".1.bt2"):
            return
        subprocess.run(["bowtie2-build", "--quiet", fasta, fasta], check=True)
    else:
        raise ValueError(f"unknown mapper {mapper!r}")


def summarise(fasta: str) -> str:
    seqs = read_fasta(fasta)
    acc2tax = accession_to_taxon()
    lines = [f"{len(PANEL)} taxa, {len(seqs)} references, "
             f"{sum(len(s) for s in seqs.values()):,} bp total"]
    for t in PANEL:
        length = sum(len(seqs[a]) for a in t.accessions if a in seqs)
        lines.append(f"  {t.key:<12} {t.family:<18} "
                     f"{len(t.accessions)} seq  {length:>7,} bp  {t.name}")
    return "\n".join(lines)


if __name__ == "__main__":
    target = sys.argv[1] if len(sys.argv) > 1 else "data/panel.fasta"
    build_panel_fasta(target)
    print(summarise(target))
