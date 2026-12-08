# Pathogen detection in high-throughput sequencing data

Screens sequencing runs from respiratory samples against a panel of
pathogen genomes, and decides which pathogens are actually present.

The hard part is not finding alignments — a mapper will happily align
reads from almost any metagenome to almost any reference. The hard part
is deciding which alignments are evidence. This code separates the two:
the mapper proposes, and a set of explicit rules disposes.

> Personal project, shared as a worked reference for the approach. It is
> not intended to be submitted, in whole or in part, as anyone's
> coursework.

## How it decides

A read becomes evidence only if it survives three tests.

**1. The alignment is good enough.** At least 60% of the read aligned,
at ≥90% identity over the aligned columns, with gaps counted against it.
Mapping quality is deliberately *not* used: MAPQ conflates "aligned
badly" with "aligned to two places at once", and on a panel full of
close relatives the second case is common and informative.

**2. The read can be attributed.** Every alignment of a read is
compared, not just the mapper's favourite. If the best-scoring
alignments all point to one taxon, the read is counted for it. If they
tie between relatives in the same family, the read is genuinely
ambiguous and is recorded as such instead of being handed to an
arbitrary winner. If the tie spans unrelated families, the read is
discarded as untrustworthy. Unique and ambiguous evidence are never
mixed.

**3. The taxon looks like a genome, not a fragment.** This is the test
that matters most in practice. Reads landing at random over a genome
cover a predictable fraction of it, `1 − e^(−depth)`. Reads attracted to
one conserved region fall far short of that expectation. Comparing
observed breadth to expected breadth gives a scale-free measure of
clustering that works at any abundance, where a fixed breadth cutoff
cannot: 20 reads of a genuine infection cover very little of the genome,
and demanding more would discard them.

A taxon is called present only when depth, spread and evenness all pass.

## Why this matters, concretely

In sample SRR35914461 the panel picks up 362 rhinovirus reads at 3×
depth — on read count alone, a confident detection. But they cover 608
bp of a 7,152 bp genome, in four narrow islands, the largest at
positions 305–750. That is the picornavirus 5′UTR, the most conserved
part of the genome and the target of pan-rhinovirus PCR primers. A
rhinovirus is probably present, but it is a serotype the panel does not
contain (there are over 160), and only its conserved islands cross-map.
The honest answer is to refuse the call, which the evenness rule does
(evenness 0.05). Compare influenza B in SRR35914433: 92% breadth at 99×
depth, evenness 0.92.

## Layout

| File | Contents |
|---|---|
| `panel.py` | The reference panel: taxa, families, NCBI download, indexing |
| `simulate.py` | Synthetic samples with known answers, built on real background |
| `mapping.py` | bwa / bowtie2 invocation, producing sorted BAM |
| `assign.py` | Per-alignment filters and read-to-taxon assignment |
| `detect.py` | Per-taxon evidence and the presence rule |
| `evaluate.py` | Scoring against truth, plus the ablation |
| `pipeline.py` | Command line entry point |
| `figures.py` | The two report figures |
| `test_pathogen_detect.py` | Unit tests |
| `fetch_reads.sh` | Downloads runs from ENA |

## Running it

Requires `bwa`, `bowtie2`, `samtools`, and Python with `pysam`,
`numpy` and `matplotlib`. `environment.yml` pins the versions used for
the results here:

```bash
conda env create -f environment.yml
conda activate pathogen-detect
```

Then:

```bash
# 1. download and index the 17-taxon panel (~370 kb)
python pipeline.py panel

# 2. fetch sequencing runs from ENA
./fetch_reads.sh SRR35914433 SRR35914491 SRR35914499

# 3. screen them
python pipeline.py screen "data/reads/*.fastq.gz"

# 4. benchmark against synthetic samples with known content
python pipeline.py --threads 8 validate \
    --background data/reads/SRR35914477.fastq.gz

# 5. draw the figures
python pipeline.py figures
```

Every step is re-runnable: completed downloads and alignments are
reused, so a repeated run only does what is missing.

The unit tests need no downloads and run in under a second:

```bash
python -m unittest test_pathogen_detect
```

## Validation design

Accuracy is measured on samples whose contents are known. Purely
synthetic data would be too easy — the difficulty of a real swab is its
overwhelming host and bacterial background, which no simulator
reproduces convincingly. So the background is a *real* sequencing run,
screened beforehand and found to contain nothing from the panel, into
which a known number of reads from chosen genomes is spiked. Spiked
genomes are mutated by 2% first, because a patient's virus is never
identical to the reference and a detector that assumes otherwise would
flatter itself.

Spike levels span 5 to 2,500 reads against ~200,000 background reads, so
the limit of detection can be read off directly. Each sample also
provides 16 true negatives — every taxon that was *not* spiked — which
is the right balance, since specificity is the harder property for a
screen to achieve.

The ablation re-scores the same alignments under deliberately weakened
rules. If removing a component changes nothing, that component was
decoration; the results show which ones are load-bearing.

## Results

**Real samples.** Fifteen runs screened in 39 seconds of mapping. Five
pathogens called: influenza B in SRR35914433 (14,973 reads, 92% breadth,
99× depth), parainfluenza 3 in SRR35914491 (1,488 reads, 94% breadth)
and in SRR35914433 at ten reads, RSV A in SRR35914499 (289 reads) and
SRR35914492 (19 reads).

**Synthetic benchmark**, 63 samples, 1,068 presence/absence tests:

| Variant | False positives | False negatives | Specificity |
|---|---|---|---|
| **full rule** | **3** | 6 | **0.9971** |
| without window spread | 3 | 6 | 0.9971 |
| without evenness | 13 | 6 | 0.9874 |
| read count only | 16 | 6 | 0.9845 |
| without complexity filter | 3 | 6 | 0.9971 |
| identity ≥ 70% | 6 | 6 | 0.9942 |
| arbitrary tie-breaking | 3 | 6 | 0.9971 |

All six false negatives are the 5-read spikes; at 20 reads and above
detection is 100% for every taxon tested, including strains diverged 10%
from the reference. No variant gained sensitivity, so the filters cost
nothing in detection — they only remove wrong answers.

**What is load-bearing.** The evenness rule prevents 10 false positives
on synthetic data and one on the real samples; identity prevents 3. The
window-spread rule, the complexity filter and the tie-breaking margin
changed nothing on this data, and are retained only because the first
two are cheap insurance against inputs this benchmark does not contain
— an honest reading is that they are unproven here.

**Synthetic benchmarks only test what you thought of.** The evenness
rule was not designed in advance; it was forced by the real rhinovirus
sample, and the first version of this benchmark could not justify it at
all, because its decoys were too faint to produce a convincing false
positive. Only after spiking decoys at up to 30,000 reads did the
synthetic data reproduce the failure the real data had already shown.

## Data

Sequencing runs come from BioProject **PRJNA1355199**, nasopharyngeal
swabs collected from children during influenza surveillance in Cameroon
and sequenced as metagenomes. Reference genomes are NCBI RefSeq.

## Known limitations

- **Panel completeness bounds everything.** A pathogen absent from the
  panel cannot be found, and a divergent member of a present taxon may
  only partially map — exactly the rhinovirus case above.
- **Single-end reads only.** Mate-pair concordance would be additional
  evidence against spurious alignments and is not used.
- **Index hopping is not modelled.** Ten parainfluenza-3 reads appear in
  SRR35914433, which shares a flow cell with a sample carrying 1,488 of
  them. The reads are evenly spread, so the evenness rule cannot reject
  them; distinguishing this would require reasoning across samples
  sequenced together, which the current per-sample design cannot do.
- **Evenness catches concentrated conservation, not distributed
  conservation.** This is the sharpest limitation, and the decoys found
  it. A picornavirus 5′UTR is one conserved block, so off-panel
  rhinovirus reads pile into it and evenness rejects them. Coronavirus
  conservation is spread along ORF1ab instead, so reads from the
  off-panel bat coronavirus land in a dozen separate windows at evenness
  0.44–0.69 and pass the rule. Those are the three surviving false
  positives. Catching them needs a different signal — concentration of
  mismatches, or coverage of taxon-specific regions rather than of the
  genome as a whole.
- **Thresholds are fixed, not learned.** They are justified by the
  ablation rather than fitted, which is honest but leaves performance on
  the table.

## License

MIT — see [LICENSE](LICENSE).
