"""Measuring the detector against known truth.

Two questions are asked of the synthetic samples.

*How sensitive is it?*  Each dilution sample contains one taxon at a
known read count, so the lowest count still detected is the limit of
detection, and it can be read off directly.

*How specific is it?*  Every taxon that was not spiked into a sample is
a true negative, and any call made for one is a false positive.  Because
each sample has fifteen or more unspiked taxa, this gives far more
negative tests than positive ones, which is the right balance: in
screening, specificity is the harder property to achieve.

An ablation runs the same samples through deliberately weakened rules.
This is the only way to show that the parts of the rule are doing work
rather than decorating the result: if removing the spread requirement
leaves the answers unchanged, the requirement was pointless.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, replace

from assign import Thresholds, assign_bam
from detect import DetectionRule, detect
from mapping import map_reads, sample_name
from panel import DECOYS, PANEL


@dataclass
class Outcome:
    """Confusion counts over (sample, taxon) tests."""

    true_positive: int = 0
    false_negative: int = 0
    true_negative: int = 0
    false_positive: int = 0
    false_positive_detail: list = None

    def __post_init__(self):
        if self.false_positive_detail is None:
            self.false_positive_detail = []

    @property
    def sensitivity(self) -> float:
        d = self.true_positive + self.false_negative
        return self.true_positive / d if d else float("nan")

    @property
    def specificity(self) -> float:
        d = self.true_negative + self.false_positive
        return self.true_negative / d if d else float("nan")

    def __str__(self) -> str:
        return (
            f"sens {self.sensitivity:.3f} ({self.true_positive}"
            f"/{self.true_positive + self.false_negative})  "
            f"spec {self.specificity:.4f} ({self.true_negative}"
            f"/{self.true_negative + self.false_positive})"
        )


def score_sample(
    calls,
    truth: dict[str, int],
    outcome: Outcome,
    sample: str,
    exclude: set[str] | None = None,
) -> None:
    """Fold one sample's calls into the running confusion counts.

    `exclude` names taxa that are neither right nor wrong to report for
    this sample, such as the panel member that shares a species with the
    decoy it contains.  They are left out of the counts entirely.
    """
    called = {c.taxon for c in calls if c.present}
    spiked = set(truth)
    exclude = exclude or set()
    for taxon in (t.key for t in PANEL):
        if taxon in exclude:
            continue
        if taxon in spiked:
            if taxon in called:
                outcome.true_positive += 1
            else:
                outcome.false_negative += 1
        else:
            if taxon in called:
                outcome.false_positive += 1
                hit = next(c for c in calls if c.taxon == taxon)
                outcome.false_positive_detail.append(
                    {
                        "sample": sample,
                        "taxon": taxon,
                        "unique_reads": hit.unique_reads,
                        "breadth": round(hit.breadth, 5),
                        "evenness": round(hit.evenness, 3),
                        "windows": hit.windows,
                    }
                )
            else:
                outcome.true_negative += 1


# ----------------------------------------------------------------- variants

#: Rules compared in the ablation.  "full" is the proposed detector; each
#: other entry removes exactly one component so its contribution is
#: visible on its own.
VARIANTS: dict[str, tuple[Thresholds, DetectionRule]] = {
    "full": (Thresholds(), DetectionRule()),
    "no_spread_rule": (Thresholds(), DetectionRule(min_windows=0)),
    "no_evenness_rule": (Thresholds(), DetectionRule(min_evenness=0.0)),
    "count_only": (
        Thresholds(),
        DetectionRule(min_windows=0, min_breadth=0.0, min_evenness=0.0),
    ),
    "no_entropy_filter": (Thresholds(min_entropy=0.0), DetectionRule()),
    "lenient_identity": (Thresholds(min_identity=0.70), DetectionRule()),
    "mapq_style_single_best": (
        # Emulates trusting the mapper's single best hit: a wide score
        # margin is not applied, so near-ties are resolved arbitrarily.
        Thresholds(score_margin=0),
        DetectionRule(),
    ),
}


def run_manifest(
    manifest: list[dict],
    panel_fasta: str,
    work_dir: str,
    mapper: str = "bwa",
    threads: int = 8,
    variants: dict | None = None,
) -> dict:
    """Map every synthetic sample once, then score it under each variant.

    Mapping is the expensive step and is independent of the thresholds,
    so each sample is aligned a single time and the resulting BAM is
    reused for every variant.
    """
    variants = variants or VARIANTS
    os.makedirs(work_dir, exist_ok=True)
    results = {name: Outcome() for name in variants}
    per_sample = []

    for entry in manifest:
        fastq = entry["fastq"]
        sample = sample_name(fastq)
        bam = os.path.join(work_dir, sample + ".bam")
        map_reads(fastq, panel_fasta, bam, mapper=mapper, threads=threads)

        # A decoy of the same species as a panel member makes that one
        # taxon unscorable for this sample; everything else still counts.
        exclude = {
            d.resembles
            for d in DECOYS
            if not d.expect_absent and d.accession in entry.get("decoys", {})
        }

        row = {
            "sample": sample,
            "truth": entry["truth"],
            "decoys": entry.get("decoys", {}),
            "junk_reads": entry.get("junk_reads", 0),
            "excluded": sorted(exclude),
            "variants": {},
        }
        for name, (thresholds, rule) in variants.items():
            counts, stats = assign_bam(bam, thresholds)
            calls = detect(counts, panel_fasta, entry["reads"], rule)
            score_sample(calls, entry["truth"], results[name], sample, exclude)
            row["variants"][name] = {
                "called": sorted(c.taxon for c in calls if c.present),
                "evidence": {
                    c.taxon: {
                        "unique": c.unique_reads,
                        "ambiguous": c.ambiguous_reads,
                        "depth": round(c.mean_depth, 4),
                        "breadth": round(c.breadth, 5),
                        "evenness": round(c.evenness, 3),
                        "windows": c.windows,
                    }
                    for c in calls
                    if c.unique_reads or c.ambiguous_reads
                },
            }
        per_sample.append(row)

    return {"outcomes": results, "per_sample": per_sample}


def compare_on_real(
    bams: list[str], panel_fasta: str, read_totals: dict[str, int],
    variants: dict | None = None,
) -> dict:
    """Re-score already-aligned real samples under each rule variant.

    The synthetic benchmark can only contain the failure modes that were
    thought of in advance.  The real samples contain at least one that
    was not, so running the variants over them asks a different and
    harder question: which rules change the answer on data nobody
    designed?
    """
    variants = variants or VARIANTS
    out: dict[str, dict] = {}
    for name, (thresholds, rule) in variants.items():
        calls_per_sample = {}
        for bam in bams:
            sample = sample_name(bam)
            counts, _ = assign_bam(bam, thresholds)
            calls = detect(counts, panel_fasta,
                           read_totals.get(sample, 1_000_000), rule)
            present = [c.taxon for c in calls if c.present]
            if present:
                calls_per_sample[sample] = present
        out[name] = {
            "total_calls": sum(len(v) for v in calls_per_sample.values()),
            "by_sample": calls_per_sample,
        }
    return out


def format_real_comparison(comparison: dict, baseline: str = "full") -> str:
    base = comparison[baseline]["by_sample"]
    base_pairs = {(s, t) for s, taxa in base.items() for t in taxa}
    width = max(len(n) for n in comparison)
    lines = [
        "Rule variants applied to the real samples",
        "",
        f"  {'variant':<{width}}  calls  difference from the full rule",
    ]
    for name, item in comparison.items():
        pairs = {(s, t) for s, taxa in item["by_sample"].items() for t in taxa}
        extra = sorted(pairs - base_pairs)
        missing = sorted(base_pairs - pairs)
        note = "-"
        if extra or missing:
            bits = []
            if extra:
                bits.append("adds " + ", ".join(f"{t} in {s}" for s, t in extra))
            if missing:
                bits.append("drops " + ", ".join(f"{t} in {s}" for s, t in missing))
            note = "; ".join(bits)
        lines.append(f"  {name:<{width}}  {item['total_calls']:>5}  {note}")
    return "\n".join(lines)


def limit_of_detection(per_sample: list[dict], variant: str = "full") -> dict:
    """Smallest spike count at which each taxon was still called."""
    best: dict[str, int] = {}
    for row in per_sample:
        for taxon, count in row["truth"].items():
            if taxon in row["variants"][variant]["called"]:
                if taxon not in best or count < best[taxon]:
                    best[taxon] = count
    return best


def format_report(result: dict) -> str:
    lines = ["Detector variants, scored over all synthetic samples", ""]
    width = max(len(n) for n in result["outcomes"])
    for name, outcome in result["outcomes"].items():
        lines.append(f"  {name:<{width}}  {outcome}")
    lines.append("")
    lod = limit_of_detection(result["per_sample"])
    lines.append("Limit of detection (fewest spiked reads still called):")
    for taxon, count in sorted(lod.items(), key=lambda kv: kv[1]):
        lines.append(f"  {taxon:<12} {count} reads")
    fp = result["outcomes"]["full"].false_positive_detail
    if fp:
        lines.append("")
        lines.append("False positives under the full rule:")
        for item in fp[:20]:
            lines.append(
                f"  {item['sample']:<16} {item['taxon']:<12} "
                f"{item['unique_reads']} reads, breadth {item['breadth']}, "
                f"evenness {item['evenness']}, {item['windows']} windows"
            )
    return "\n".join(lines)


def save(result: dict, path: str) -> None:
    serialisable = {
        "outcomes": {
            name: {
                "true_positive": o.true_positive,
                "false_negative": o.false_negative,
                "true_negative": o.true_negative,
                "false_positive": o.false_positive,
                "sensitivity": o.sensitivity,
                "specificity": o.specificity,
                "false_positive_detail": o.false_positive_detail,
            }
            for name, o in result["outcomes"].items()
        },
        "per_sample": result["per_sample"],
    }
    with open(path, "w") as fh:
        json.dump(serialisable, fh, indent=1)
