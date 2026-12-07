"""Command line entry point.

    python pipeline.py panel                 build and index the panel
    python pipeline.py screen READS...       screen real samples
    python pipeline.py validate              synthetic benchmark
    python pipeline.py figures               draw the two report figures

Every step writes its outputs under work/ and results/ and is safe to
re-run: completed alignments and downloads are reused, so a repeated run
only does what is missing.
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import sys
import time

import panel as panel_mod
from assign import Thresholds, assign_bam
from detect import DetectionRule, detect, format_calls
from mapping import count_reads_fastq, map_reads, sample_name

PANEL_FASTA = "data/panel.fasta"
WORK = "work"
RESULTS = "results"


# ------------------------------------------------------------------ panel


def cmd_panel(args) -> None:
    panel_mod.build_panel_fasta(args.panel, force=args.force)
    panel_mod.index_panel(args.panel, mapper=args.mapper)
    print(panel_mod.summarise(args.panel))


# ----------------------------------------------------------------- screen


def screen_one(
    fastq: str,
    panel_fasta: str,
    work_dir: str,
    mapper: str,
    threads: int,
    thresholds: Thresholds,
    rule: DetectionRule,
) -> dict:
    sample = sample_name(fastq)
    bam = os.path.join(work_dir, f"{sample}.{mapper}.bam")
    t0 = time.time()
    map_reads(fastq, panel_fasta, bam, mapper=mapper, threads=threads)
    map_seconds = time.time() - t0
    total = count_reads_fastq(fastq)
    counts, stats = assign_bam(bam, thresholds)
    calls = detect(counts, panel_fasta, total, rule)
    return {
        "sample": sample,
        "fastq": fastq,
        "total_reads": total,
        "map_seconds": round(map_seconds, 1),
        "assignment_stats": stats,
        "calls": [c.as_dict() for c in calls],
        "present": [c.taxon for c in calls if c.present],
    }


def cmd_screen(args) -> None:
    os.makedirs(RESULTS, exist_ok=True)
    fastqs = []
    for pattern in args.reads:
        fastqs.extend(sorted(glob.glob(pattern)) or [pattern])
    if not fastqs:
        sys.exit("no input files matched")

    thresholds = Thresholds()
    rule = DetectionRule(
        min_unique_reads=args.min_reads,
        min_breadth=args.min_breadth,
        min_windows=args.min_windows,
    )
    panel_mod.index_panel(args.panel, mapper=args.mapper)

    report = []
    for fastq in fastqs:
        result = screen_one(
            fastq, args.panel, WORK, args.mapper, args.threads, thresholds, rule
        )
        report.append(result)
        print(f"\n=== {result['sample']}  "
              f"{result['total_reads']:,} reads  "
              f"({result['map_seconds']}s mapping)")
        calls = [c for c in result["calls"]]
        print(format_calls([_as_call(c) for c in calls], show_all=args.verbose))

    out = os.path.join(RESULTS, "screen.json")
    with open(out, "w") as fh:
        json.dump(report, fh, indent=1)
    print(f"\nwrote {out}")
    _print_matrix(report)


def _as_call(d: dict):
    from detect import Call

    return Call(**d)


def _print_matrix(report: list[dict]) -> None:
    """Compact sample-by-taxon table of the positive calls."""
    taxa = sorted({t for r in report for t in r["present"]})
    if not taxa:
        print("\nNo pathogen called present in any sample.")
        return
    width = max(len(r["sample"]) for r in report)
    print("\nSummary of positive calls")
    print(" " * width + "  " + "  ".join(f"{t[:10]:>10}" for t in taxa))
    for r in report:
        cells = []
        for t in taxa:
            call = next(c for c in r["calls"] if c["taxon"] == t)
            cells.append(f"{call['unique_reads']:>10}" if call["present"] else " " * 10)
        print(f"{r['sample']:<{width}}  " + "  ".join(cells))
    print("(cells show uniquely assigned read counts)")


# --------------------------------------------------------------- validate


def cmd_validate(args) -> None:
    import evaluate
    from simulate import benchmark_suite

    os.makedirs(RESULTS, exist_ok=True)
    panel_mod.index_panel(args.panel, mapper=args.mapper)

    background = args.background
    if background is None:
        sys.exit("--background FASTQ is required (choose a virus-free run)")

    taxa = args.taxa.split(",")
    print(f"building synthetic samples: {len(taxa)} taxa x "
          f"{len(args.counts)} spike levels, plus decoys and junk; "
          f"background {background}")
    decoy_fasta = panel_mod.build_decoy_fasta(args.decoys)
    manifest = benchmark_suite(
        os.path.join(WORK, "sim"),
        args.panel,
        background,
        taxa,
        decoy_fasta,
        counts=tuple(args.counts),
        divergence=args.divergence,
        background_reads=args.background_reads,
    )
    with open(os.path.join(RESULTS, "sim_manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=1)

    print(f"mapping and scoring {len(manifest)} samples")
    result = evaluate.run_manifest(
        manifest,
        args.panel,
        os.path.join(WORK, "sim_bam"),
        mapper=args.mapper,
        threads=args.threads,
    )
    print()
    print(evaluate.format_report(result))
    evaluate.save(result, os.path.join(RESULTS, "validation.json"))

    # The same comparison on the real samples, if they have been screened.
    # A synthetic benchmark can only contain failure modes that were
    # anticipated; the real samples are where an unanticipated one showed
    # up, so the variants are worth running over them too.
    screen_path = os.path.join(RESULTS, "screen.json")
    real_bams = sorted(glob.glob(os.path.join(WORK, f"*.{args.mapper}.bam")))
    if real_bams and os.path.exists(screen_path):
        with open(screen_path) as fh:
            totals = {r["sample"]: r["total_reads"] for r in json.load(fh)}
        comparison = evaluate.compare_on_real(real_bams, args.panel, totals)
        print()
        print(evaluate.format_real_comparison(comparison))
        with open(os.path.join(RESULTS, "real_variants.json"), "w") as fh:
            json.dump(comparison, fh, indent=1)

    print(f"\nwrote {os.path.join(RESULTS, 'validation.json')}")


# ---------------------------------------------------------------- figures


def cmd_figures(args) -> None:
    import figures

    figures.main(RESULTS)


# ------------------------------------------------------------------- main


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--panel", default=PANEL_FASTA)
    parser.add_argument("--mapper", default="bwa", choices=["bwa", "bowtie2"])
    parser.add_argument("--threads", type=int, default=8)
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("panel", help="download and index the reference panel")
    p.add_argument("--force", action="store_true")
    p.set_defaults(func=cmd_panel)

    p = sub.add_parser("screen", help="screen sequencing runs for panel pathogens")
    p.add_argument("reads", nargs="+")
    p.add_argument("--min-reads", type=int, default=10)
    p.add_argument("--min-breadth", type=float, default=0.01)
    p.add_argument("--min-windows", type=int, default=3)
    p.add_argument("--verbose", action="store_true",
                   help="show every taxon, including those with no reads")
    p.set_defaults(func=cmd_screen)

    p = sub.add_parser("validate", help="benchmark against synthetic samples")
    p.add_argument("--background", help="FASTQ used as sample background")
    p.add_argument("--taxa", default="sars2,fluA,rsvA,hmpv,rhinovirus,adenovirus")
    p.add_argument("--counts", type=int, nargs="+",
                   default=[5, 20, 100, 500, 2500])
    p.add_argument("--divergence", type=float, default=0.02)
    p.add_argument("--background-reads", type=int, default=200_000)
    p.add_argument("--decoys", default="data/decoys.fasta")
    p.set_defaults(func=cmd_validate)

    p = sub.add_parser("figures", help="draw the report figures")
    p.set_defaults(func=cmd_figures)

    return parser


if __name__ == "__main__":
    args = build_parser().parse_args()
    args.func(args)
