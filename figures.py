"""The two report figures.

`logic.png` shows what the software does: the path a read takes from the
FASTQ file to a presence call, and the three places where evidence is
thrown away.

`results.png` shows what came out.  Its four panels answer four separate
questions: does the decision rule separate real genomes from conserved
fragments, how few reads can be detected, which parts of the rule are
load-bearing, and what was found in the real samples.
"""

from __future__ import annotations

import json
import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from detect import DetectionRule

INK = "#1b1b1b"
ACCENT = "#1f6f8b"
WARN = "#b4452f"
MUTED = "#8a8f98"
GOOD = "#2d7f4e"

plt.rcParams.update({
    "font.size": 8,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "text.color": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 200,
})


# ------------------------------------------------------------------ logic


def draw_logic(path: str) -> None:
    fig, ax = plt.subplots(figsize=(6.9, 5.8))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 9.15)
    ax.axis("off")

    def box(x, y, w, h, text, fc="white", ec=INK, fs=7.5, weight="normal"):
        ax.add_patch(FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.08",
            linewidth=0.9, facecolor=fc, edgecolor=ec,
        ))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fs, color=INK, weight=weight, linespacing=1.45)

    def arrow(x1, y1, x2, y2, color=INK, style="-|>"):
        ax.add_patch(FancyArrowPatch(
            (x1, y1), (x2, y2), arrowstyle=style, mutation_scale=9,
            linewidth=0.9, color=color, shrinkA=1, shrinkB=1,
        ))

    def rejected(y, label):
        """A discard arrow leaving the main flow to the right."""
        arrow(6.68, y, 7.42, y, color=WARN)
        ax.text(7.55, y, label, fontsize=6.2, color=WARN, ha="left",
                va="center", linespacing=1.4)

    # inputs
    box(0.15, 8.25, 2.9, 0.75, "sequencing run\nreads from a swab", fc="#eef3f6")
    box(3.78, 8.25, 2.9, 0.75, "reference panel\n17 taxa, 31 genomes", fc="#eef3f6")

    # mapping
    box(2.05, 6.85, 4.6, 0.8,
        "map every read against the whole panel\nkeeping all alignments, not just the best")
    arrow(1.6, 8.25, 3.2, 7.68)
    arrow(5.23, 8.25, 5.0, 7.68)

    # per-alignment filter
    box(2.05, 5.35, 4.6, 0.95,
        "alignment filters\nidentity ≥ 90%,  ≥ 60% of the read aligned,\n"
        "read not low-complexity")
    arrow(4.35, 6.85, 4.35, 6.3)
    rejected(5.82, "a poor or uninformative\nalignment")

    # assignment
    box(2.05, 3.95, 4.6, 0.8,
        "compare that read's surviving alignments\nbest score wins, ties within a margin")
    arrow(4.35, 5.35, 4.35, 4.75)

    # three outcomes
    box(2.05, 2.75, 1.42, 0.85, "one taxon\n→ unique", fc="#eaf3ee", fs=6.6)
    box(3.64, 2.75, 1.42, 0.85, "relatives\ntied\n→ family", fc="#fdf6e8", fs=6.6)
    box(5.23, 2.75, 1.42, 0.85, "unrelated\ntied\n→ drop", fc="#f8ebe8", fs=6.6)
    arrow(4.05, 3.95, 2.76, 3.6)
    arrow(4.35, 3.95, 4.35, 3.6)
    arrow(4.65, 3.95, 5.94, 3.6)
    rejected(3.17, "a read that cannot be\nattributed to one taxon")

    # evidence and call
    box(2.05, 1.4, 4.6, 0.85,
        "evidence per taxon\ndepth, breadth, and breadth against the\n"
        "1−e⁻ᵈ expectation for scattered reads")
    arrow(2.76, 2.75, 2.76, 2.25)
    arrow(4.35, 2.75, 4.35, 2.25)
    rejected(1.82, "reads piled on a single\nconserved region")

    box(2.05, 0.25, 4.6, 0.62, "call present only if all three pass",
        fc="#eef3f6", weight="bold")
    arrow(4.35, 1.4, 4.35, 0.87)

    ax.text(7.55, 7.2, "evidence is refused\nin three places",
            fontsize=6.8, color=WARN, weight="bold", linespacing=1.5,
            va="center")

    fig.suptitle("Logic of the pathogen screen", fontsize=9.5, weight="bold",
                 x=0.045, ha="left", y=0.965)
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------- results


def _collect_points(screen: list[dict], validation: dict | None):
    """(depth, breadth, called, label) for every taxon with any read."""
    points = []
    for sample in screen:
        for call in sample["calls"]:
            if call["unique_reads"]:
                points.append((call["mean_depth"], call["breadth"],
                               call["present"], call["taxon"], True))
    if validation:
        for row in validation["per_sample"]:
            evidence = row["variants"]["full"]["evidence"]
            called = set(row["variants"]["full"]["called"])
            for taxon, item in evidence.items():
                if item.get("unique") and item.get("depth") is not None:
                    points.append((item["depth"], item["breadth"],
                                   taxon in called, taxon, False))
    return points


def panel_decision(ax, points, rule: DetectionRule) -> None:
    depths = [max(p[0], 1e-4) for p in points]
    xs = [10 ** (i / 40) for i in range(-160, 121)]
    ax.plot(xs, [1 - math.exp(-x) for x in xs], color=INK, lw=1.0,
            label="expected if reads land at random")
    ax.plot(xs, [rule.min_evenness * (1 - math.exp(-x)) for x in xs],
            color=WARN, lw=1.0, ls="--",
            label=f"rejection boundary ({rule.min_evenness:g}× expected)")

    for depth, breadth, called, taxon, is_real in points:
        ax.scatter(
            max(depth, 1e-4), max(breadth, 1e-5),
            s=34 if is_real else 11,
            facecolor=(GOOD if called else WARN) if is_real else "none",
            edgecolor=GOOD if called else WARN,
            linewidth=0.9, alpha=0.95 if is_real else 0.55,
            marker="o" if is_real else "s", zorder=3,
        )
    for depth, breadth, called, taxon, is_real in points:
        if is_real and (breadth > 0.3 or (depth > 1 and breadth < 0.2)):
            ax.annotate(taxon, (depth, breadth), fontsize=6,
                        xytext=(4, -6), textcoords="offset points", color=INK)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("read depth over the genome")
    ax.set_ylabel("fraction of genome covered")
    ax.set_title("A  genomes separate from conserved fragments", fontsize=8,
                 loc="left", weight="bold")
    ax.legend(fontsize=5.6, loc="lower right", frameon=False)
    ax.text(0.03, 0.95, "filled = real sample\nopen = synthetic",
            transform=ax.transAxes, fontsize=5.8, va="top", color=MUTED)


def panel_lod(ax, validation: dict) -> None:
    counts: dict[int, list[bool]] = {}
    per_taxon: dict[str, dict[int, bool]] = {}
    for row in validation["per_sample"]:
        called = set(row["variants"]["full"]["called"])
        for taxon, n in row["truth"].items():
            counts.setdefault(n, []).append(taxon in called)
            per_taxon.setdefault(taxon, {})[n] = taxon in called

    levels = sorted(counts)
    rate = [100 * sum(counts[n]) / len(counts[n]) for n in levels]
    ax.plot(levels, rate, "-o", color=ACCENT, lw=1.3, ms=4, zorder=3)
    for n, r in zip(levels, rate):
        ax.annotate(f"{r:.0f}%", (n, r), fontsize=5.8,
                    xytext=(0, 6), textcoords="offset points", ha="center")
    ax.set_xscale("log")
    ax.set_xticks(levels)
    ax.set_xticklabels([str(n) for n in levels])
    ax.set_ylim(-6, 112)
    ax.set_xlabel("pathogen reads spiked into ~200,000 background reads")
    ax.set_ylabel("detected (%)")
    ax.set_title("B  limit of detection", fontsize=8, loc="left", weight="bold")
    ax.grid(axis="y", lw=0.4, color="#e6e6e6")
    ax.set_axisbelow(True)


LABELS = {
    "full": "full rule",
    "no_spread_rule": "without window spread",
    "no_evenness_rule": "without evenness",
    "count_only": "read count only",
    "no_entropy_filter": "without complexity filter",
    "lenient_identity": "identity ≥ 70%",
    "mapq_style_single_best": "arbitrary tie-breaking",
}


def panel_ablation(ax, validation: dict, real: dict | None = None) -> None:
    names = [n for n in LABELS if n in validation["outcomes"]]
    fp = [validation["outcomes"][n]["false_positive"] for n in names]
    fn = [validation["outcomes"][n]["false_negative"] for n in names]
    y = range(len(names))
    ax.barh([i + 0.2 for i in y], fp, height=0.38, color=WARN,
            label="false positives")
    ax.barh([i - 0.2 for i in y], fn, height=0.38, color=MUTED,
            label="false negatives")
    span = max(max(fp), max(fn), 1)
    for i, (a, b) in enumerate(zip(fp, fn)):
        if a:
            ax.text(a + span * 0.015, i + 0.2, str(a), va="center", fontsize=5.8)
        if b:
            ax.text(b + span * 0.015, i - 0.2, str(b), va="center", fontsize=5.8)

    # Mark the variants that also change the answer on the real samples,
    # which is a different and harder test than the synthetic one.
    if real:
        base = {
            (s, t)
            for s, taxa in real.get("full", {}).get("by_sample", {}).items()
            for t in taxa
        }
        for i, name in enumerate(names):
            pairs = {
                (s, t)
                for s, taxa in real.get(name, {}).get("by_sample", {}).items()
                for t in taxa
            }
            extra = len(pairs - base)
            if extra:
                ax.text(span * 1.16, i, f"+{extra} on real data",
                        fontsize=5.6, color=WARN, va="center", style="italic")

    ax.set_yticks(list(y))
    ax.set_yticklabels([LABELS[n] for n in names], fontsize=6.4)
    ax.invert_yaxis()
    ax.set_xlim(0, span * 1.45)
    ax.set_xlabel("wrong calls over 63 synthetic samples")
    ax.set_title("C  every part of the rule earns its place", fontsize=8,
                 loc="left", weight="bold")
    ax.legend(fontsize=5.8, frameon=False, loc="lower right")
    ax.grid(axis="x", lw=0.4, color="#e6e6e6")
    ax.set_axisbelow(True)


def panel_profiles(ax, profiles: dict) -> None:
    """Depth along the genome for one true and one rejected detection."""
    order = [k for k in ("fluB", "rhinovirus") if k in profiles]
    colours = {"fluB": GOOD, "rhinovirus": WARN}
    for i, key in enumerate(order):
        depth, length, label = profiles[key]
        offset = i
        scaled = [offset + 0.86 * d / max(max(depth), 1) for d in depth]
        # The x axis is the genome as a fraction of its length, so bin
        # indices are divided by the number of bins, not by the length.
        xs = [b / len(depth) for b in range(len(depth))]
        ax.fill_between(xs, offset, scaled, color=colours[key], lw=0,
                        alpha=0.85)
        ax.axhline(offset, color=INK, lw=0.6)
        ax.text(0.01, offset + 0.62, label, fontsize=6.4, color=INK)
    ax.set_yticks([])
    ax.set_xlim(0, 1)
    ax.set_ylim(-0.1, len(order))
    ax.set_xlabel("position along the genome")
    ax.set_title("D  the same evidence, told apart by shape", fontsize=8,
                 loc="left", weight="bold")
    for spine in ("left",):
        ax.spines[spine].set_visible(False)


def coverage_profile(bam: str, accession: str, bins: int = 400):
    """Binned read depth along one reference, read straight from the BAM."""
    import pysam

    with pysam.AlignmentFile(bam, "rb") as handle:
        length = handle.get_reference_length(accession)
        depth = [0.0] * bins
        for aln in handle.fetch(accession):
            if aln.is_unmapped:
                continue
            start, end = aln.reference_start, aln.reference_end or 0
            for b in range(int(start * bins / length),
                           min(bins, int(end * bins / length) + 1)):
                depth[b] += 1
    return depth, length


def draw_results(path: str, results_dir: str) -> None:
    with open(os.path.join(results_dir, "screen.json")) as fh:
        screen = json.load(fh)
    validation = None
    vpath = os.path.join(results_dir, "validation.json")
    if os.path.exists(vpath):
        with open(vpath) as fh:
            validation = json.load(fh)
    real = None
    rpath = os.path.join(results_dir, "real_variants.json")
    if os.path.exists(rpath):
        with open(rpath) as fh:
            real = json.load(fh)

    profiles = {}
    for sample, accession, key, label in (
        ("SRR35914433", "NC_002207.1", "fluB",
         "influenza B, called present — covered throughout"),
        ("SRR35914461", "NC_001617.1", "rhinovirus",
         "rhinovirus, rejected — 362 reads stacked on conserved islands"),
    ):
        bam = os.path.join("work", f"{sample}.bwa.bam")
        if os.path.exists(bam):
            try:
                depth, length = coverage_profile(bam, accession)
                profiles[key] = (depth, length, label)
            except (ValueError, KeyError):
                pass

    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.6))
    panel_decision(axes[0][0], _collect_points(screen, validation),
                   DetectionRule())
    if validation:
        panel_lod(axes[0][1], validation)
        panel_ablation(axes[1][0], validation, real)
    else:
        for ax in (axes[0][1], axes[1][0]):
            ax.axis("off")
            ax.text(0.5, 0.5, "run `pipeline.py validate` first",
                    ha="center", fontsize=7, color=MUTED)
    if profiles:
        panel_profiles(axes[1][1], profiles)
    else:
        axes[1][1].axis("off")

    fig.suptitle("Screening 15 nasopharyngeal swab runs against a 17-taxon panel",
                 fontsize=9.5, weight="bold", x=0.02, ha="left", y=0.995)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(path, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main(results_dir: str = "results") -> None:
    os.makedirs(results_dir, exist_ok=True)
    logic = os.path.join(results_dir, "logic.png")
    results = os.path.join(results_dir, "results.png")
    draw_logic(logic)
    draw_results(results, results_dir)
    print(f"wrote {logic}\nwrote {results}")


if __name__ == "__main__":
    main()
