"""Unit tests:  python -m unittest test_pathogen_detect -v

The tests that matter most are the ones about read assignment, because
that is where a plausible-looking bug would quietly inflate the results
instead of crashing.  Each of the three possible outcomes for a read
(unique, ambiguous within a family, discarded across families) is
constructed directly rather than hoped for from real data.

The end-to-end test builds a miniature sample from the real panel,
aligns it with the real mapper and checks the detector's verdict.  It is
skipped when bwa or samtools is absent so the rest of the suite still
runs.
"""

from __future__ import annotations

import os
import random
import shutil
import tempfile
import unittest

import assign
import detect
import mapping
import panel
import simulate

PANEL_FASTA = "data/panel.fasta"
HAVE_MAPPER = shutil.which("bwa") and shutil.which("samtools")
HAVE_PANEL = os.path.exists(PANEL_FASTA)


def hit(accession: str, score: int = 100, start: int = 0) -> assign.Hit:
    return assign.Hit(
        accession=accession,
        score=score,
        identity=0.98,
        query_fraction=1.0,
        ref_start=start,
        ref_end=start + 150,
    )


class TestSequenceUtilities(unittest.TestCase):
    def test_revcomp_is_an_involution(self):
        seq = "ACGTTGCAnnACGT".upper()
        self.assertEqual(simulate.revcomp(simulate.revcomp(seq)), seq)

    def test_revcomp_known_value(self):
        self.assertEqual(simulate.revcomp("AACGT"), "ACGTT")

    def test_entropy_separates_junk_from_real_sequence(self):
        poly_a = "A" * 150
        repeat = "AT" * 75
        rng = random.Random(0)
        random_seq = "".join(rng.choice("ACGT") for _ in range(150))
        self.assertLess(assign.sequence_entropy(poly_a), 0.1)
        self.assertLess(assign.sequence_entropy(repeat),
                        assign.Thresholds().min_entropy)
        self.assertGreater(assign.sequence_entropy(random_seq),
                           assign.Thresholds().min_entropy)

    def test_substitution_rate_equals_the_requested_divergence(self):
        # With indels switched off, positions correspond one to one and
        # the realised divergence can be measured exactly.
        rng = random.Random(1)
        original = "".join(rng.choice("ACGT") for _ in range(20_000))
        mutated = simulate.mutate(original, 0.02, rng, indel_fraction=0.0)
        self.assertEqual(len(mutated), len(original))
        differences = sum(1 for a, b in zip(original, mutated) if a != b)
        self.assertEqual(differences, int(0.02 * len(original)))

    def test_zero_divergence_is_the_identity(self):
        rng = random.Random(1)
        seq = "".join(rng.choice("ACGT") for _ in range(1000))
        self.assertEqual(simulate.mutate(seq, 0.0, rng), seq)

    def test_indels_change_the_length(self):
        rng = random.Random(2)
        original = "".join(rng.choice("ACGT") for _ in range(20_000))
        mutated = simulate.mutate(original, 0.02, rng, indel_fraction=0.5)
        self.assertNotEqual(len(mutated), len(original))
        # Insertions and deletions are equally likely, so the net length
        # change stays far below the substitution count.
        self.assertLess(abs(len(mutated) - len(original)), 0.01 * len(original))


class TestSimulation(unittest.TestCase):
    def test_reads_have_requested_length_and_count(self):
        rng = random.Random(2)
        genome = "".join(rng.choice("ACGT") for _ in range(5000))
        reads = simulate.simulate_reads(genome, 50, read_len=120,
                                        error_rate=0.0, rng=rng)
        self.assertEqual(len(reads), 50)
        for name, seq, qual in reads:
            self.assertEqual(len(seq), 120)
            self.assertEqual(len(qual), 120)

    def test_error_free_reads_are_substrings_of_the_genome(self):
        rng = random.Random(3)
        genome = "".join(rng.choice("ACGT") for _ in range(5000))
        for _, seq, _ in simulate.simulate_reads(genome, 30, read_len=100,
                                                 error_rate=0.0, rng=rng):
            forward = seq in genome
            reverse = simulate.revcomp(seq) in genome
            self.assertTrue(forward or reverse)

    def test_error_rate_introduces_mismatches(self):
        rng = random.Random(4)
        genome = "".join(rng.choice("ACGT") for _ in range(5000))
        reads = simulate.simulate_reads(genome, 200, read_len=100,
                                        error_rate=0.05, rng=rng)
        exact = sum(
            1 for _, seq, _ in reads
            if seq in genome or simulate.revcomp(seq) in genome
        )
        # At 5% per base over 100 bases, almost no read should be exact.
        self.assertLess(exact, 10)


class TestSampleNaming(unittest.TestCase):
    """Names derived from paths must not collide.

    An earlier version split the filename on its first dot.  Accessions
    contain dots, so three decoy samples differing only in spike count
    reduced to one name, shared a single BAM path, and were silently
    scored three times from the same alignment.
    """

    def test_common_read_file_names(self):
        self.assertEqual(mapping.sample_name("data/SRR35914471.fastq.gz"),
                         "SRR35914471")
        self.assertEqual(mapping.sample_name("x/sample.fq"), "sample")

    def test_mapper_tag_is_removed(self):
        self.assertEqual(mapping.sample_name("work/SRR1.bwa.bam"), "SRR1")
        self.assertEqual(mapping.sample_name("work/SRR1.bowtie2.bam"), "SRR1")

    def test_accession_dots_are_preserved(self):
        self.assertEqual(
            mapping.sample_name("work/sim/decoy_sars2_NC_014470.1_800.fastq.gz"),
            "decoy_sars2_NC_014470.1_800",
        )

    def test_doses_of_one_decoy_get_distinct_names(self):
        names = {
            mapping.sample_name(f"work/sim/decoy_sars2_NC_014470.1_{n}.fastq.gz")
            for n in (800, 5000, 30000)
        }
        self.assertEqual(len(names), 3)


class TestDecoysAndJunk(unittest.TestCase):
    """The parts that make the benchmark hard rather than flattering."""

    def test_junk_reads_fail_the_entropy_filter(self):
        rng = random.Random(7)
        threshold = assign.Thresholds().min_entropy
        for _, seq, _ in simulate.simulate_junk(40, rng=rng):
            self.assertLess(assign.sequence_entropy(seq), threshold)

    def test_no_decoy_is_also_a_panel_reference(self):
        # A decoy that was in the panel would be a true positive by
        # accident, which would silently weaken the benchmark.
        panel_accessions = set(panel.accession_to_taxon())
        for decoy in panel.DECOYS:
            self.assertNotIn(decoy.accession, panel_accessions)

    def test_every_decoy_names_a_real_panel_taxon(self):
        keys = {t.key for t in panel.PANEL}
        for decoy in panel.DECOYS:
            self.assertIn(decoy.resembles, keys)

    def test_decoy_reads_do_not_enter_the_truth_record(self):
        # The whole point of a decoy: it is in the sample, but the panel
        # taxon it resembles is genuinely absent.
        if not HAVE_PANEL or not os.path.exists("data/decoys.fasta"):
            self.skipTest("panel or decoy FASTA not downloaded")
        tmp = tempfile.mkdtemp(prefix="decoy_test_")
        try:
            info = simulate.build_sample(
                os.path.join(tmp, "s.fastq"), PANEL_FASTA,
                os.path.join(tmp, "empty.fastq"),
                [], background_reads=0,
                decoys=[simulate.Spike("NC_001490.1", 50, 0.0)],
                decoy_fasta="data/decoys.fasta", seed=3,
            )
        except FileNotFoundError:
            # build_sample needs a background file to exist; make one.
            open(os.path.join(tmp, "empty.fastq"), "w").close()
            info = simulate.build_sample(
                os.path.join(tmp, "s.fastq"), PANEL_FASTA,
                os.path.join(tmp, "empty.fastq"),
                [], background_reads=0,
                decoys=[simulate.Spike("NC_001490.1", 50, 0.0)],
                decoy_fasta="data/decoys.fasta", seed=3,
            )
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        self.assertEqual(info["truth"], {})
        self.assertEqual(info["decoys"], {"NC_001490.1": 50})


class TestAssignment(unittest.TestCase):
    """The three possible fates of a read."""

    def test_single_reference_is_unique(self):
        result = assign.assign_read([hit("NC_045512.2")], assign.Thresholds())
        self.assertEqual(result, ("sars2", "unique"))

    def test_several_segments_of_one_taxon_are_still_unique(self):
        # Influenza A is eight separate sequences but one answer.
        hits = [hit("NC_026431.1"), hit("NC_026435.1", score=98)]
        result = assign.assign_read(hits, assign.Thresholds())
        self.assertEqual(result, ("fluA", "unique"))

    def test_clear_winner_beats_a_distant_relative(self):
        # RSV A wins by more than the score margin, so RSV B is ignored.
        hits = [hit("NC_001803.1", score=140), hit("NC_001781.1", score=90)]
        result = assign.assign_read(hits, assign.Thresholds())
        self.assertEqual(result, ("rsvA", "unique"))

    def test_tie_within_a_family_is_ambiguous(self):
        hits = [hit("NC_001803.1", score=140), hit("NC_001781.1", score=138)]
        taxa, status = assign.assign_read(hits, assign.Thresholds())
        self.assertEqual(status, "ambiguous")
        self.assertEqual(set(taxa), {"rsvA", "rsvB"})

    def test_tie_across_families_is_discarded(self):
        # A read aligning equally well to a coronavirus and a picornavirus
        # is not evidence for either.
        hits = [hit("NC_045512.2", score=120), hit("NC_001617.1", score=120)]
        self.assertIsNone(assign.assign_read(hits, assign.Thresholds()))

    def test_no_hits_gives_no_assignment(self):
        self.assertIsNone(assign.assign_read([], assign.Thresholds()))

    def test_score_margin_controls_tie_breaking(self):
        hits = [hit("NC_001803.1", score=140), hit("NC_001781.1", score=135)]
        # With no margin the better score wins outright.
        strict = assign.assign_read(hits, assign.Thresholds(score_margin=0))
        self.assertEqual(strict, ("rsvA", "unique"))
        # With a generous margin the two become indistinguishable.
        loose = assign.assign_read(hits, assign.Thresholds(score_margin=20))
        self.assertEqual(loose[1], "ambiguous")


class TestCoverageArithmetic(unittest.TestCase):
    def test_overlapping_intervals_are_merged(self):
        intervals = [(0, 100), (50, 150), (400, 500)]
        self.assertEqual(detect._covered_bases(intervals, 1000), 250)

    def test_intervals_are_clipped_to_the_genome(self):
        self.assertEqual(detect._covered_bases([(900, 1200)], 1000), 100)

    def test_identical_intervals_count_once(self):
        intervals = [(10, 60)] * 25
        self.assertEqual(detect._covered_bases(intervals, 1000), 50)


class TestDetectionRule(unittest.TestCase):
    """The evenness test is what separates a genome from a conserved spot."""

    def _call(self, intervals, accession="NC_001617.1", length=7152, rule=None):
        counts = assign.AssignmentCounts(unique=len(intervals))
        for start, end in intervals:
            counts.add_interval(accession, start, end)
        counts.identities = [0.97] * len(intervals)
        return detect.evaluate_taxon(
            "rhinovirus", counts, {accession: length}, 1_000_000,
            rule or detect.DetectionRule(),
        )

    def test_scattered_reads_are_called_present(self):
        rng = random.Random(5)
        intervals = [
            (p, p + 150) for p in rng.sample(range(7000), 60)
        ]
        call = self._call(intervals)
        self.assertTrue(call.present, call.reason)
        self.assertGreater(call.evenness, 0.5)

    def test_reads_stacked_on_one_spot_are_rejected(self):
        # Same number of reads, all in a 200 bp window.
        rng = random.Random(6)
        intervals = [(300 + rng.randrange(50), 450 + rng.randrange(50))
                     for _ in range(60)]
        call = self._call(intervals)
        self.assertFalse(call.present)
        self.assertIn("clustered", call.reason)

    def test_too_few_reads_is_rejected_however_clean(self):
        intervals = [(p, p + 150) for p in (100, 2000, 5000)]
        call = self._call(intervals)
        self.assertFalse(call.present)
        self.assertIn("unique reads", call.reason)

    def test_evenness_matches_the_lander_waterman_expectation(self):
        # Full, even coverage at depth ~1 should give breadth near 1-1/e.
        intervals = [(p, p + 150) for p in range(0, 7000, 150)]
        call = self._call(intervals)
        self.assertAlmostEqual(call.mean_depth, 1.0, delta=0.15)
        self.assertGreater(call.evenness, 1.0)


class TestPanel(unittest.TestCase):
    def test_every_accession_maps_back_to_one_taxon(self):
        mapping = panel.accession_to_taxon()
        total = sum(len(t.accessions) for t in panel.PANEL)
        self.assertEqual(len(mapping), total)

    def test_taxon_keys_are_unique(self):
        keys = [t.key for t in panel.PANEL]
        self.assertEqual(len(keys), len(set(keys)))

    @unittest.skipUnless(HAVE_PANEL, "panel FASTA not downloaded")
    def test_panel_fasta_contains_every_reference(self):
        seqs = panel.read_fasta(PANEL_FASTA)
        for taxon in panel.PANEL:
            for accession in taxon.accessions:
                self.assertIn(accession, seqs)
                # The shortest reference is an influenza segment of 982 bp.
                self.assertGreater(len(seqs[accession]), 500)


@unittest.skipUnless(HAVE_MAPPER and HAVE_PANEL, "needs bwa, samtools and panel")
class TestEndToEnd(unittest.TestCase):
    """One spiked taxon in, one call out."""

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp(prefix="pathogen_test_")
        panel.index_panel(PANEL_FASTA, mapper="bwa")
        genomes = panel.read_fasta(PANEL_FASTA)
        rng = random.Random(11)
        # 400 reads of RSV A, diverged by 2%, plus random-sequence noise
        # standing in for host background.
        reads = simulate.simulate_reads(
            simulate.mutate(genomes["NC_001803.1"], 0.02, rng),
            400, read_len=150, rng=rng, name_prefix="sim|rsvA|NC_001803.1",
        )
        noise = [
            (f"bkg|{i}", "".join(rng.choice("ACGT") for _ in range(150)),
             "I" * 150)
            for i in range(4000)
        ]
        cls.total = len(reads) + len(noise)
        cls.fastq = os.path.join(cls.tmp, "sample.fastq")
        simulate.write_fastq(cls.fastq, reads + noise)
        from mapping import map_reads

        cls.bam = map_reads(cls.fastq, PANEL_FASTA,
                            os.path.join(cls.tmp, "sample.bam"), threads=2)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_the_spiked_taxon_is_the_only_one_called(self):
        counts, stats = assign.assign_bam(self.bam)
        calls = detect.detect(counts, PANEL_FASTA, self.total)
        present = [c.taxon for c in calls if c.present]
        self.assertEqual(present, ["rsvA"])

    def test_most_spiked_reads_are_recovered(self):
        counts, _ = assign.assign_bam(self.bam)
        self.assertGreater(counts["rsvA"].unique, 350)

    def test_read_names_confirm_the_assignment(self):
        # The truth is encoded in the read name, so assignment can be
        # checked read by read rather than only in aggregate.
        import pysam

        wrong = 0
        with pysam.AlignmentFile(self.bam, "rb") as bam:
            seen: dict[str, bool] = {}
            for aln in bam.fetch(until_eof=True):
                origin = aln.query_name.split("|")[0]
                if origin != "sim":
                    continue
                expected = aln.query_name.split("|")[2]
                seen.setdefault(aln.query_name, False)
                if aln.reference_name == expected:
                    seen[aln.query_name] = True
            wrong = sum(1 for ok in seen.values() if not ok)
        self.assertEqual(wrong, 0, f"{wrong} spiked reads never hit their source")


if __name__ == "__main__":
    unittest.main(verbosity=2)
