"""Tests for the helpers in prepare_ena_metadata.py.

Run from this directory: pixi run python -m unittest
"""
import unittest

import polars as pl
from polars.testing import assert_frame_equal

from prepare_ena_metadata import (
    UNKNOWN_SOFTWARE, ncbi_lineage, read_excluded, resolve_accessions, software_strings, split_unsubmitted, unresolved_accessions,
)

CHECK = pl.DataFrame({
    "local_sample_id": ["A.1", "A.1", "A.2", "A.3"],
    "run_accession": ["SRR2", "SRR1", "SRR3", ""],
})


def assertDataFrameEqual(a, b):
    assert_frame_equal(a, b, check_dtypes=False, check_row_order=False)


class TestResolveAccessions(unittest.TestCase):
    def test_local_ids_replaced_and_runs_pass_through(self):
        g = pl.DataFrame({"genome": ["g1", "g2"], "SampleIDs__": ["A.1,SRR9,A.2", "ERR5"]})
        out = resolve_accessions(g, CHECK).select("genome", "accessions")
        assertDataFrameEqual(out, pl.DataFrame({
            "genome": ["g1", "g2"], "accessions": ["SRR1,SRR2,SRR9,SRR3", "ERR5"],
        }))

    def test_alias_samples_with_same_run_are_deduplicated(self):
        check = pl.DataFrame({"local_sample_id": ["A", "B"], "run_accession": ["SRR1", "SRR1"]})
        g = pl.DataFrame({"genome": ["g1"], "SampleIDs__": ["A,B"]})
        self.assertEqual(resolve_accessions(g, check)["accessions"].to_list(), ["SRR1"])

    def test_sample_without_run_is_detected(self):
        g = pl.DataFrame({"genome": ["g1"], "SampleIDs__": ["A.1,A.3"]})
        assertDataFrameEqual(
            unresolved_accessions(resolve_accessions(g, CHECK)),
            pl.DataFrame({"genome": ["g1"], "unresolved": [["A.3"]]}),
        )

    def test_all_resolved_gives_empty(self):
        g = pl.DataFrame({"genome": ["g1"], "SampleIDs__": ["A.1,SRR9"]})
        self.assertEqual(unresolved_accessions(resolve_accessions(g, CHECK)).height, 0)


class TestSplitUnsubmitted(unittest.TestCase):
    def test_genomes_using_unsubmitted_samples_are_skipped(self):
        g = pl.DataFrame({"genome": ["g1", "g2", "g3"],
                          "SampleIDs__": ["A.1", "A.1,SHR.1", "SHR.2"]})
        bad = pl.DataFrame({"SampleID": ["SHR.1", "SHR.2"]})
        kept, skipped = split_unsubmitted(g, bad)
        self.assertEqual(kept["genome"].to_list(), ["g1"])
        self.assertEqual(sorted(skipped["genome_name"].to_list()), ["g2", "g3"])
        self.assertIn("SHR.1", skipped.filter(pl.col("genome_name") == "g2")["reason"][0])


class TestSoftwareStrings(unittest.TestCase):
    def test_known_and_unknown_magsets(self):
        g = pl.DataFrame({"genome": ["g1", "g2", "g3"], "magset": ["New_v3", "Old_v2", "New_v3"],
                          "assembler": ["metaspades", None, "metaspades"],
                          "binner": ["nonexistent", None, "metabat2"]})
        sets = pl.DataFrame({"magset": ["New_v3"], "software_set": ["binchicken_v1"]})
        sw = pl.DataFrame({"software": ["metaspades", "metabat2"],
                           "binchicken_v1": ["metaSPAdes;4.0.0;default", "MetaBAT2;2.15;default"]})
        out = software_strings(g, sets, sw).sort("genome")
        self.assertEqual(out["assembly_software"].to_list(),
                         ["metaSPAdes;4.0.0;default", UNKNOWN_SOFTWARE, "metaSPAdes;4.0.0;default"])
        self.assertEqual(out["binning_software"].to_list(),
                         [UNKNOWN_SOFTWARE, UNKNOWN_SOFTWARE, "MetaBAT2;2.15;default"])


class TestReadExcluded(unittest.TestCase):
    def test_paths_and_names(self):
        import os, tempfile
        with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as f:
            f.write("Emerge_MAGs_v2/SIPS/Palsa.None.R3.T0.1.156.fna\n\n3300037076_8\n")
        try:
            self.assertEqual(read_excluded(f.name), {"Palsa.None.R3.T0.1.156", "3300037076_8"})
        finally:
            os.unlink(f.name)


class TestNcbiLineage(unittest.TestCase):
    def test_vote_then_r232_then_r220(self):
        g = pl.DataFrame({
            "genome": ["a", "b", "c", "d"],
            "representative_95ANI": ["a", "a", "r2", "none"],
            "taxonomy": ["R220_a", "R220_b", "R220_c", "R220_d"],
        })
        out = ncbi_lineage(g, {"a": "NCBI_a"}, {"a": "R232_a", "r2": "R232_r2"})
        self.assertEqual(out["NCBI_lineage"].to_list(), ["NCBI_a", "NCBI_a", "R232_r2", "R220_d"])


if __name__ == "__main__":
    unittest.main()