#!/usr/bin/env python3

import unittest
import polars as pl
from polars.testing import assert_frame_equal
from taxonomy_naming_inputs import pipeline, v4_novel_reps


class Tests(unittest.TestCase):
    def assertDataFrameEqual(self, a, b):
        assert_frame_equal(a, b, check_dtype=False, check_row_order=False)

    def test_novel_reps(self):
        meta = pl.DataFrame({
            "genome": ["a", "b", "c", "d", "e_euk", "f"],
            "genome_path": ["./a.fna", "./b.fna", "./c.fna", "./d.fna", "./e.fna", "./f.fna"],
            "representative_95ANI": ["a", "b", "c", "a", "e_euk", "f"],
            "completeness": [90.0, 80.0, 70.0, 99.0, 90.0, 85.0],
            "contamination": [1.0, 2.0, 3.0, 0.0, 1.0, 1.0],
        })
        hits = pl.DataFrame({
            "query": ["a", "b", "c", "f"],
            "ani_class": [">= 95% (same species)", "90-95%", "no hit >= 80%", ">= 95% (same species)"],
        })
        out = v4_novel_reps(meta, hits)
        self.assertEqual(sorted(out["genome"].to_list()), ["b", "c"])

    def test_novel_reps_missing_hit_is_novel(self):
        meta = pl.DataFrame({"genome": ["a"], "genome_path": ["./a.fna"], "representative_95ANI": ["a"],
                             "completeness": [90.0], "contamination": [1.0]})
        hits = pl.DataFrame({"query": [], "ani_class": []}, schema={"query": str, "ani_class": str})
        self.assertEqual(v4_novel_reps(meta, hits).height, 1)

    def test_pipeline_domains_and_exclusions(self):
        v4 = pl.DataFrame({"genome": ["v1", "v2", "v3"], "fasta": ["/v1.fna", "/v2.fna", "/v3.fna"]})
        cls = pl.DataFrame({"user_genome": ["v1", "v2", "v3"],
                            "classification": ["d__Archaea;p__X", "d__Bacteria;p__Y", "Unclassified Bacteria"]})
        globdb = pl.DataFrame({"ID": ["g1", "g2", "SPIREOTU_00497962"], "fasta": ["/g1.fa.gz", "/g2.fa.gz", "/s.fa.gz"],
                               "domain_text": ["d__Archaea", "d__Bacteria", "d__Bacteria"]})
        nest_reps = pl.DataFrame({"fasta": ["/n1.fna", "/n2.fna", "/n3.fna"]})
        nest_meta = pl.DataFrame({"genome": ["n1", "n2", "n3"],
                                  "taxonomy": ["d__Archaea;p__A", "d__Bacteria;p__B", "Unclassified"]})
        arc = pipeline("archaea", v4, cls, globdb, nest_reps, nest_meta)
        self.assertEqual(sorted(arc["genome"].to_list()), ["g1", "n1", "v1"])
        bac = pipeline("bacteria", v4, cls, globdb, nest_reps, nest_meta)
        self.assertEqual(sorted(bac["genome"].to_list()), ["g2", "n2", "v2", "v3"])


if __name__ == "__main__":
    unittest.main()
