"""Synthetic checks for design and probe-specificity safeguards."""

import gzip
import tempfile
import unittest
from pathlib import Path

from atg_atlas.geo import Sample
from atg_atlas.replication_metadata import crohn, gbm
from atg_atlas.replication_probes import COMPLEMENT, scan


class ReplicationTest(unittest.TestCase):
    def test_exact_reverse_and_one_substitution_offtarget(self):
        seq = b"CAGGCAAAGTCTTTTTTGGCTGTGGCTGGAATAAATCATTTATTACTTGGGAGTCCCATT"
        reverse = seq.translate(COMPLEMENT)[::-1]
        one_off = b"A" + seq[1:]
        with tempfile.TemporaryDirectory() as work:
            path = Path(work) / "synthetic.fa.gz"
            with gzip.open(path, "wb") as handle:
                handle.write(b">a gene:ENSG001\n" + reverse + b"\n>b gene:ENSG002\n" + one_off + b"\n")
            exact, near = scan(path, [("probe", "synthetic", seq)])
        self.assertEqual(exact["probe"], {"ENSG001"})
        self.assertEqual(near["probe"], {"ENSG002"})

    def test_gbm_shared_demographics_trigger_review_not_donor_assignment(self):
        fields = {"tissue": "brain", "age at diagnosis": "50.04", "gender": "female"}
        rows = gbm([Sample("GSM1", "glioma 1", {**fields, "histology": "gbm (grade iv)"}),
                    Sample("GSM2", "glioma 2", {**fields, "histology": "a (grade ii)"}),
                    Sample("GSM3", "control 3", {"tissue": "brain", "histology": "control"})])
        self.assertEqual(rows[0][-1], "possible_repeat_demographic_profile")
        self.assertEqual(rows[1][-1], "historical_brain_comparison")

    def test_crohn_matches_subsite_deduplicates_and_requires_overlap(self):
        def record(num, key, group, batch, site="ascending/descending colon"):
            diagnosis = "crohn's disease" if group == "case" else "healthy control"
            inflammation = "inflamed" if group == "case" else "uninflamed"
            return Sample(f"GSM{num}", f"{key}_group {site}", {"tissue": "colon", "diagnosis": diagnosis,
                          "inflammation": inflammation, "batch": batch})
        rows = crohn([record(1, 1, "case", "1"), record(2, 1, "case", "1"),
                      record(3, 3, "control", "1"), record(4, 4, "case", "2"),
                      record(5, 5, "control", "2", "sigmoid colon")])
        self.assertEqual({row[0] for row in rows if row[4]}, {"GSM1", "GSM3"})
