import io
import unittest
from pathlib import Path


class GeoAuditTest(unittest.TestCase):
    def test_two_color_ad_uses_disease_status_from_test_channel(self):
        from atg_atlas.geo import samples, classify
        soft = io.StringIO("^SAMPLE = GSM1\n!Sample_characteristics_ch1 = sample type: pooled reference\n"
                           "!Sample_characteristics_ch2 = disease status: Alzheimer's disease\n")
        self.assertEqual(classify("GSE33000", next(samples(soft))).status, "case")

    def test_curated_gbm_label_and_explicit_sensitivity(self):
        from atg_atlas.geo import samples, subsets, classify
        soft = io.StringIO("^SAMPLE = GSM1\n!Sample_title = example\n"
                           "!Sample_characteristics_ch1 = Histopathological diagnostic: \n"
                           "^SAMPLE = GSM2\n!Sample_characteristics_ch1 = histopathological diagnostic: non-tumor\n")
        gds = io.StringIO("^SUBSET = one\n!subset_description = glioblastomas\n!subset_sample_id = GSM1\n"
                          "^SUBSET = two\n!subset_description = non-tumor\n!subset_sample_id = GSM2\n!dataset_table_begin\n")
        parsed = list(samples(soft))
        self.assertEqual([x.accession for x in parsed], ["GSM1", "GSM2"])
        mapping = subsets(gds)
        self.assertEqual(classify("GSE4290", parsed[0], mapping).status, "case")
        self.assertFalse(classify("GSE4290", parsed[0], mapping).explicit_label)
        self.assertEqual(classify("GSE4290", parsed[1], mapping).status, "control")

    def test_crohns_excludes_post_infliximab_and_ileum(self):
        from atg_atlas.geo import Sample, classify
        data = {"disease": "CD", "tissue": "colon", "before or after first infliximab treatment": "after first infliximab treatment"}
        self.assertEqual(classify("GSE16879", Sample("GSM1", "Synthetic", data)).status, "excluded")
        data["before or after first infliximab treatment"] = "before first infliximab treatment"
        self.assertEqual(classify("GSE16879", Sample("GSM1", "Synthetic", data)).status, "case")
        data["tissue"] = "ileum"
        self.assertEqual(classify("GSE16879", Sample("GSM1", "Synthetic", data)).status, "excluded")

    def test_nominal_mapping_is_not_a_sequence_verified_measurement(self):
        from atg_atlas.geo import platform_candidates, coverage
        soft = io.StringIO("!platform_table_begin\nID\tORF\tEntrezGeneID\n1\tULK1\t8408\n"
                           "2\tULK2\t9706\n!platform_table_end\n")
        by_gene = platform_candidates(soft)
        rows = list(coverage("GPL4372", by_gene, ["ULK1", "ULK2", "BECN2"]))
        self.assertEqual([r[2] for r in rows], [1, 1, 0])
        self.assertEqual([r[-1] for r in rows], ["nominal_only", "nominal_only", "no_nominal_match"])
        self.assertEqual(rows[0][3], "1")
