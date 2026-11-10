"""Tests for the candidate-name generators in search_ena_stordalen_runs.py (offline)."""
import unittest

from search_ena_stordalen_runs import candidates, squash


class TestCandidates(unittest.TestCase):
    def has(self, local_id, name, **kw):
        self.assertIn(squash(name), {squash(c) for c in candidates(local_id, **kw)})

    def test_main_autochamber_jgi_title(self):
        self.has("MainAutochamber.201807_P_1_1to5", "718 P1 1-5")

    def test_main_autochamber_smd_titles(self):
        self.has("MainAutochamber.201107_E_1_21to24", "711 E-1-D")
        self.has("MainAutochamber.201207_P_3_1to4", "712P3S")

    def test_month_less_2018_id(self):
        self.has("MainAutochamber.2018_E_1_10to14", "718 E1 10-14")

    def test_lake_sediment(self):
        self.has("LakeSediment.2014_IHSL_1_24", "2014 IH-SL_24cm")
        self.has("LakeSediment.2015_IHHC7_1_12", "2015 IH-HC-7_12cm")

    def test_avni_transect(self):
        self.has("MalhotraTransect.201807_AvCeP_1_10to14", "718 AvC-P1(1) 10-14")
        self.has("MalhotraTransect.201907_AvCeP_1_20to24", "719 AvC-P(1) 20-24")

    def test_minus_sign_kept(self):
        self.assertNotEqual(squash("C.F.S.T-25"), squash("C.F.S.T25"))

    def test_sip(self):
        self.has("201610_SIP_0to5.Bog_Labelled_R1_T1_F2", "I_Bog_E1_2",
                 sip_names={"201610_SIP_0to5.Bog_Labelled_R1_T1_F2": "I_Bog_E1_2"})


if __name__ == "__main__":
    unittest.main()
