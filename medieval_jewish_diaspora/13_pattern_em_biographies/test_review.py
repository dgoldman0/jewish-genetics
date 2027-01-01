"""Regression tests for the Study 13 review. Run from the study directory."""
from decimal import Decimal
import unittest

from review import eligibility, verify_review


class CarrierRule(unittest.TestCase):
    def test_frequency_threshold_cannot_supply_a_person(self):
        for value in ("0.015", "0.01536", "1"):
            self.assertEqual(eligibility(0, Decimal(value)), "frequency_only")

    def test_one_person_suffices_below_frequency_threshold(self):
        self.assertEqual(eligibility(1, Decimal("0.01497")), "primary")

    def test_below_both_thresholds(self):
        self.assertEqual(eligibility(0, Decimal("0.01499")), "outside_export_rule")

    def test_missing_and_invalid_values(self):
        for count, value in ((-1, "0"), (44, "0"), (0, "NaN"), (1, "1.1")):
            with self.assertRaises(ValueError):
                eligibility(count, Decimal(value))

    def test_archived_rows(self):
        verify_review()


if __name__ == "__main__":
    unittest.main()
