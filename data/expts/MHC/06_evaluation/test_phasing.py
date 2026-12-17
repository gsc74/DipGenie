#!/usr/bin/env python3
"""Regression checks for the manuscript's Hamming error definition."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from phasing_metrics import hamming_error


class HammingErrorTests(unittest.TestCase):
    def score(self, first, second, **kwargs):
        return hamming_error(dict(hapmer_counts={'1': first, '2': second}, **kwargs))

    def test_same_majority_parent(self):
        # The two haplotypes need not be assigned opposite majority parents.
        score = self.score([90, 10], [60, 40])
        self.assertEqual((score['numerator'], score['denominator']), (50, 200))
        self.assertEqual(score['percent'], 25)

    def test_opposite_majority_parents(self):
        self.assertEqual(self.score([90, 10], [20, 80])['percent'], 15)

    def test_counts_are_pooled_before_orientation(self):
        # Two pure 50-marker contigs of opposite parental origin on each
        # haplotype have zero per-contig error but 50% per-haplotype error.
        self.assertEqual(self.score([50, 50], [50, 50])['percent'], 50)

    def test_parent_and_haplotype_labels_do_not_change_error(self):
        self.assertEqual(self.score([10, 90], [80, 20])['percent'], 15)
        self.assertEqual(self.score([20, 80], [90, 10])['percent'], 15)

    def test_missing_evidence_and_unevaluable_pairs(self):
        self.assertIsNone(self.score([0, 0], [0, 0])['percent'])
        self.assertIsNone(self.score([90, 10], [90, 10],
                          phase_status='NO_DISTINGUISHABLE_DIPLOID_PAIR')['percent'])
        self.assertIsNone(self.score([90, 10], [20, 80],
                          global_orientation_evaluable=False)['percent'])

    def test_invalid_counts(self):
        for first in ([-1, 10], [1.5, 10], [1]):
            with self.assertRaises(ValueError):
                self.score(first, [20, 80])


if __name__ == '__main__':
    unittest.main()
