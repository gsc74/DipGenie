#!/usr/bin/env python3
"""Check clipping, gaps, thresholds, and diploid gene-copy matching."""
import unittest

from gene_metrics import assign_copies, parse_alignment, summarize, summarize_pairs


def alignment(cigar, qlen, qs, qe, tlen, ts, te, matches, columns):
    return parse_alignment(f'q\t{qlen}\t{qs}\t{qe}\t+\tt\t{tlen}\t{ts}\t{te}\t{matches}\t{columns}\t60\tcg:Z:{cigar}')


class GeneMetricsTests(unittest.TestCase):
    def test_perfect_partial_is_not_complete(self):
        value = alignment('900=', 900, 0, 900, 1000, 50, 950, 900, 900)
        self.assertEqual(value['identity_percent'], 100)
        self.assertEqual(value['truth_aligned_percent'], 90)
        self.assertFalse(value['full_length'])

    def test_terminal_extra_sequence_is_not_complete(self):
        value = alignment('1000=', 1100, 50, 1050, 1000, 0, 1000, 1000, 1000)
        self.assertEqual(value['truth_aligned_percent'], 100)
        self.assertFalse(value['full_length'])

    def test_threshold_and_deletion(self):
        value = alignment('500=1D499=', 999, 0, 999, 1000, 0, 1000, 999, 1000)
        self.assertTrue(value['identity_ge_99_9'])
        self.assertTrue(value['full_length'])
        self.assertFalse(value['perfect_identity'])
        self.assertEqual(value['identity_percent'], 99.9)
        lower = alignment('500=2D498=', 998, 0, 998, 1000, 0, 1000, 998, 1000)
        self.assertFalse(lower['identity_ge_99_9'])

    def test_insertion_length_ratio(self):
        value = alignment('500=2I500=', 1002, 0, 1002, 1000, 0, 1000, 1000, 1002)
        self.assertAlmostEqual(value['alignment_length_ratio'], 1.002)
        self.assertTrue(value['full_length'])

    def test_one_predicted_copy_cannot_cover_both_truth_copies(self):
        truth = [dict(key='m', gene='HLA-A'), dict(key='p', gene='HLA-A')]
        predicted = [dict(key='q', gene='HLA-A')]
        value = alignment('1000=', 1000, 0, 1000, 1000, 0, 1000, 1000, 1000)
        paired, extra = assign_copies(truth, predicted, {('m', 'q'): value, ('p', 'q'): value})
        result = summarize(paired)
        self.assertEqual(result['counts']['identity_ge_99_9'], 1)
        self.assertEqual(result['counts']['no_aligned_call'], 1)
        self.assertEqual(result['percent']['identity_ge_99_9'], 50)
        self.assertFalse(extra)

    def test_choose_swapped_pairing(self):
        truth = [dict(key='m', gene='HLA-A'), dict(key='p', gene='HLA-A')]
        predicted = [dict(key='1', gene='HLA-A'), dict(key='2', gene='HLA-A')]
        weights = {('m', '1'): 98, ('m', '2'): 100, ('p', '1'): 100, ('p', '2'): 98}
        vals = {k: alignment(f'{v*10}={1000-v*10}X' if v < 100 else '1000=',
                            1000, 0, 1000, 1000, 0, 1000, v*10, 1000)
                for k, v in weights.items()}
        paired, _ = assign_copies(truth, predicted, vals)
        self.assertEqual([r['predicted']['key'] for r in paired], ['2', '1'])

    def test_identity_ties_prefer_full_gene_sequences(self):
        truth = [dict(key='m', gene='HLA-A'), dict(key='p', gene='HLA-A')]
        predicted = [dict(key='1', gene='HLA-A'), dict(key='2', gene='HLA-A')]
        full = alignment('1000=', 1000, 0, 1000, 1000, 0, 1000, 1000, 1000)
        partial = alignment('900=', 900, 0, 900, 1000, 50, 950, 900, 900)
        paired, _ = assign_copies(truth, predicted, {('m', '1'): partial, ('m', '2'): full,
                                                   ('p', '1'): full, ('p', '2'): partial})
        self.assertEqual([r['predicted']['key'] for r in paired], ['2', '1'])
        self.assertEqual(summarize(paired)['counts']['full_length_ge_99_9'], 2)

    def test_empty_predictions(self):
        paired, extra = assign_copies([dict(key='m', gene='HLA-A')], [], {})
        self.assertEqual(summarize(paired)['counts']['no_aligned_call'], 1)
        self.assertFalse(extra)

    def paired_records(self, second):
        perfect = alignment('1000=', 1000, 0, 1000, 1000, 0, 1000, 1000, 1000)
        return [dict(gene='HLA-A', truth=dict(haplotype=parent),
                     predicted=dict(key=str(i)) if value else None, alignment=value)
                for i, (parent, value) in enumerate((('MATERNAL', perfect), ('PATERNAL', second)))]

    def test_one_passing_copy_is_not_a_passing_pair(self):
        lower = alignment('998=2X', 1000, 0, 1000, 1000, 0, 1000, 998, 1000)
        records = self.paired_records(lower)
        self.assertEqual(summarize(records)['percent']['identity_ge_99_9'], 50)
        self.assertEqual(summarize_pairs(records)['percent']['identity_ge_99_9'], 0)

    def test_missing_copy_remains_in_pair_denominator(self):
        result = summarize_pairs(self.paired_records(None))
        self.assertEqual(result['denominator'], 1)
        self.assertEqual(result['counts']['identity_ge_99_9'], 0)

    def test_pair_identity_and_full_length_are_distinct(self):
        partial = alignment('900=', 900, 0, 900, 1000, 50, 950, 900, 900)
        result = summarize_pairs(self.paired_records(partial))
        self.assertEqual(result['counts']['identity_ge_99_9'], 1)
        self.assertEqual(result['counts']['perfect_identity'], 1)
        self.assertEqual(result['counts']['full_length_ge_99_9'], 0)

    def test_singleton_is_excluded_only_from_pair_denominator(self):
        perfect = alignment('1000=', 1000, 0, 1000, 1000, 0, 1000, 1000, 1000)
        records = self.paired_records(perfect)
        records.append(dict(gene='HLA-DRB4', truth=dict(haplotype='PATERNAL'),
                            predicted=dict(key='singleton'), alignment=perfect))
        self.assertEqual(summarize(records)['denominator'], 3)
        result = summarize_pairs(records)
        self.assertEqual(result['denominator'], 1)
        self.assertEqual(result['excluded_genes'], ['HLA-DRB4'])
        self.assertEqual(result['percent']['identity_ge_99_9'], 100)

    def test_pair_cannot_reuse_a_predicted_copy(self):
        perfect = alignment('1000=', 1000, 0, 1000, 1000, 0, 1000, 1000, 1000)
        records = self.paired_records(perfect)
        records[1]['predicted']['key'] = records[0]['predicted']['key']
        with self.assertRaises(AssertionError):
            summarize_pairs(records)


if __name__ == '__main__':
    unittest.main()
