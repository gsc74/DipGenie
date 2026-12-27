"""Hamming error rate using the manuscript's per-haplotype majority rule."""


def hamming_error(sequence):
    """Pool yak marker counts across each haplotype's contigs before scoring.

    If a_i and b_i count paternal and maternal marker observations on
    haplotype i, the numerator is sum_i min(a_i, b_i). Each haplotype
    chooses its own majority parent, as in the chromosome 1 evaluation.
    """
    counts = sequence.get('hapmer_counts', {})
    if counts and {str(hap) for hap in counts} != {'1', '2'}:
        raise ValueError('Expected marker counts for both output haplotypes')
    for values in counts.values():
        if (len(values) != 2 or
                any(not isinstance(n, int) or isinstance(n, bool) or n < 0 for n in values)):
            raise ValueError('Expected two nonnegative integer marker counts per haplotype')
    numerator = sum(min(values) for values in counts.values())
    denominator = sum(sum(values) for values in counts.values())
    evaluable = (sequence.get('global_orientation_evaluable', True) and
                 sequence.get('phase_status') != 'NO_DISTINGUISHABLE_DIPLOID_PAIR')
    return dict(
        numerator=numerator, denominator=denominator,
        percent=100 * numerator / denominator if denominator and evaluable else None,
        definition='Fraction of marker observations disagreeing with the majority parent '
                   'of their output haplotype; counts pooled across its contigs')
