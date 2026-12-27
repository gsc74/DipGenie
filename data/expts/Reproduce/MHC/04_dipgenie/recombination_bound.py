#!/usr/bin/env python3
"""Li–Stephens expected switches per haplotype and rounded diploid bound."""
import argparse
import json
import math


def expected_switches(length, haplotypes, effective_size, rate):
    if length < 1 or haplotypes < 1 or effective_size <= 0 or rate < 0:
        raise ValueError('Require L,n >= 1, Ne > 0 and rate >= 0')
    return (length-1)*(haplotypes-1)/haplotypes*(-math.expm1(-4*effective_size*rate/haplotypes))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--length', type=int, default=4920303)
    parser.add_argument('--haplotypes', type=int, default=109)
    parser.add_argument('--effective-size', type=float, default=5000)
    parser.add_argument('--rate', type=float, default=4.6e-9,
                        help='MHC rate 0.46 cM/Mb = 4.6e-9 Morgans/base (Sun et al. 2022, doi:10.1016/j.jgg.2022.03.006)')
    args = parser.parse_args()
    expected = expected_switches(args.length, args.haplotypes, args.effective_size, args.rate)
    print(json.dumps(dict(length=args.length, haplotypes=args.haplotypes,
          effective_population_size=args.effective_size,rate_Morgans_per_base=args.rate,
          expected_per_haplotype=expected, rounded_diploid_bound=2*math.ceil(expected),
          note='The formula is a model expectation, not a probabilistic guarantee. '
               'R is shared by the two inferred haplotypes. Round up the per-haplotype expectation '
               'and then multiply by two. The full graph has 108 sample haplotypes plus CHM13.'), indent=2))
