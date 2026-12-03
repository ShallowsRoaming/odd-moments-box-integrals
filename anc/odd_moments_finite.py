#!/usr/bin/env python3
"""Evaluate convergent odd moments using the fixed finite polylogarithm basis."""
import argparse
import sys
from pathlib import Path
import mpmath as mp
from odd_moments_closed import coefficients
from odd_moments import series
from box6_finite import finite_value as finite6
sys.path.insert(0, str(Path(__file__).resolve().parent / 'box7_certificate'))
from box7_fixed_value import finite_value as finite7


def evaluate(n, k, dps):
    basis = (finite6 if n == 6 else finite7)(dps, anchors=True)
    c = coefficients(n, k)
    return mp.fsum(mp.mpf(x.numerator)/x.denominator*y for x,y in zip(c,basis))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int, choices=(6,7))
    parser.add_argument('s', type=int, help='convergent odd exponent')
    parser.add_argument('--dps', type=int, default=75)
    args = parser.parse_args()
    if args.s % 2 != 1 or args.s <= -args.n or args.dps < 20:
        parser.error('Require odd s > -n and dps >= 20')
    v = evaluate(args.n, (args.s-1)//2, args.dps)
    ref = series(args.n,args.s,mp,N=30*args.dps)
    print('Finite formula:  ',mp.nstr(v,args.dps))
    print('Reference series:',mp.nstr(ref,args.dps))
    print('Absolute difference:',mp.nstr(abs(v-ref),8))
    print('Numerical comparison only; not a certified error bound.')
