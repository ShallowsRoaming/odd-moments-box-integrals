#!/usr/bin/env python3
"""Nonrecursive terminating nested sums for the odd-moment coefficients.
The tests compare the explicit formula with the v0.8 exact recurrence.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import prod
from functools import lru_cache
import argparse
from odd_moments import coefficients as recurrence


def anchor(m):
    return -1-m//2


def poch(x, r):
    return prod((x+i for i in range(r)), start=F(1))


def coefficients(n, k):
    if n not in (6, 7) or not isinstance(k, int) or 2*k+1 <= -n:
        raise ValueError('Require n=6 or 7 and a convergent odd exponent 2k+1.')
    M = n-1

    @lru_cache(None)
    def H(m, v):
        if m == 0:
            return F(n)**v
        a = anchor(m)
        r = v-a
        assert r >= 0
        return F(n-m)**r*poch(F(a)+F(3,2), r)/poch(F(a)+F(m+3,2), r)

    @lru_cache(None)
    def W(m, v, t):
        return F(m,2*t+m+1)*H(m,v)/H(m,t)

    out = []
    for j in range(n):
        total = F(0)
        # Enumerate t_{j+1} <= ... <= t_M <= k, then impose each lower bound.
        for ts in combinations_with_replacement(range(anchor(M)+1,k+1), M-j):
            if any(t < anchor(l)+1 for l,t in enumerate(ts,j+1)):
                continue
            vs = ts+(k,)
            total += H(j,vs[0])*prod((W(l,vs[i+1],vs[i])
                                       for i,l in enumerate(range(j+1,M+1))), start=F(1))
        out.append(F(n,2*k+n+1)*total)
    return tuple(out)


def test():
    vectors = entries = 0
    for n in (6,7):
        for k in range(-3,11):
            c = coefficients(n,k)
            assert c == recurrence(n,2*k+1), (n,k,c)
            if n == 6:
                top = F(6,2*k+7)*poch(F(-3,2),k+3)/poch(F(1),k+3)
            else:
                top = F(-105,(2*k+3)*(2*k+5)*(2*k+7)*(2*k+8))
            assert c[-1] == top
            vectors += 1
            entries += n
        for k in (0,1,2):
            print(f'B{n}({2*k+1}): '+', '.join(map(str,coefficients(n,k))))
    print(f'{vectors} exact vector comparisons ({entries} rational entries), and {vectors} highest-anchor identities passed; k=-3,...,10 in each dimension.')

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', nargs='?', type=int)
    parser.add_argument('k', nargs='?', type=int)
    parser.add_argument('--test', action='store_true')
    args = parser.parse_args()
    if args.test:
        test()
    elif args.n is not None and args.k is not None:
        print(', '.join(map(str,coefficients(args.n,args.k))))
    else:
        parser.error('Specify n and k, or --test.')
