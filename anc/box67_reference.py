#!/usr/bin/env python3
"""Exact dimension-seven reduction and independent convergent series for n=6,7.
Dependencies: sympy and mpmath. Series truncation bound excludes rounding error.
"""
from functools import lru_cache
import sympy as sp
import mpmath as mp

@lru_cache(None)
def reduce(m, s, A):
    if m == 0:
        return sp.Integer(A)**sp.Rational(s, 2)
    if s == -(m if m % 2 else m+1):
        return sp.Symbol(f'C{m}_{s}_{A}')
    assert s+m != 0
    return sp.expand((A*s*reduce(m,s-2,A)+m*reduce(m-1,s,A+1))/(s+m))

def box_series(n, N=1100):
    c = [mp.mpf(1)]*n
    p = total = mp.mpf(1)
    for k in range(1,N+1):
        c[0] = 0
        for m in range(1,n):
            c[m] = (2*m*c[m]+m*c[m-1])/(2*k+m)
        p *= (mp.mpf(k)-mp.mpf('1.5'))/n
        total += p*c[n-1]
    tail = n*n*mp.sqrt(n)/(2*(n+1))* (mp.mpf(n-1)/n)**(N+1)
    return n*mp.sqrt(n)/(n+1)*total, tail

if __name__ == '__main__':
    print('B7 exact reduction:', sp.expand(sp.Rational(7,8)*reduce(6,1,1)))
    mp.mp.dps=65
    for n in (6,7):
        v,tail = box_series(n)
        print(f'B{n} series (N=1100, dps=65):',mp.nstr(v,65))
        print('Analytic truncation bound:',mp.nstr(tail,8))
