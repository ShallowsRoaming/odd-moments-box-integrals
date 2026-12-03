#!/usr/bin/env python3
"""Exact rational anchor coefficients and independent numerical spot checks.

The proof for unbounded odd s is in main.tex, not the finite tests below.
Numerical checks use the integral definitions of P,Q,R and a separate
binomial series, not the stored branch certificates. No interval claim.
"""
from fractions import Fraction as F
from functools import lru_cache
import argparse


def coefficients(n, s):
    """Coordinates in (sqrt(n), C_1(d_1,n-1), ..., C_{n-1}(d_{n-1},1))."""
    if n not in (6, 7) or not isinstance(s, int) or s % 2 != 1 or s == -n:
        raise ValueError('Require n=6 or 7 and a nonpolar odd integer s.')
    # Build each dimension on the finite range needed by the recurrence.
    low, high = min(s, -7), max(s, -1)
    def unit(j):
        return tuple(F(i == j) for i in range(n))
    previous = {r: tuple(F(n)**((r-1)//2)*v for v in unit(0))
                for r in range(low, high+1, 2)}
    for m in range(1, n):
        A, d = n-m, -m if m % 2 else -m-1
        current = {d: unit(m)}
        for r in range(d+2, high+1, 2):
            current[r] = tuple((A*r*x+m*y)/(r+m)
                               for x,y in zip(current[r-2], previous[r]))
        for r in range(d, low, -2):
            current[r-2] = tuple(((r+m)*x-m*y)/(A*r)
                                 for x,y in zip(current[r], previous[r]))
        previous = current
    return tuple(F(n,s+n)*v for v in previous[s])


def independent_symbolic(n, s):
    # Separate recursive implementation on the convergent positive side.
    @lru_cache(None)
    def red(m,r):
        if m == 0:
            return (F(n)**((r-1)//2),)+(F(0),)*(n-1)
        if r == (-m if m % 2 else -m-1):
            return tuple(F(i==m) for i in range(n))
        assert r+m != 0
        return tuple(((n-m)*r*x+m*y)/(r+m)
                     for x,y in zip(red(m,r-2),red(m-1,r)))
    return tuple(F(n,s+n)*x for x in red(n-1,s))


def numerical_anchors(n, mp):
    t=1/mp.sqrt(n-4)
    a=mp.atanh
    b=lambda x:mp.atan(mp.sqrt(1+2*x*x))-mp.pi/4
    c=lambda x:mp.asin(x*x/(1+3*x*x))
    db=lambda x:x/((1+x*x)*mp.sqrt(1+2*x*x))
    P=lambda x:mp.quad(lambda y:b(y)/(1-y*y),[0,x])
    Q=mp.quad(lambda y:c(y)*db(y),[0,t])
    R=mp.quad(lambda y:c(y)*db(y)*(a(t)-a(y)),[0,t])
    # R is a single integral after reversing the original two integrations.
    values=[mp.sqrt(n),mp.asinh(1/mp.sqrt(n-1)),
            mp.asin(mp.mpf(1)/(n-1))/mp.sqrt(n-2),6*P(1/mp.sqrt(n-2)),
            4*Q/mp.sqrt(n-4),20*R]
    if n==7: values.append(mp.pi**3/840)
    return values


def series(n,s,mp,N=1600):
    c=[mp.mpf(1)]*n
    p=total=mp.mpf(1)
    for k in range(1,N+1):
        c[0]=0
        for m in range(1,n):
            c[m]=(2*m*c[m]+m*c[m-1])/(2*k+m)
        p*=(mp.mpf(k)-1-mp.mpf(s)/2)/n
        total+=p*c[n-1]
    return n**(1+mp.mpf(s)/2)/(n+s)*total


def test():
    import mpmath as mp
    mp.mp.dps=65
    # First-moment reductions printed in the original manuscript, in anchor coordinates.
    assert coefficients(6,1)==tuple(map(F, ['1/7','5','-60/7','-19/6','67/28','3/56']))
    assert coefficients(7,1)==tuple(map(F, ['1/8','7','-125/8','-28/3','27/2','9/10','-1/8']))
    for n in (6,7):
        for s in range(1,42,2):
            assert coefficients(n,s)==independent_symbolic(n,s)
        anchors=numerical_anchors(n,mp)
        for s in (-5,-3,-1,1,3,5,7,9,15):
            coeff=coefficients(n,s)
            v=mp.fsum(mp.mpf(x.numerator)/x.denominator*y for x,y in zip(coeff,anchors))
            ref=series(n,s,mp)
            err=abs(v-ref)
            assert err<mp.mpf('1e-48')*max(1,abs(ref)),(n,s,err)
            print(f'B{n}({s:2d}) = {mp.nstr(v,35)}; abs diff = {mp.nstr(err,5)}')
        print(f'B{n}(3) anchor coefficients: '+', '.join(map(str,coefficients(n,3))))
    print('Exact first-moment checks, 42 symbolic comparisons and 18 numerical comparisons passed.')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n',nargs='?',type=int)
    parser.add_argument('s',nargs='?',type=int)
    parser.add_argument('--test',action='store_true')
    args=parser.parse_args()
    if args.test: test()
    elif args.n is not None and args.s is not None:
        print(', '.join(map(str,coefficients(args.n,args.s))))
    else: parser.error('Specify n and s, or --test.')
