#!/usr/bin/env python3
"""Exact rational-interval certification of polylogarithm monodromy.
Uses covers by complex open half-planes, rather than floating-point samples.
Run after box7_algebraic_certificate.py and box7_log_certificate.py.
Does not prove the underlying geometric or polylogarithm identity.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as F
from math import isqrt
import sys
import sympy as S
from box7_log_certificate import (I,mul,powc,rat_iv,root_interval,root_info,
    cpart,decomp,log_wind,enumerate_term,terms,XYZ,w,W,START,END,rational_parts,s)
from box7_finite import POLY_BRANCH

# Fixed-point dyadic intervals with exact integer outward rounding.
# Endpoints are integers / B. Every operation encloses the exact real range.
B=1<<112
class DI:
    __slots__=('lo','hi')
    def __init__(self,lo,hi):
        assert lo<=hi; self.lo=lo; self.hi=hi
    @classmethod
    def rat(cls,x):
        p,q=int(S.numer(x)),int(S.denom(x));n=p*B
        return cls(n//q,-((-n)//q))
    def __add__(self,o):
        o=di(o);return DI(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self):return DI(-self.hi,-self.lo)
    def __sub__(self,o):return self+-di(o)
    def __rsub__(self,o):return di(o)+-self
    def __mul__(self,o):
        o=di(o);p=[self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi]
        return DI(min(p)//B,-((-max(p))//B))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=di(o);assert o.lo>0 or o.hi<0
        r=DI(B*B//o.hi,-((-B*B)//o.lo));return self*r
    def square(self):
        a,b=self.lo,self.hi;v=max(a*a,b*b)
        u=0 if a<=0<=b else min(a*a,b*b)
        return DI(u//B,-((-v)//B))
    def sqrt(self):
        assert self.lo>=0
        l=isqrt(self.lo*B);h=isqrt(self.hi*B)
        return DI(l,h+(h*h<self.hi*B))
    def pos(self):return DI(max(0,self.lo),self.hi)
    def sign(self):return 1 if self.lo>0 else -1 if self.hi<0 else 0 if self.lo==self.hi==0 else None

def di(x):return x if isinstance(x,DI) else DI.rat(x)
def dmul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def dinv(a):
    d=a[0].square()+a[1].square();return a[0]/d,-a[1]/d
def dpow(a,n):
    if n<0:return dpow(dinv(a),-n)
    v=(di(1),di(0))
    for _ in range(n):v=dmul(v,a)
    return v
@lru_cache(None)
def coeffs(p):
    out=[]
    for c in S.Poly(p,s,extension=S.sqrt(2)).all_coeffs():
        if c.is_Rational:out.append(di(c))
        else:
            q=S.simplify(c/S.sqrt(2));assert q.is_Rational
            out.append(di(q)*di(2).sqrt())
    return tuple(out)
def horner(p,J):
    a=di(0)
    for c in coeffs(p):a=a*J+c
    return a
@lru_cache(None)
def droot(r,l,h):
    st,en,sign,k,_=root_info(r)
    if sign==0:
        q=r.subs(w,START)
        return (di(q).sqrt(),di(0)) if q>0 else (di(0),di(-q).sqrt())
    J=DI(di(l).lo,di(h).hi)
    a,b,c,d=rational_parts(r)
    re,im=dmul((horner(a,J),horner(b,J)),dinv((horner(c,J),horner(d,J))))
    rho=(re.square()+im.square()).sqrt();ai=(sign*im).pos()
    # Stable formula for the small coordinate, especially at the real endpoints.
    if re.lo>0:
        u=((rho+re)/2).pos().sqrt();v=ai/(2*u)
    elif re.hi<0:
        v=((rho-re)/2).pos().sqrt();u=ai/(2*v)
    else:
        u=((rho+re)/2).pos().sqrt();v=((rho-re)/2).pos().sqrt()
    return k*u,k*sign*v
@lru_cache(None)
def bounds(e,rads,l,h):
    c,mon,bins=decomp(e)
    roots=[droot(r,l,h) for r in rads]
    Z=(di(c),di(0))
    for a,n in zip(roots,mon):
        if n:Z=dmul(Z,dpow(a,n))
    for co,ex,k in bins:
        q=(di(co),di(0))
        for a,n in zip(roots,ex):
            if n:q=dmul(q,dpow(a,n))
        Z=dmul(Z,dpow((1-q[0],-q[1]),k))
    return Z

@lru_cache(None)
def exact_root(r,t):
    a,b,side,k,_=root_info(r)
    if t==0:return a
    if t==1:return b
    if not side:return a
    v=S.cancel(r.subs(w,W.subs(s,t)))
    re,im=S.expand_complex(v).as_real_imag();re=S.cancel(re);im=S.cancel(im)
    rho=S.sqrt(re*re+im*im)
    return k*(S.sqrt((rho+re)/2)+S.I*side*S.sqrt((rho-re)/2))

@lru_cache(None)
def imag_sign(e,rads,t):
    a,b=bounds(e,rads,t,t)
    if b.sign() is not None:return b.sign()
    # A zero-width path enclosure can still straddle an exactly real value
    # because radical endpoints were rounded outward. Resolve algebraically.
    val=e.subs(dict(zip(XYZ,[exact_root(r,t) for r in rads])))
    return cpart(S.simplify(val))[1].sign()

def chart(Z):
    x,y=Z
    if y.sign() in (1,-1):return 'horizontal' # upper/lower: no negative-cut crossing
    if x.sign()==1:return 'right'
    if x.sign()==-1:return 'left'
    return None

@lru_cache(None)
def cover(e,rads):
    g=S.cancel(1-e)
    leaves=[]
    def rec(l,h,depth):
        try:
            A=bounds(e,rads,l,h);B=bounds(g,rads,l,h)
            ca,cb=chart(A),chart(B)
        except AssertionError:ca=cb=None
        if ca and cb:
            # If 1-e is strictly in the left half-plane, e is in Re>1;
            # hence its phase is in a right-half-plane chart.
            if cb=='left':ca='right'
            if ca=='left':cb='right'
            leaves.append((l,h,ca,cb));return
        assert depth<35,('unresolved interval',e,rads,l,h)
        m=(l+h)/2;rec(l,m,depth+1);rec(m,h,depth+1)
    rec(S.Rational(0),S.Rational(1),0)
    return tuple(leaves)

@lru_cache(None)
def initial_upper(e,rads):
    v=log_wind(e,rads)[1];R,J=cpart(v)
    if J.sign()!=0 or R.b<1:return None
    assert R.a>1,('initial value at branch point',e)
    # Exact first derivative at the real starting point. In the current
    # data set every on-cut initial argument has a nonzero imaginary slope.
    d=S.cancel(sum(S.diff(e,v)*v*S.diff(r,w)/(2*r) for v,r in zip(XYZ,rads)))
    d=S.simplify(d.subs(w,START).subs(dict(zip(XYZ,[root_info(r)[0] for r in rads])))*2*S.Rational(7,15)*(S.I/S.sqrt(2)-S.Rational(7,15)))
    sig=cpart(d)[1].sign();assert sig in (1,-1),('unresolved initial side',e)
    return sig==1

@lru_cache(None)
def correction(e,rads,desired_upper):
    leaves=cover(e,rads);K=0;K1=0;events=Counter()
    if desired_upper:events[0]+=1
    def shift(c,sg):return int(c=='left' and sg<0)
    for l,h,ca,cb in leaves:
        if ca=='left' or cb=='left':
            sl=imag_sign(e,rads,l);sh=imag_sign(e,rads,h)
            assert sl is not None and sh is not None
        else:sl=sh=0
        da=shift(ca,sh)-shift(ca,sl)
        db=shift(cb,-sh)-shift(cb,-sl)
        if db:
            assert ca=='right' and da==0
            # All crossings in this chart have lifted arg(e)=2*pi*K.
            # Signed net crossing count (upper to lower positive) is -db.
            events[K]-=db
        K+=da;K1+=db
    assert K==log_wind(e,rads)[0],('log argument winding mismatch',e,K)
    assert K1==log_wind(S.cancel(1-e),rads)[0],('log 1-argument winding mismatch',e,K1)
    return {K-k:v for k,v in events.items() if v},len(leaves)

def main():
    table={};idx=0;count=0;maxleaf=0;unique=set();checked=0
    selected=set(map(int,sys.argv[1:])) if len(sys.argv)>1 else set(range(1,20))
    for k,(_,raw) in enumerate(terms):
        au=enumerate_term(k,raw)
        if k+1 not in selected:
            idx+=len(au.polys);continue
        for p,m in au.polys:
            p=S.cancel(p);m=S.cancel(m)
            up=initial_upper(p,au.rads)
            a,n=correction(p,au.rads,bool(up));b,j=correction(m,au.rads,up is not None and not up)
            unique.add((p,au.rads));unique.add((m,au.rads));count+=n+j;maxleaf=max(maxleaf,n,j)
            if a or b:table[idx]=(a,b)
            expect=POLY_BRANCH.get(idx,({},{}))
            assert (a,b)==expect,('polylog branch mismatch',idx,(a,b),expect,p,m)
            idx+=1;checked+=1
        print('term',k+1,'certified polylog pairs',idx,'total interval leaves',count,flush=True)
    assert idx==998
    if len(selected)==19:assert table==POLY_BRANCH
    print('CERTIFIED',checked,'polylog branch pairs;',len(table),'nonzero pairs.')
    print('distinct expression/radical families:',len(unique),'interval leaves (including repeated uses):',count,'max per path:',maxleaf)
    print('Not certified: underlying geometric and special-function identity, and its endpoint regularization derivation.')
if __name__=='__main__':main()
