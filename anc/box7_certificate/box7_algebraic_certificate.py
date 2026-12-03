#!/usr/bin/env python3
"""Exact algebraic audit of the branch-argument singularities.
Run beside box7_candidate_audit.py. No floating-point sampling is used.
This is NOT a certificate of the winding integers or of the final identity.
"""
import itertools
from collections import Counter
from functools import lru_cache
import sympy as S
from box7_candidate_audit import terms,w

s=S.symbols('s', real=True)
W=(S.Rational(7,15)*(1-s)+S.I*s/S.sqrt(2))**2
x,y,z=S.symbols('x y z'); XYZ=(x,y,z)
START=S.Rational(49,225)
END=-S.Rational(1,2)
ONE=(S.Integer(1),)*2
ZERO=(S.Integer(0),)*2

@lru_cache(None)
def open_roots(p):
    """Sturm count distinct roots in (0,1), dropping endpoint factors."""
    p=S.Poly(p,s,domain=S.QQ)
    if p.is_zero: raise ValueError('zero polynomial')
    for q in (S.Poly(s,s),S.Poly(s-1,s)):
        while p.degree()>0 and p.rem(q).is_zero:p=p.exquo(q)
    return p.count_roots(0,1) if p.degree()>0 else 0

@lru_cache(None)
def common_zero_count(p):
    """Count parameters where p(W(s))=0, using exact real/imag gcd."""
    e=S.Poly(p,w).as_expr().subs(w,W).expand()
    re,im=e.as_real_imag()
    P=S.Poly(re,s,domain=S.QQ);Q=S.Poly(S.expand(im/S.sqrt(2)),s,domain=S.QQ)
    if P.is_zero and Q.is_zero:raise ValueError('identically zero')
    return open_roots(S.gcd(P,Q).monic().as_expr())

@lru_cache(None)
def check_rational(r):
    n,d=S.fraction(S.cancel(r))
    assert n!=0 and d!=0
    assert common_zero_count(n)==0,(r,'zero')
    assert common_zero_count(d)==0,(r,'pole')

@lru_cache(None)
def factored(e):
    n,d=S.fraction(S.cancel(e))
    assert n!=0 and d!=0,(e,'identically zero formal expression')
    factors=[]
    for p,sg in ((n,1),(d,-1)):
        c,fs=S.factor_list(p,*XYZ)
        factors.extend((f,sg*k) for f,k in fs)
    return tuple(factors)

@lru_cache(None)
def monomial_sq(exponents,rads):
    return S.cancel(S.prod(r**k for r,k in zip(rads,exponents)))

@lru_cache(None)
def initial_mon(exponents,rads):
    return S.simplify(S.prod(S.sqrt(r.subs(w,START))**k for r,k in zip(rads,exponents)))

@lru_cache(None)
def certify_factor(f,rads):
    P=S.Poly(f,*XYZ);ts=P.terms()
    assert 1<=len(ts)<=2,(f,'not binomial')
    if len(ts)==1:
        e,c=ts[0];check_rational(monomial_sq(e,rads));return 'monomial'
    (e,c),(g,d)=ts
    # f=c X^e+d X^g = c X^e(1-h), h=-d/c X^(g-e).
    check_rational(monomial_sq(e,rads))
    k=tuple(b-a for a,b in zip(e,g)); coeff=-d/c
    r=S.cancel(coeff**2*monomial_sq(k,rads));check_rational(r)
    if r==1:
        h=S.simplify(coeff*initial_mon(k,rads))
        assert h==-1,(f,rads,'identically zero binomial',h)
        return 'constant nonzero binomial'
    n,den=S.fraction(S.cancel(r-1));assert n!=0
    assert common_zero_count(n)==0,(f,rads,'possible zero at h^2=1')
    assert common_zero_count(den)==0
    return 'nonconstant binomial'

# Enumerate in the same order as the finite/audit formula, without evaluating
# any logarithms or polylogarithms. All expression operations are symbolic.
class Audit:
    def __init__(self,rads):
        self.rads=rads;self.logs=[];self.polys=[]
    def log(self,p,m):self.logs.append((p,m));return 0
    def poly(self,p,m):self.polys.append((p,m));return 0
    def phi(self,q,d):
        p,m=q;dp,dm=d
        if p==0:return 0
        X=p/dp;Y=m/dm
        self.log(p,m);self.log(X,Y);self.log(1-X,1-Y);self.poly(X,Y)
        return 0
    def psi(self,q,d,L):
        p,m=q;dp,dm=d;X=p/dp;Y=m/dm
        self.log(p,m);self.log(X,Y);self.log(1-X,1-Y)
        return 0
    def H(self,a,b,c,degenerate):
        if degenerate:
            C=tuple(1/v for v in c);dc=tuple(1-v for v in C)
            self.log(*dc)
            if a[0] is None:
                self.phi(ONE,dc);self.phi(tuple(1/v for v in dc),tuple(-v for v in c));self.log(*C);return
            A=tuple(1/v for v in a);da=tuple(1-v for v in A);self.log(*da)
            dr=tuple(v/q for v,q in zip(da,dc));rinf=tuple(v/q for v,q in zip(c,a))
            self.log(*tuple(-v/q for v,q in zip(A,da)))
            self.log(*tuple(-v/q for v,q in zip(C,dc)))
            self.log(*tuple((v-q)/(p*l) for v,q,p,l in zip(C,A,da,dc)))
            self.phi(dr,rinf);self.psi(ONE,dc,0)
            for pair in [da,dc,dr,rinf]:self.phi(ONE,pair)
            return
        qa=lambda X:tuple(1-v/q if q is not None else v for v,q in zip(X,a))
        qc=lambda X:tuple(1-v/q for v,q in zip(X,c))
        rr=lambda X:tuple(v/q for v,q in zip(qa(X),qc(X)))
        self.log(*qa(ONE));rinf=tuple(v/q if q is not None else -v for q,v in zip(a,c))
        for fn,q,d in [(lambda q,d:self.psi(q,d,0),qc,qc(b)),(self.phi,qa,qa(b)),(self.phi,qc,qc(b)),(self.phi,rr,rr(b)),(self.phi,rr,rinf)]:
            fn(q(ONE),d);fn(q(ZERO),d)

def enumerate_term(k,raw):
    rad=list(raw)
    if k<4:rad[1]=-rad[1];rad.append(S.Integer(1))
    rad=tuple(rad); au=Audit(rad)
    flips=[-1 if r.subs(w,START)<0 else 1 for r in rad]
    for signs in itertools.product([1,-1],repeat=2 if k<4 else 3):
        args=[(n*v,n*f*v) for n,f,v in zip(signs,flips,XYZ)]
        xx,yy=args[:2]
        if k<4:
            a=(None,None);b=tuple(1/v for v in yy);c=tuple(1/(v*q) for v,q in zip(xx,yy))
            deg=rad[1]==1 and signs[1]==1
            if deg:b=ONE
        else:
            zz=args[2];a=tuple(1/v for v in zz);b=tuple(1/(v*q) for v,q in zip(yy,zz));c=tuple(1/(v*q*p) for v,q,p in zip(xx,yy,zz))
            prod=S.cancel(rad[1]*rad[2])
            deg=prod==1 and S.simplify(signs[1]*signs[2]*initial_mon((0,1,1),rad))==1
            if deg:b=ONE
        au.H(a,b,c,deg)
    return au

def main():
    counts=Counter();seen=set();roots=set()
    for k,(sg,raw) in enumerate(terms):
        au=enumerate_term(k,raw); rad=au.rads
        counts['log pairs']+=len(au.logs);counts['polylog pairs']+=len(au.polys)
        # Include arguments of polylogs and 1-argument explicitly.
        exprs=[v for pair in au.logs for v in pair]+[v for pair in au.polys for e in pair for v in (e,1-e)]
        for e in exprs:
            for f,n in factored(e):
                key=(f,rad)
                if key in seen:continue
                seen.add(key);counts[certify_factor(f,rad)]+=1
        print('term',k+1,'log pairs',len(au.logs),'polylog pairs',len(au.polys),'unique certified factors',len(seen),flush=True)
    assert counts['log pairs']==3948 and counts['polylog pairs']==998,counts
    print('CERTIFIED: no zero or pole of any log argument, and no 0, 1 or pole of any polylog argument, for 0<s<1.')
    print(dict(counts))
    print('NOT CERTIFIED: branch-cut crossings, winding indices, endpoint values, or the final mathematical identity.')

if __name__=='__main__':main()
