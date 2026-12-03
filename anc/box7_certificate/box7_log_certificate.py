#!/usr/bin/env python3
"""Rigorous log winding audit using rational intervals and exact Sturm counts.
Requires sympy and the algebraic certificate script. No floating-point sampling.
Does not certify polylogarithm cut crossings.
"""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
import sympy as S
from box7_algebraic_certificate import (w,s,W,START,END,XYZ,terms,enumerate_term,
    factored,monomial_sq,initial_mon,open_roots,common_zero_count)
from box7_finite import LOG_BRANCH

class I:
    def __init__(self,a,b=None):
        self.a=F(a);self.b=F(a if b is None else b);assert self.a<=self.b
    def __add__(self,o):
        o=iv(o);return I(self.a+o.a,self.b+o.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,o):return self+-iv(o)
    def __rsub__(self,o):return iv(o)+-self
    def __mul__(self,o):
        o=iv(o);v=[a*b for a in (self.a,self.b) for b in (o.a,o.b)];return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=iv(o);assert not o.a<=0<=o.b;return self*I(1/o.b,1/o.a)
    def __rtruediv__(self,o):return iv(o)/self
    def __pow__(self,k):
        if k<0:return 1/(self**-k)
        if k==0:return I(1)
        if k==2:
            return I(0 if self.a<=0<=self.b else min(self.a**2,self.b**2),max(self.a**2,self.b**2))
        return self*(self**(k-1))
    def sqrt(self):
        assert self.a>=0
        B=10**35
        def low(a):return isqrt(a.numerator*B*B//a.denominator)
        return I(F(low(self.a),B),F(low(self.b)+1,B)) if self.b else I(0)
    def sign(self):return 1 if self.a>0 else -1 if self.b<0 else 0 if self.a==self.b==0 else None
    def __repr__(self):return '[%s,%s]'%(float(self.a),float(self.b))
def iv(a):return a if isinstance(a,I) else I(a)

def sq(z):return z[0]**2+z[1]**2
def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def inv(a):
    d=sq(a);return (a[0]/d,-a[1]/d)
def powc(a,n):
    if n<0:return powc(inv(a),-n)
    t=(I(1),I(0))
    for _ in range(n):t=mul(t,a)
    return t

def rat_iv(x):return I(F(int(x.p),int(x.q)))
def polyiv(p,J):
    a=I(0)
    for c in S.Poly(p,s,extension=S.sqrt(2)).all_coeffs():a=a*J+eval_expr(c)
    return a
@lru_cache(None)
def rational_parts(r):
    n,d=S.fraction(S.cancel(r));n=S.expand(n.subs(w,W));d=S.expand(d.subs(w,W))
    a,b=n.as_real_imag();c,e=d.as_real_imag()
    return a,b,c,e
@lru_cache(None)
def imag_num(r):
    a,b,c,d=rational_parts(r);return S.Poly(S.expand((b*c-a*d)/S.sqrt(2)),s,domain=S.QQ)
def sign_at(P,t):return int(S.sign(P.eval(t)))
def side(P,end):
    if P.is_zero:return 0
    q=P
    t=0 if end==0 else 1
    while q.eval(t)==0:q=q.exquo(S.Poly(s-t,s));
    # (s-1)^k is negative at the left of 1
    return sign_at(q,t)*((-1)**(P.degree()-q.degree()) if end==1 else 1)
@lru_cache(None)
def root_info(r):
    P=imag_num(r);st=r.subs(w,START);en=r.subs(w,END)
    assert st.is_Rational and en.is_Rational and st!=0 and en!=0
    if P.is_zero:
        assert not r.has(w);return S.sqrt(st),S.sqrt(en),0,1,0
    assert open_roots(P.as_expr())==0
    sign=sign_at(P,S.Rational(1,2));assert sign
    k=-1 if st<0 and sign<0 else 1
    v=k*S.sqrt(en) if en>0 else k*sign*S.sqrt(-en)*S.I
    # endpoint negative real approached below implies winding -1.
    wind=-1 if en>0 and k<0 and sign>0 else 0
    return S.sqrt(st),v,sign,k,wind

@lru_cache(None)
def eval_expr(e):
    if e.is_Rational:return rat_iv(e)
    if e.is_Add:return sum((eval_expr(t) for t in e.args),I(0))
    if e.is_Mul:
        a=I(1)
        for t in e.args:a=a*eval_expr(t)
        return a
    if e.is_Pow:
        b,k=e.args
        if k.is_Integer:return eval_expr(b)**int(k)
        if k==S.Rational(1,2):return eval_expr(b).sqrt()
        if k==S.Rational(-1,2):return 1/eval_expr(b).sqrt()
    raise ValueError(('cannot enclose',e))
@lru_cache(None)
def cpart(e):
    rr,ii=S.expand_complex(e).as_real_imag();rr=S.expand(rr);ii=S.expand(ii)
    ans=[]
    for t in (rr,ii):
        a=eval_expr(t)
        if a.sign() is None:
            t=S.simplify(t)
            if t==0:a=I(0)
            else:
                a=eval_expr(t);assert a.sign() is not None,('unresolved algebraic sign',t,a)
        ans.append(a)
    return tuple(ans)

# Alternating rational Taylor series; an even partial sum is a lower bound
# and the next odd partial sum is an upper bound for atan on [0,1].
def atan_small(t):
    assert 0<=t<=F(1,2)
    a=sum(((-1)**j*t**(2*j+1)/F(2*j+1) for j in range(16)),F(0))
    return I(a,a+t**33/33)
PI=16*atan_small(F(1,5))-4*atan_small(F(1,239))
@lru_cache(None)
def atan(t):
    if t<0:return -atan(-t)
    if t>1:return PI/2-atan(1/t)
    if t>F(1,2):return PI/4+atan((t-1)/(t+1))
    return atan_small(t)
def atani(q):return I(atan(q.a).a,atan(q.b).b)
@lru_cache(None)
def arg(e):
    a,b=cpart(e);sa,sb=a.sign(),b.sign()
    if sb==0:
        assert sa;return I(0) if sa>0 else PI
    if sa==0:return sb*PI/2
    t=atani(b/a)
    return t if sa>0 else t+sb*PI

@lru_cache(None)
def root_interval(r,l,h):
    st,en,sign,k,wind=root_info(r)
    if sign==0:return cpart(st)
    J=I(F(l),F(h));a,b,c,d=rational_parts(r)
    p=mul((polyiv(a,J),polyiv(b,J)),inv((polyiv(c,J),polyiv(d,J))))
    rho=sq(p).sqrt()
    # interval formula; avoid a negative lower bound from overestimation
    A=(rho+p[0])/2;B=(rho-p[0])/2
    A=I(max(A.a,0),A.b);B=I(max(B.a,0),B.b)
    return k*A.sqrt(),k*sign*B.sqrt()
@lru_cache(None)
def binomial_info(coef,exps,rads):
    """Continuous arg winding of 1-h, h=coef*product(radicals**exps)."""
    r=S.cancel(coef**2*monomial_sq(exps,rads));P=imag_num(r)
    hs=[]
    for j in [0,1]:hs.append(S.simplify(coef*S.prod(root_info(v)[j]**k for v,k in zip(rads,exps))))
    B0,B1=[S.expand(1-v) for v in hs]
    assert B0!=0 and B1!=0
    if P.is_zero:
        assert not r.has(w);return B0,B1,0
    wind=0
    # Cut endpoints: negative B iff h real > 1. At start, a lower approach
    # requires adding 2pi; at end a lower approach requires subtracting it.
    for j,h in enumerate(hs):
        a,b=cpart(h)
        if b.sign()==0 and a.a>1 and side(P,j)>0:wind+=1 if j==0 else -1
    # Isolate all interior real roots of Im(h^2). A crossing of negative
    # real B can occur only at one of these, with Re(h)>1.
    for (l,h),mult in P.intervals(eps=S.Rational(1,10**18),inf=0,sup=1):
        if l==h and l in (0,1):continue
        assert 0<l<=h<1
        H=(rat_iv(coef),I(0))
        for v,k in zip(rads,exps):
            if k:H=mul(H,powc(root_interval(v,l,h),k))
        if H[0].b<1:continue
        assert H[0].a>1,('ambiguous crossing',r,l,h,H)
        # sign of Im(h^2) immediately after root; if l==h use derivatives.
        if l==h:
            p=P
            for _ in range(mult):p=p.diff()
            after=sign_at(p,h)
        else:after=sign_at(P,h)
        assert after
        if mult%2:wind+=after # h crosses - to + -> B crosses + to -
    return B0,B1,wind

@lru_cache(None)
def decomp(e):
    n,d=S.fraction(S.cancel(e));c=S.Rational(1);mon=[0]*3;bins=[]
    for p,sg in ((n,1),(d,-1)):
        cc,ls=S.factor_list(p,*XYZ);c*=cc**sg
        for f,k in ls:
            k*=sg;ts=S.Poly(f,*XYZ).terms();(ex,co)=ts[0];c*=co**k
            mon=[m+k*j for m,j in zip(mon,ex)]
            if len(ts)==2:
                ex2,co2=ts[1];bins.append((-co2/co,tuple(b-a for a,b in zip(ex,ex2)),k))
            else:assert len(ts)==1
    return c,tuple(mon),tuple(bins)
def ceil(x):return -((-x.numerator)//x.denominator)
def floor(x):return x.numerator//x.denominator
@lru_cache(None)
def log_wind(e,rads):
    c,mon,bins=decomp(e);angles=[arg(c),arg(c)];ends=[c,c];winding=0
    for v,k in zip(rads,mon):
        if k:
            a,b,_,_,j=root_info(v);winding+=k*j
            for m,t in enumerate((a,b)):angles[m]+=k*arg(t);ends[m]*=t**k
    for co,ex,k in bins:
        a,b,j=binomial_info(co,ex,rads);winding+=k*j
        for m,t in enumerate((a,b)):angles[m]+=k*arg(t);ends[m]*=t**k
    carries=[]
    for A,e0 in zip(angles,ends):
        q=(A-arg(e0))/(2*PI)
        lo,hi=ceil(q.a),floor(q.b);assert lo==hi,('ambiguous carry',q)
        carries.append(lo)
    return winding+carries[1]-carries[0],ends[0]

def main():
    table={};idx=0
    for k,(_,raw) in enumerate(terms):
        au=enumerate_term(k,raw)
        for p,m in au.logs:
            a,e=log_wind(p,au.rads);b,f=log_wind(m,au.rads)
            # At initial real z, the two paths start at conjugate values.
            # If both are negative real, adjust the second by -2pi.
            R,J=cpart(e);R2,J2=cpart(f)
            if J.sign()==J2.sign()==0 and R.sign()==R2.sign()==-1:b-=1
            if a or b:table[idx]=(a,b)
            expected=LOG_BRANCH.get(idx,(0,0))
            assert (a,b)==expected,('mismatch',idx,(a,b),expected,p,m)
            idx+=1
        print('term',k+1,'certified log pairs',idx,flush=True)
    assert idx==3948 and table==LOG_BRANCH
    print('CERTIFIED all',idx,'log branch pairs;',len(table),'nonzero pairs.')
    print('Not certified: polylogarithm crossing integers or final identity.')
if __name__=='__main__':main()
