#!/usr/bin/env python3
"""Seven-dimensional box-integral candidate, from the six-dimensional audit.
Requires numpy, sympy, mpmath. No numerical integration is used in evaluation.
Branch tracking is sampled, not rigorous interval certification.
Path: z from 7/15 to i/sqrt(2); w=z**2.
"""
import sys
import itertools
import math
import numpy as np
import sympy as s
import mpmath as mp
mp.mp.dps=40

w=s.symbols('w')
pts=[0,w/(1-4*w),1/(5*(1-4*w)),(1-w)/(4*(1-4*w)),(1-2*w)/(3*(1-4*w)),(1-3*w)/(2*(1-4*w)),1,s.oo]
# ratio differences use symbolic infinity as symbol then limit cancel
L=s.symbols('L'); pts[-1]=L
def cr(num,den):
    e=-s.prod(pts[int(k[0])]-pts[int(k[1])] for k in num.split())/s.prod(pts[int(k[0])]-pts[int(k[1])] for k in den.split())
    return s.factor(s.limit(e,L,s.oo))
specs=[
(1,["01 67/07 16","16 23 45/12 34 56"]), # second has minus also yes
(-1,["01 47/07 14","14 23 45 67/12 34 47 56"]),
(1,["03 47/07 34","01 23 45 67/03 12 47 56"]),
(-1,["03 67/07 36","01 23 36 45/03 12 34 56"]),
(-1,["01 27/07 12","23 47/27 34","45 67/47 56"]),
(1,["01 27/07 12","23 67/27 36","36 45/34 56"]),
(-1,["01 27/07 12","25 67/27 56","23 45/25 34"]),
(1,["01 47/07 14","14 23/12 34","45 67/47 56"]),
(1,["01 47/07 14","45 67/47 56","14 23/12 34"]),
(-1,["01 67/07 16","16 23/12 36","36 45/34 56"]),
(1,["01 67/07 16","16 25/12 56","23 45/25 34"]),
(-1,["01 67/07 16","16 45/14 56","14 23/12 34"]),
(-1,["03 47/07 34","01 23/03 12","45 67/47 56"]),
(-1,["03 47/07 34","45 67/47 56","01 23/03 12"]),
(1,["03 67/07 36","01 23/03 12","36 45/34 56"]),
(1,["03 67/07 36","36 45/34 56","01 23/03 12"]),
(-1,["05 67/07 56","01 25/05 12","23 45/25 34"]),
(1,["05 67/07 56","01 45/05 14","14 23/12 34"]),
(-1,["05 67/07 56","03 45/05 34","01 23/03 12"])
]
terms=[(sg,[cr(*k.split('/')) for k in sp]) for sg,sp in specs]

def fixreal(v):
    # strip numerical residuals at ends only if real by known tolerance
    v=np.asarray(v,dtype=complex).copy()
    for idx in [0,-1]:
        if abs(v[idx].imag)<1e-13*max(1,abs(v[idx].real)): v[idx]=complex(v[idx].real)
    return v

def cutside(v, start=True):
    inds=range(1,len(v)) if start else range(len(v)-2,-1,-1)
    for i in inds:
        if abs(v[i].imag)>1e-13*max(1,abs(v[i].real)):
            return 1 if v[i].imag>0 else -1
    return -1 # mp principal at real >1 is below

# Re-evaluate exact finite formulas with 75-digit arithmetic; only the
# discrete branch indices are obtained from the sampled paths.
from dataclasses import dataclass
from collections import Counter
mp.mp.dps=40
branch_audit=[]
@dataclass
class Tr:
    v: object
    e: object
    def __post_init__(self):
        self.v=np.broadcast_to(np.asarray(self.v,dtype=complex),ww.shape).copy()
        self.v=fixreal(self.v)
        self.e=mp.mpc(self.e)
        if self.v[-1].imag==0: self.e=mp.mpc(mp.re(self.e))
        if self.v[-1].real==0: self.e=mp.mpc(0,mp.im(self.e))
    def __add__(self,o):
        o=tr(o);return Tr(self.v+o.v,self.e+o.e)
    __radd__=__add__
    def __neg__(self):return Tr(-self.v,-self.e)
    def __sub__(self,o):return self+-tr(o)
    def __rsub__(self,o):return tr(o)+-self
    def __mul__(self,o):
        o=tr(o);return Tr(self.v*o.v,self.e*o.e)
    __rmul__=__mul__
    def __truediv__(self,o):
        o=tr(o);return Tr(self.v/o.v,self.e/o.e)
    def __rtruediv__(self,o):return tr(o)/self
def tr(x):return x if isinstance(x,Tr) else Tr(x,x)
def logp(p,m):
    pp=np.unwrap(np.angle(p.v));mm=np.unwrap(np.angle(m.v))
    mm-=2*np.pi*round((pp[0]+mm[0])/(2*np.pi))
    kp=round((pp[-1]-np.angle(p.v[-1]))/(2*np.pi))
    km=round((mm[-1]-np.angle(m.v[-1]))/(2*np.pi))
    branch_audit.append(("log",kp,km))
    return (mp.log(p.e)+mp.log(m.e)+2j*mp.pi*(kp+km))/2
def corrections(v,initialside=None):
    v=fixreal(v)
    theta=np.unwrap(np.angle(v))
    end=v[-1]
    res=Counter()
    def add(sgn,phase):
        res[round((theta[-1]-phase-np.angle(end))/(2*np.pi))]+=sgn
    if end.imag==0 and end.real>1 and cutside(v,False)==1:
        res[0]+=1
    if initialside is not None and v[0].imag==0 and v[0].real>1:
        act=cutside(v,True)
        if act!=initialside:add(initialside,2*np.pi*round(theta[0]/(2*np.pi)))
    im=v.imag
    idx=np.nonzero(abs(im)>1e-13*np.maximum(1,abs(v.real)))[0]
    for j,k in zip(idx[:-1],idx[1:]):
        if im[j]*im[k]<0:
            f=im[j]/(im[j]-im[k]);re=v[j].real+(v[k].real-v[j].real)*f
            if re>1:
                phase=2*np.pi*round((theta[j]*(1-f)+theta[k]*f)/(2*np.pi))
                add(1 if im[j]>0 else -1,phase)
    return {k:v for k,v in res.items() if v}
def polyc(t,corr):
    L=mp.log(t.e)
    p2=mp.polylog(2,t.e);p3=mp.polylog(3,t.e)
    for k,n in corr.items():
        l=L+2j*mp.pi*k
        p2+=n*2j*mp.pi*l
        p3+=n*1j*mp.pi*l*l
    return p2,p3
def polyp(p,m):
    init=None
    if m.v[0].imag==0 and m.v[0].real>1:init=-cutside(p.v,True)
    cp=corrections(p.v);cm=corrections(m.v,init)
    branch_audit.append(("poly",cp,cm))
    a=polyc(p,cp);b=polyc(m,cm)
    return tuple((x+y)/2 for x,y in zip(a,b))
def php(q,d):
    p,m=q;dp,dm=d
    if np.all(p.v==0):return mp.mpf(0)
    x=p/dp;y=m/dm
    u=logp(p,m);v=logp(x,y);l=logp(1-x,1-y)
    p2,p3=polyp(x,y)
    return -2*p3+2*v*p2+2*(2*u*u-2*u*v+v*v)*l
def psp(q,d,L):
    p,m=q;dp,dm=d
    x=p/dp;y=m/dm
    u=logp(p,m);v=logp(x,y);l=logp(1-x,1-y)
    return 2*L*(2*u-v)*l
def hp(a,b,c):
    one=(tr(1),tr(1));zero=(tr(0),tr(0))
    if np.allclose(b[0].v,1,rtol=1e-14,atol=1e-14) and np.allclose(b[1].v,1,rtol=1e-14,atol=1e-14):
        C=tuple(1/v for v in c);dc=tuple(1-v for v in C)
        V=logp(*dc)
        if a[0] is None:
            return mp.zeta(3)+php(one,dc)/2-php(tuple(1/v for v in dc),tuple(-v for v in c))/2-2*V**2*logp(*C)
        A=tuple(1/v for v in a);da=tuple(1-v for v in A)
        U=logp(*da)
        dr=tuple(v/q for v,q in zip(da,dc));rinf=tuple(v/q for v,q in zip(c,a))
        wa=logp(*tuple(-v/q for v,q in zip(A,da)))
        wc=logp(*tuple(-v/q for v,q in zip(C,dc)))
        wr=logp(*tuple((v-q)/(p*l) for v,q,p,l in zip(C,A,da,dc)))
        return (mp.zeta(3)-2*U**2*wa+(4*U*V-2*V**2)*wc+2*(U-V)**2*wr-php(dr,rinf)/2
            -psp(one,dc,U)+php(one,da)/2+php(one,dc)/2-php(one,dr)/2+php(one,rinf)/2)
    qa=lambda x:tuple((1-xx/aa if aa is not None else xx) for xx,aa in zip(x,a))
    qc=lambda x:tuple(1-xx/cc for xx,cc in zip(x,c))
    rr=lambda x:tuple(qaa/qcc for qaa,qcc in zip(qa(x),qc(x)))
    L=logp(*qa(one))
    rinf=tuple(cc/aa if aa is not None else -cc for aa,cc in zip(a,c))
    def dif(fun,q,d):return fun(q(one),d)-fun(q(zero),d)
    return (dif(lambda q,d:psp(q,d,L),qc,qc(b))-dif(php,qa,qa(b))/2-dif(php,qc,qc(b))/2+dif(php,rr,rr(b))/2-dif(php,rr,rinf)/2)
def eval_hp():
    vals=[]
    branch_audit.clear()
    for k,(sg,paths) in enumerate(radpaths):
        acc=mp.mpc(0)
        pp=list(terms[k][1])
        if k<4:pp[1]=-pp[1]
        roots=[]
        for (ar,flip),p in zip(paths,pp):
            rat=p.subs(w,-s.Rational(1,2));pr=mp.sqrt(mp.mpf(int(rat.p))/int(rat.q))
            if abs(complex(pr)-ar[-1])>abs(-complex(pr)-ar[-1]):pr=-pr
            roots.append((Tr(ar,pr),flip))
        for signs in itertools.product([1,-1],repeat=len(roots)):
            args=[(sn*ar,sn*flip*ar) for sn,(ar,flip) in zip(signs,roots)]
            if k<4:
                x,y=args;a1=(None,None);b1=tuple(1/v for v in y);c1=tuple(1/(v*q) for v,q in zip(x,y));factor=mp.mpf(1)/4
            else:
                x,y,z1=args;a1=tuple(1/v for v in z1);b1=tuple(1/(v*q) for v,q in zip(y,z1));c1=tuple(1/(v*q*p) for v,q,p in zip(x,y,z1));factor=-mp.mpf(1)/8
            branch_audit.append(("term",k+1,signs))
            acc+=sg*math.prod(signs)*factor*hp(a1,b1,c1)
        vals.append(acc)
    return mp.fsum(vals),vals

def make_paths(npts):
    global ss,zz,ww,radpaths
    ss=np.linspace(0,1,npts);zz=(7/15)*(1-ss)+1j*ss/np.sqrt(2);ww=zz**2
    radpaths=[]
    for k,(sg,pp) in enumerate(terms):
        pp=list(pp)
        if k<4: pp[1]=-pp[1]
        paths=[]
        for p in pp:
            v=s.lambdify(w,p,'numpy')(ww)
            v=np.broadcast_to(np.asarray(v,dtype=complex),ww.shape).copy()
            v[0]=complex(p.subs(w,s.Rational(49,225)));v[-1]=complex(p.subs(w,-s.Rational(1,2)))
            sq=np.sqrt(abs(v))*np.exp(0.5j*np.unwrap(np.angle(v)))
            sq[0]=complex(mp.sqrt(v[0]))
            if abs(sq[-1].imag)<1e-13:sq[-1]=complex(sq[-1].real)
            if abs(sq[-1].real)<1e-13:sq[-1]=complex(0,sq[-1].imag)
            paths.append((sq,-1 if v[0].real<0 else 1))
        radpaths.append((sg,paths))



if __name__ == "__main__":
    make_paths(int(sys.argv[1]) if len(sys.argv)>1 else 2001)
    val, vals = eval_hp()
    print("T7:",mp.nstr(val,38),flush=True)
    print("logs, polys",sum(i[0]=='log' for i in branch_audit),sum(i[0]=='poly' for i in branch_audit),flush=True)
    T=1/mp.sqrt(3)
    rt2,rt3,rt6=mp.sqrt(2),mp.sqrt(3),mp.sqrt(6)
    def J(a,b,s,t):
        z0=(s-b)/(a-b); z1=(t-b)/(a-b)
        return mp.polylog(2,z0)-mp.polylog(2,z1)-mp.log(1-z0)*mp.log(z1/z0)
    S1=[((1+1j)/rt2,1),(-(1+1j)/rt2,1),((1-1j)/rt2,-1),(-(1-1j)/rt2,-1)]
    S2=[((rt2+rt6)/2,1),((rt2-rt6)/2,1),((-rt2+rt6)/2,-1),((-rt2-rt6)/2,-1)]
    S3=[((rt6+1j*rt3)/3,1),(-(rt6+1j*rt3)/3,1),((rt6-1j*rt3)/3,-1),(-(rt6-1j*rt3)/3,-1)]
    S4=[(1j*(rt2+rt3),1),(1j*(rt2-rt3),1),(1j*(-rt2+rt3),-1),(1j*(-rt2-rt3),-1)]
    def P(x):
        u=(mp.sqrt(1+2*x*x)-1)/(rt2*x)
        return mp.re(mp.fsum(sa*sb*J(a,b,0,u) for a,sa in S1 for b,sb in S2)/(4j))
    def Q(x):
        v=rt2*mp.sqrt(1+2*x*x)+mp.sqrt(1+4*x*x)
        return mp.re(-mp.fsum(sa*sb*J(a,b,1+rt2,v) for a,sa in S3 for b,sb in S4)/2)
    B7=-mp.pi**3/6720+36*mp.re(val)-3*mp.pi**2/8*mp.atanh(T)-9*mp.pi*P(T)+18*mp.sqrt(3)*Q(T)-56*P(1/mp.sqrt(5))-25*mp.sqrt(5)/8*mp.asin(mp.mpf(1)/6)+7*mp.asinh(1/mp.sqrt(6))+mp.sqrt(7)/8
    print("B7:",mp.nstr(B7,38),flush=True)
