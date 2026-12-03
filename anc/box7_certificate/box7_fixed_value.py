#!/usr/bin/env python3
"""Seven-dimensional candidate: no quadrature, sampled paths, or limits in finite_value.
The branch table is audited separately; this is not a proof of the identity.
Requires mpmath. Run alongside box7_finite.py (branch tables).
"""
import itertools
import mpmath as mp
from box7_finite import LOG_BRANCH,POLY_BRANCH
ROOTS = [(1, [(1, 7, 1, 1), (1, 1, 1, 1)]),
 (-1, [(3, 7, 1, 1), (1, 3, 1, 1)]),
 (1, [(-9, 7, -1, 1), (-1, 9, 1, 1)]),
 (-1, [(-1, 7, -1, 1), (-1, 1, 1, 1)]),
 (-1, [(5, 7, 1, 1), (-3, 5, 1, -1), (-1, 3, 1, -1)]),
 (1, [(5, 7, 1, 1), (-1, 15, 1, -1), (-3, 1, 1, -1)]),
 (-1, [(5, 7, 1, 1), (-3, 5, 1, -1), (-1, 3, 1, -1)]),
 (1, [(3, 7, 1, 1), (-1, 1, 1, -1), (-1, 3, 1, -1)]),
 (1, [(3, 7, 1, 1), (-1, 3, 1, -1), (-1, 1, 1, -1)]),
 (-1, [(1, 7, 1, 1), (-1, 3, 1, -1), (-3, 1, 1, -1)]),
 (1, [(1, 7, 1, 1), (-3, 1, 1, -1), (-1, 3, 1, -1)]),
 (-1, [(1, 7, 1, 1), (-1, 1, 1, -1), (-1, 1, 1, -1)]),
 (-1, [(-9, 7, -1, 1), (1, 3, -1, -1), (-1, 3, 1, -1)]),
 (-1, [(-9, 7, -1, 1), (-1, 3, 1, -1), (1, 3, -1, -1)]),
 (1, [(-1, 7, -1, 1), (1, 3, -1, -1), (-3, 1, 1, -1)]),
 (1, [(-1, 7, -1, 1), (-3, 1, 1, -1), (1, 3, -1, -1)]),
 (-1, [(-5, 7, -1, 1), (3, 5, -1, -1), (-1, 3, 1, -1)]),
 (1, [(-5, 7, -1, 1), (1, 5, -1, -1), (-1, 1, 1, -1)]),
 (-1, [(-5, 7, -1, 1), (-3, 5, 1, -1), (1, 3, -1, -1)])]

def finite_value(dps=75, details=False, anchors=False):
    mp.mp.dps = dps
    nl = np = 0
    one = (mp.mpc(1), mp.mpc(1))
    zero = (mp.mpc(0), mp.mpc(0))

    def L(p, m):
        nonlocal nl
        k, j = LOG_BRANCH.get(nl, (0, 0))
        nl += 1
        return (mp.log(p) + mp.log(m) + 2j*mp.pi*(k+j))/2

    def poly(z, corrections):
        a = mp.polylog(2,z)
        b = mp.polylog(3,z)
        for k,n in corrections.items():
            l = mp.log(z)+2j*mp.pi*k
            a += n*2j*mp.pi*l
            b += n*1j*mp.pi*l*l
        return a,b

    def PL(p,m):
        nonlocal np
        cp,cm = POLY_BRANCH.get(np, ({},{}))
        np += 1
        a,b=poly(p,cp),poly(m,cm)
        return tuple((x+y)/2 for x,y in zip(a,b))

    def Phi(q,d):
        p,m=q
        dp,dm=d
        if p==0 and m==0:
            return mp.mpf(0)
        x,y=p/dp,m/dm
        u,v,h=L(p,m),L(x,y),L(1-x,1-y)
        p2,p3=PL(x,y)
        return -2*p3+2*v*p2+2*(2*u*u-2*u*v+v*v)*h

    def Psi(q,d,l):
        p,m=q
        dp,dm=d
        x,y=p/dp,m/dm
        u,v,h=L(p,m),L(x,y),L(1-x,1-y)
        return 2*l*(2*u-v)*h

    def H(a,b,c):
        # b=1: analytically cancelled endpoint singularities.
        if all(mp.almosteq(x,1) for x in b):
            C=tuple(1/x for x in c)
            dc=tuple(1-x for x in C)
            V=L(*dc)
            if a[0] is None:
                return (mp.zeta(3)+Phi(one,dc)/2
                        -Phi(tuple(1/x for x in dc),tuple(-x for x in c))/2
                        -2*V**2*L(*C))
            A=tuple(1/x for x in a)
            da=tuple(1-x for x in A)
            U=L(*da)
            dr=tuple(x/y for x,y in zip(da,dc))
            rinf=tuple(x/y for x,y in zip(c,a))
            wa=L(*tuple(-x/y for x,y in zip(A,da)))
            wc=L(*tuple(-x/y for x,y in zip(C,dc)))
            wr=L(*tuple((x-y)/(p*q) for x,y,p,q in zip(C,A,da,dc)))
            return (mp.zeta(3)-2*U**2*wa+(4*U*V-2*V**2)*wc
                    +2*(U-V)**2*wr-Phi(dr,rinf)/2
                    -Psi(one,dc,U)+Phi(one,da)/2+Phi(one,dc)/2
                    -Phi(one,dr)/2+Phi(one,rinf)/2)

        qa=lambda x: tuple(1-xx/aa if aa is not None else xx for xx,aa in zip(x,a))
        qc=lambda x: tuple(1-xx/cc for xx,cc in zip(x,c))
        rr=lambda x: tuple(aa/cc for aa,cc in zip(qa(x),qc(x)))
        l=L(*qa(one))
        rinf=tuple(cc/aa if aa is not None else -cc for aa,cc in zip(a,c))
        def dif(fun,q,d):
            return fun(q(one),d)-fun(q(zero),d)
        return (dif(lambda q,d:Psi(q,d,l),qc,qc(b))
                -dif(Phi,qa,qa(b))/2-dif(Phi,qc,qc(b))/2
                +dif(Phi,rr,rr(b))/2-dif(Phi,rr,rinf)/2)

    vals=[]
    for k,(sign,rows) in enumerate(ROOTS):
        roots=[(sg*mp.sqrt(mp.mpf(n)/d),flip) for n,d,sg,flip in rows]
        acc=mp.mpc(0)
        for signs in itertools.product([1,-1],repeat=len(roots)):
            args=[(sn*r,sn*flip*r) for sn,(r,flip) in zip(signs,roots)]
            if k<4:
                x,y=args
                a=(None,None)
                b=tuple(1/v for v in y)
                c=tuple(1/(v*q) for v,q in zip(x,y))
                factor=mp.mpf(1)/4
            else:
                x,y,z=args
                a=tuple(1/v for v in z)
                b=tuple(1/(v*q) for v,q in zip(y,z))
                c=tuple(1/(v*q*p) for v,q,p in zip(x,y,z))
                factor=-mp.mpf(1)/8
            acc+=sign*mp.fprod(signs)*factor*H(a,b,c)
        vals.append(acc)
    assert (nl,np)==(3948,998), (nl,np)
    tri=mp.fsum(vals)

    # Low-weight terms, entirely in terms of principal logarithms and Li_2.
    rt2,rt3,rt6=mp.sqrt(2),mp.sqrt(3),mp.sqrt(6)
    def J(a,b,s,t):
        z0=(s-b)/(a-b)
        z1=(t-b)/(a-b)
        return mp.polylog(2,z0)-mp.polylog(2,z1)-mp.log(1-z0)*mp.log(z1/z0)
    S1=[((1+1j)/rt2,1),(-(1+1j)/rt2,1),((1-1j)/rt2,-1),(-(1-1j)/rt2,-1)]
    S2=[((rt2+rt6)/2,1),((rt2-rt6)/2,1),((-rt2+rt6)/2,-1),((-rt2-rt6)/2,-1)]
    S3=[((rt6+1j*rt3)/3,1),(-(rt6+1j*rt3)/3,1),((rt6-1j*rt3)/3,-1),(-(rt6-1j*rt3)/3,-1)]
    S4=[(1j*(rt2+rt3),1),(1j*(rt2-rt3),1),(1j*(-rt2+rt3),-1),(1j*(-rt2-rt3),-1)]
    def P(x):
        u=(mp.sqrt(1+2*x*x)-1)/(rt2*x)
        return mp.fsum(sa*sb*J(a,b,0,u) for a,sa in S1 for b,sb in S2)/(4j)
    def Q(x):
        v=rt2*mp.sqrt(1+2*x*x)+mp.sqrt(1+4*x*x)
        return -mp.fsum(sa*sb*J(a,b,1+rt2,v) for a,sa in S3 for b,sb in S4)/2
    T=1/rt3
    value=(mp.sqrt(7)/8-mp.pi**3/6720+7*mp.asinh(1/rt6)
           -25*mp.sqrt(5)*mp.asin(mp.mpf(1)/6)/8-56*P(1/mp.sqrt(5))
           +18*rt3*Q(T)-3*mp.pi**2/8*mp.atanh(T)-9*mp.pi*P(T)+36*mp.re(tri))
    if anchors:
        R = 2*mp.re(tri)-mp.pi**2/48*mp.atanh(T)-mp.pi/2*P(T)
        out = [mp.sqrt(7), mp.asinh(1/mp.sqrt(7-1)),
               mp.asin(mp.mpf(1)/(7-1))/mp.sqrt(7-2),
               6*P(1/mp.sqrt(7-2)), 4*Q(T)/mp.sqrt(7-4), 20*R]
        out.append(mp.pi**3/840)
        return tuple(out)
    return (value,tri,vals) if details else value

def reference(N=1500):
    c=[mp.mpf(1)]*7
    p=total=mp.mpf(1)
    for k in range(1,N+1):
        c[0]=mp.mpf(0)
        for m in range(1,7):
            c[m]=(2*m*c[m]+m*c[m-1])/(2*k+m)
        p*=(-mp.mpf('.5')+k-1)/7
        total+=p*c[6]
    return 7*mp.sqrt(7)*total/8

if __name__=="__main__":
    val,tri,terms=finite_value(75,details=True)
    ref=reference()
    print("19-term expression:",mp.nstr(tri,72))
    print("Finite formula:   ",mp.nstr(val,72))
    print("Reference series: ",mp.nstr(ref,72))
    print("Absolute difference:",mp.nstr(abs(val-ref),8))
