"""Exact branch-cut and partial-fraction checks for v04 P,Q.
The real t ranges are enlarged to 0<=U<=sqrt(2)-1 and
1+sqrt(2)<=V<=2+sqrt(3), covering both candidates.
"""
import sympy as S
import sys
from pathlib import Path
sys.path.insert(0,str(Path(sys.argv[1]).resolve()/"anc"))
from box6_log_certificate import cpart
I=S.I; r2,r3,r6=map(S.sqrt,(2,3,6)); R=S.Rational
S1=[((1+I)/r2,1),(-(1+I)/r2,1),((1-I)/r2,-1),(-(1-I)/r2,-1)]
S2=[((r2+r6)/2,1),((r2-r6)/2,1),((-r2+r6)/2,-1),((-r2-r6)/2,-1)]
S3=[((r6+I*r3)/3,1),(-(r6+I*r3)/3,1),((r6-I*r3)/3,-1),(-(r6-I*r3)/3,-1)]
S4=[(I*(r2+r3),1),(I*(r2-r3),1),(I*(-r2+r3),-1),(I*(-r2-r3),-1)]
def sign(x):
    x=S.simplify(x); v=cpart(x)[0].sign(); assert v in (-1,0,1), x; return v
def parts(x): return tuple(S.simplify(v) for v in S.expand_complex(x).as_real_imag())
for name,A,B,s,t in [('P',S1,S2,S.Integer(0),r2-1),('Q',S3,S4,1+r2,2+r3)]:
    for a,sa in A:
        for b,sb in B:
            z0=(s-b)/(a-b);z1=(t-b)/(a-b)
            x0,y0=parts(z0);x1,y1=parts(z1)
            sy0,sy1=sign(y0),sign(y1)
            # Imaginary part affine on segment; inspect every possible real crossing.
            if sy0==0: assert sign(x0-1)<0
            if sy1==0: assert sign(x1-1)<0
            if sy0*sy1<0:
                v=S.simplify(-y0/(y1-y0))
                assert sign(x0+v*(x1-x0)-1)<0
            if sy0==sy1==0: assert sign(x0-1)<0 and sign(x1-1)<0
            # ratio z(t)/z(s) follows a straight segment starting at 1.
            assert sign(parts((t-b)/(s-b))[0])>0
    print(name,': 16 Li2 segments avoid [1,infinity); 16 log-ratio segments stay in right half-plane')

u,v=S.symbols('u v',positive=True)
def signed_roots(roots,x):return sum(e/(x-a) for a,e in roots)
def assert_zero(x):
    num=S.fraction(S.together(x))[0]
    assert all(S.simplify(c)==0 for c in S.Poly(S.expand(num),u,v).coeffs())
t=r2*u/(1-u*u); y=(1+u*u)/(1-u*u)
assert_zero(S.diff(t,u)/(1-t*t)-signed_roots(S2,u)/2)
assert_zero(S.diff(y,u)/(1+y*y)-signed_roots(S1,u)/(2*I))
y=(v+1/v)/(2*r2); Z=(v-1/v)/2; T=(Z*Z-1)/4
assert_zero(S.diff(y,v)/(1+y*y)-signed_roots(S4,v)/(2*I))
assert_zero(S.diff(T,v)/((1+3*T)*y*Z)-signed_roots(S3,v)/I)
print('All four rational-kernel / signed-root identities verified symbolically.')
