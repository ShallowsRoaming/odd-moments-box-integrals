"""Exact recurrence and real-period product arithmetic, independent of evaluator."""
from functools import lru_cache
import sympy as S
R=S.Rational
@lru_cache(None)
def red(m,s,A):
    if m==0:return S.Integer(A)**R(s,2)
    if s==-(m if m%2 else m+1):return S.Symbol(f'C{m}_{s}_{A}')
    assert s+m
    return S.expand((A*s*red(m,s-2,A)+m*red(m-1,s,A+1))/(s+m))
for n in (6,7):
    print('B'+str(n),S.expand(R(n,n+1)*red(n-1,1,1)))
P,Q,R0,T,a=S.symbols('P Q R T a')
for n,k,p,q,r in [(6,R(15,14),-19,67*S.sqrt(2)/14,0),(7,18,-56,18*S.sqrt(3),-S.pi**3/6720)]:
    ex=S.expand(k*(2*T-S.pi**2*a/48-S.pi*P/2))
    assert ex==(-5*S.pi**2*a/224-15*S.pi*P/28+15*T/7 if n==6 else -3*S.pi**2*a/8-9*S.pi*P+36*T)
    print('B'+str(n),'volume replacement:',ex)
# C.1/C.2 in normalized variables. The factor i in Im is retained.
ar,ai,br,bi,cr,ci,dr,di=S.symbols('ar ai br bi cr ci dr di',real=True)
A=ar+S.I*ai; B=br+S.I*bi; C=cr+S.I*ci; D=dr+S.I*di
Re=lambda x:S.expand_complex(x).as_real_imag()[0]
Im=lambda x:S.I*S.expand_complex(x).as_real_imag()[1]
# A,B,C weight one and D weight two, reduced coproduct of D=B tensor C.
p=Im(A*D)-Re(A)*Im(D)-Re(D)*Im(A)-Re(A*B)*Im(C)-Re(B)*Im(A*C)+Re(A*B)*Im(C)+Re(B*A)*Im(C)+Re(B*C)*Im(A)
# In normalized units, real logarithms correspond to imaginary components.
assert S.expand(p+2*S.I*ai*bi*ci)==0
p3=Im(A*B*C)-sum(Re(x)*Im(y*z)+Re(y*z)*Im(x) for x,y,z in [(A,B,C),(B,A,C),(C,A,B)])+2*(Re(A*B)*Im(C)+Re(A*C)*Im(B)+Re(B*C)*Im(A))
assert S.expand(p3+4*S.I*ai*bi*ci)==0
print('C.1/C.2 product arithmetic verified in normalized coordinates.')
