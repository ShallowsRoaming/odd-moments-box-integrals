#!/usr/bin/env python3
"""Exact generic-position and geometric checks for v0.4."""
import sympy as S
from itertools import combinations
R=S.Rational
z=S.symbols('z')
G=S.eye(6)
for i,h in enumerate([z,1/S.sqrt(2),R(1,2),R(1,2),R(1,2)]): G[i,i+1]=G[i+1,i]=-h
assert S.factor(G.det())==(1-5*z*z)/16 or S.simplify(G.det()-(1-5*z*z)/16)==0
G0=G.subs(z,R(7,15)); minors=[G0.extract(j,j).det() for k in range(1,6) for j in combinations(range(6),k)]
assert min(minors)==R(29,1800) and G0.det()==-R(1,180)
print('62 proper principal minors positive; min =',min(minors))
M=G.inv(); p0=[S.Integer(0)]+[S.factor(M[i,5]**2/(M[i,i]*M[5,5])) for i in range(5)]+[S.Integer(1),S.oo]
print('base points:',[x.subs(z,R(7,15)) for x in p0])
# Homogeneous differences: affine p_i-p_j; p_7=[1:0].
def rows(p):
 def d(i,j):
  if i==7: return S.Integer(1)
  if j==7: return S.Integer(-1)
  return p[i]-p[j]
 def r(num,den,sign=-1):
  return sign*S.prod(d(*x) for x in num)/S.prod(d(*x) for x in den)
 def f(a,b,c,e):return r([(0,a),(b,7)],[(0,7),(c,e)])
 # Each entry below is transcribed from Eq. (17) of RSVV, arXiv v2.
 def rr(n,dn,sgn=-1):return r([tuple(map(int,x)) for x in n.split()],[tuple(map(int,x)) for x in dn.split()],sgn)
 terms=[
 (+1,('01 67','07 16'),('16 23 45','12 34 56')),
 (-1,('01 47','07 14'),('14 23 45 67','12 34 47 56')),
 (+1,('03 47','07 34'),('01 23 45 67','03 12 47 56')),
 (-1,('03 67','07 36'),('01 23 36 45','03 12 34 56')),
 (-1,('01 27','07 12'),('23 47','27 34'),('45 67','47 56')),
 (+1,('01 27','07 12'),('23 67','27 36'),('36 45','34 56')),
 (-1,('01 27','07 12'),('25 67','27 56'),('23 45','25 34')),
 (+1,('01 47','07 14'),('14 23','12 34'),('45 67','47 56')),
 (+1,('01 47','07 14'),('45 67','47 56'),('14 23','12 34')),
 (-1,('01 67','07 16'),('16 23','12 36'),('36 45','34 56')),
 (+1,('01 67','07 16'),('16 25','12 56'),('23 45','25 34')),
 (-1,('01 67','07 16'),('16 45','14 56'),('14 23','12 34')),
 (-1,('03 47','07 34'),('01 23','03 12'),('45 67','47 56')),
 (-1,('03 47','07 34'),('45 67','47 56'),('01 23','03 12')),
 (+1,('03 67','07 36'),('01 23','03 12'),('36 45','34 56')),
 (+1,('03 67','07 36'),('36 45','34 56'),('01 23','03 12')),
 (-1,('05 67','07 56'),('01 25','05 12'),('23 45','25 34')),
 (+1,('05 67','07 56'),('01 45','05 14'),('14 23','12 34')),
 (-1,('05 67','07 56'),('03 45','05 34'),('01 23','03 12'))]
 return [(t[0],*[S.factor(rr(*a,sgn=(1 if len(t)==3 and i==1 else -1))) for i,a in enumerate(t[1:])]) for t in terms]
# One exact rational witness for genericity: nonzero contiguous products != 1.
p=[S.Integer(x) for x in [0,31,19,13,7,3,1]]+[S.oo]
count=0
for row in rows(p):
 a=row[1:]
 for i in range(len(a)):
  for j in range(i+1,len(a)+1):
   assert S.prod(a[i:j]) not in (0,1), (row,i,j)
   count+=1
print('generic rational witness:',p,'; contiguous products checked:',count)
w=z*z;F=w/(5*w-1);E=(1-w)/(5*w-1);H=(1-3*w)/(5*w-1);L=w/(w-1);N=w/(3*w-1)
expect=[(1,F,1),(-1,3*F,R(1,3)),(1,3*E,-L/3),(-1,E/3,-3*L),(-1,5*F,-R(3,5),-R(1,3)),(1,5*F,-R(1,15),-3),(-1,5*F,-R(3,5),-R(1,3)),(1,3*F,-1,-R(1,3)),(1,3*F,-R(1,3),-1),(-1,F,-R(1,3),-3),(1,F,-3,-R(1,3)),(-1,F,-1,-1),(-1,3*E,L,-R(1,3)),(-1,3*E,-R(1,3),L),(1,E/3,L,-3),(1,E/3,-3,L),(-1,H,3*N,-R(1,3)),(1,H,N,-1),(-1,H,-(w-1)/(3*w-1),L)]
for actual,expected in zip(rows(p0),expect):
 assert len(actual)==len(expected) and all(S.cancel(a-b)==0 for a,b in zip(actual,expected)), (actual,expected)
print('All 19 parameter rows and signs match v0.3.')
# Recheck Schur complement entries.
Sch=lambda M: S.simplify(M[2:,2:]-M[2:,:2]*M[:2,:2].inv()*M[:2,2:])
J=Sch(G); K=Sch(J)
assert S.simplify(J[0,1]**2/(J[0,0]*J[1,1])-(1-w)/(2*(1-2*w)))==0
assert S.simplify(K[0,1]**2/(K[0,0]*K[1,1])-(1-3*w)/(2*(1-4*w)))==0
print('Schur complements verified.')
