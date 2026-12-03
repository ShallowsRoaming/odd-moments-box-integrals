#!/usr/bin/env python3
"""Check all 53 stored endpoint square roots and initial conjugation signs."""
import sympy as S
from box7_log_certificate import root_info, terms,w,START,END
from box7_algebraic_certificate import enumerate_term
from box7_fixed_value import ROOTS
count=0
for k,(sg,raw) in enumerate(terms):
    rad=enumerate_term(k,raw).rads
    if k<4:rad=rad[:2]
    rr=[]
    for r in rad:
        st,en,*_=root_info(r)
        q=r.subs(w,END)
        flip=-1 if r.subs(w,START)<0 else 1
        sig=S.simplify(en/S.sqrt(q));assert sig in (-1,1)
        assert S.simplify(st**2-r.subs(w,START))==0
        assert S.simplify(en**2-q)==0
        rr.append((int(q.p),int(q.q),int(sig),int(flip)))
        count+=1
    assert (sg,rr)==ROOTS[k]
assert count==53
print('CERTIFIED all 53 endpoint root entries, including initial conjugation signs.')
