"""Exact endpoint collision audit. Usage: python check_degeneracies.py /path/to/extracted/v04"""
import itertools,sys
from pathlib import Path
from collections import Counter
import sympy as S
sys.path.insert(0,str(Path(sys.argv[1])/'anc'))
from box6_branch_audit import terms,w
from box6_log_certificate import cpart
for base in (S.Rational(49,225),S.Integer(-1),S.Rational(-1,2)):
    counts=Counter(); specials=Counter()
    for i,(_,raw) in enumerate(terms,1):
        rad=list(raw)
        if i<=4:rad[1]=-rad[1]
        rad=[S.factor(v.subs(w,base)) for v in rad]
        assert all(v.is_Rational and v!=0 for v in rad)
        def nonzero(v):
            x,y=cpart(S.simplify(v))
            return x.sign() in (-1,1) or y.sign() in (-1,1)
        for sig in itertools.product((1,-1),repeat=len(rad)):
            rt=[s*S.sqrt(r) for s,r in zip(sig,rad)]
            x,y=rt[:2]
            if i<=4:a,b,c=S.Integer(0),1/y,1/(x*y)
            else:
                z=rt[2];a,b,c=1/z,1/(y*z),1/(x*y*z)
            assert all(nonzero(v) for v in (a-b,a-c,b-c,a-1,c-1,b,c))
            if i>4:assert nonzero(a)
            counts['words']+=1
            if not nonzero(b-1):
                assert S.simplify(b-1)==0
                counts['b=1']+=1;specials[i]+=1
            else:counts['ordinary']+=1
    assert counts=={'words':136,'b=1':14,'ordinary':122}
    assert specials=={1:2,10:4,11:4,12:4}
    print(base,dict(counts),'b=1 rows:',dict(specials),flush=True)
