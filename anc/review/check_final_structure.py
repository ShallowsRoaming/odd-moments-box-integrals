"""Exact check of geometric adjugate, branch-program row data and evaluator arithmetic.
Run with argument pointing to extracted v0.4 or v0.5 source. No numeric polylogs.
"""
import ast, importlib, itertools, sys
from pathlib import Path
from functools import lru_cache
import sympy as S
R=S.Rational
root=Path(sys.argv[1]).resolve()/'anc'
z=S.symbols('z'); w=z*z
G=S.eye(6)
for j,h in enumerate([z,1/S.sqrt(2),R(1,2),R(1,2),R(1,2)]):G[j,j+1]=G[j+1,j]=-h
A,B,C,D=[1-k*w for k in (1,2,3,4)];r=S.sqrt(2)
J=S.Matrix([[1,5*z,4*r*z,3*r*z,2*r*z,r*z],[5*z,5,4*r,3*r,2*r,r],[4*r*z,4*r,8*A,6*A,4*A,2*A],[3*r*z,3*r,6*A,6*B,4*B,2*B],[2*r*z,2*r,4*A,4*B,4*C,2*C],[r*z,r,2*A,2*B,2*C,2*D]])
assert (G*J-(1-5*w)*S.eye(6)).applyfunc(S.simplify)==S.zeros(6)
print('Exact displayed adjugate verified by matrix multiplication.',flush=True)
# Prove the pullback identities for both cases, as rational identities.
t,a,b,c=S.symbols('t a b c',nonzero=True)
for az in (False,True):
    qa=t if az else 1-t/a; qc=1-t/c; rr=qa/qc; ri=-c if az else c/a
    Aform=1/t if az else 1/(t-a); Bform=1/(t-b); Cform=1/(t-c)
    for x,y in [(S.diff(qa,t)/qa,Aform),(S.diff(qc,t)/qc,Cform),(S.diff(rr,t)/rr,Aform-Cform),(S.diff(rr,t)/(rr-rr.subs(t,b))-S.diff(rr,t)/(rr-ri),Bform),(S.diff(qa,t)/(qa-qa.subs(t,b)),Bform),(S.diff(qc,t)/(qc-qc.subs(t,b)),Bform)]:assert S.cancel(x-y)==0
    if az:assert S.diff(rr,t).subs(t,0)==1 and S.diff(qa,t)==1
print('12 logarithmic pullbacks and both tangent derivatives verified.',flush=True)
# Run actual evaluator's arithmetic in a formal polynomial ring, keeping each ordered
# log and polylog average as a distinct indeterminate. Compare with an independent
# implementation of the mathematical equations and the original audit argument list.
for n,directory,filename in [(6,root,'box6_finite'),(7,root/'box7_certificate','box7_fixed_value')]:
    sys.path.insert(0,str(directory))
    au=importlib.import_module(f'box{n}_algebraic_certificate'); lc=importlib.import_module(f'box{n}_log_certificate'); ev=importlib.import_module(filename)
    W=au.w; F=W/(5*W-1); E=(1-W)/(5*W-1); H=(1-3*W)/(5*W-1); L0=W/(W-1); N=W/(3*W-1)
    rows=[(1,F,1),(-1,3*F,R(1,3)),(1,3*E,-L0/3),(-1,E/3,-3*L0),(-1,5*F,-R(3,5),-R(1,3)),(1,5*F,-R(1,15),-3),(-1,5*F,-R(3,5),-R(1,3)),(1,3*F,-1,-R(1,3)),(1,3*F,-R(1,3),-1),(-1,F,-R(1,3),-3),(1,F,-3,-R(1,3)),(-1,F,-1,-1),(-1,3*E,L0,-R(1,3)),(-1,3*E,-R(1,3),L0),(1,E/3,L0,-3),(1,E/3,-3,L0),(-1,H,3*N,-R(1,3)),(1,H,N,-1),(-1,H,-(W-1)/(3*W-1),L0)]
    for k,(sg,*rs) in enumerate(rows):
        actual=au.enumerate_term(k,au.terms[k][1]).rads
        assert sg==au.terms[k][0] and all(S.cancel(x-y)==0 for x,y in zip(rs,actual))
    src=ast.parse((directory/(filename+'.py')).read_text()); f=next(x for x in src.body if isinstance(x,ast.FunctionDef) and x.name=='finite_value')
    defs=[x for x in f.body if isinstance(x,ast.FunctionDef) and x.name in ('Phi','Psi','H')]; outer=next(x for x in f.body if isinstance(x,ast.For)); outer.body[0]=ast.parse('roots = verified_roots(k,sign,rows)').body[0]
    logs=[];polys=[];pos=[None];subs={}; Z=S.Symbol('Zeta3')
    def log_sym(p,m):
        i=len(logs);logs.append((pos[0],p,m));return S.Symbol('l'+str(i))
    def poly_sym(p,m):
        i=len(polys);polys.append((pos[0],p,m));return S.Symbol('d'+str(i)),S.Symbol('t'+str(i))
    def verified_roots(k,sign,rows):
        pos[0]=k; expected_sign,raw=au.terms[k];assert sign==expected_sign
        audit=au.enumerate_term(k,raw);subs.clear();result=[]
        for X,rad,(num,den,sg,flip) in zip(au.XYZ,audit.rads,rows):
            st,en,*_=lc.root_info(rad);assert rad.subs(W,au.END)==R(num,den)
            assert S.simplify(en-sg*S.sqrt(R(num,den)))==0 and flip==(-1 if rad.subs(W,au.START)<0 else 1)
            subs[X]=en;result.append((X,flip))
        return result
    class Exact:
        mpf=mpc=staticmethod(R);zeta=staticmethod(lambda k:Z);fprod=staticmethod(S.prod)
        almosteq=staticmethod(lambda x,y:S.simplify(x.subs(subs)-y)==0)
    one=(S.Integer(1),)*2;zero=(S.Integer(0),)*2
    env=dict(mp=Exact,one=one,zero=zero,L=log_sym,PL=poly_sym,ROOTS=ev.ROOTS,vals=[],itertools=itertools,verified_roots=verified_roots)
    exec(compile(ast.Module(body=defs+[outer],type_ignores=[]),filename,'exec'),env)
    # Formula from eq:Gfinite, eq:reg1, eq:reg0. Independent of evaluator AST.
    expected_logs=[];expected_polys=[]
    @lru_cache(None)
    def same(a,b):return a==b or S.cancel(a-b)==0
    def l(q):
        j=len(expected_logs); expected_logs.append((pos[0],*q));return S.Symbol('l'+str(j))
    def poly(q):
        j=len(expected_polys);expected_polys.append((pos[0],*q));return S.Symbol('d'+str(j)),S.Symbol('t'+str(j))
    def div(x,y):return tuple(p/q for p,q in zip(x,y))
    def minus(x,y):return tuple(p-q for p,q in zip(x,y))
    def neg(x):return tuple(-p for p in x)
    def phi(q,d):
        if q==zero:return 0
        x=div(q,d);u,v,h=l(q),l(x),l(minus(one,x));p2,p3=poly(x)
        return -2*p3+2*v*p2+2*(2*u**2-2*u*v+v**2)*h
    def psi(q,d,L):
        x=div(q,d);u,v,h=l(q),l(x),l(minus(one,x));return 2*L*(2*u-v)*h
    def word(a,b,c):
        if all(Exact.almosteq(x,1) for x in b):
            C=div(one,c);dc=minus(one,C);V=l(dc)
            if a[0] is None:return Z+phi(one,dc)/2-phi(div(one,dc),neg(c))/2-2*V**2*l(C)
            A=div(one,a);da=minus(one,A);U=l(da);dr=div(da,dc);ri=div(c,a)
            ha,hc,hr=l(div(neg(A),da)),l(div(neg(C),dc)),l(div(minus(C,A),tuple(p*q for p,q in zip(da,dc))))
            return Z-2*U**2*ha+(4*U*V-2*V**2)*hc+2*(U-V)**2*hr-phi(dr,ri)/2-psi(one,dc,U)+phi(one,da)/2+phi(one,dc)/2-phi(one,dr)/2+phi(one,ri)/2
        qa=lambda t:t if a[0] is None else minus(one,div(t,a));qc=lambda t:minus(one,div(t,c));rr=lambda t:div(qa(t),qc(t));ri=neg(c) if a[0] is None else div(c,a);L=l(qa(one))
        def delta(fun,q,d):return fun(q(one),d)-fun(q(zero),d)
        return delta(lambda q,d:psi(q,d,L),qc,qc(b))-delta(phi,qa,qa(b))/2-delta(phi,qc,qc(b))/2+delta(phi,rr,rr(b))/2-delta(phi,rr,ri)/2
    for k,(sign,rr) in enumerate(ev.ROOTS):
        roots=verified_roots(k,sign,rr);total=0
        for signs in itertools.product((1,-1),repeat=len(roots)):
            args=[(sn*r,sn*fl*r) for sn,(r,fl) in zip(signs,roots)];x,y=args[:2]
            if k<4:a=(None,None);b=div(one,y);c=div(b,x);fac=R(1,4)
            else:
                a=div(one,args[2]);b=div(a,y);c=div(b,x);fac=-R(1,8)
            total+=sign*S.prod(signs)*fac*word(a,b,c)
        assert S.expand(total-env['vals'][k])==0,(n,k)
    for typ,actual,expected in [('log',logs,expected_logs),('polylog',polys,expected_polys)]:
        assert len(actual)==len(expected)
        for (k,p,m),(kk,pp,mm) in zip(actual,expected):assert k==kk and same(p,pp) and same(m,mm)
    # Compare the exact same arguments to the independent certificate enumerator.
    for typ,actual in [('logs',logs),('polys',polys)]:
        wanted=[]
        for k,(_,raw) in enumerate(au.terms):wanted.extend((k,p,m) for p,m in getattr(au.enumerate_term(k,raw),typ))
        assert len(actual)==len(wanted)
        for (k,p,m),(kk,pp,mm) in zip(actual,wanted):assert k==kk and same(p,pp) and same(m,mm)
    print(f'n={n}: all 19 row functions, ordered argument pairs ({len(logs)}, {len(polys)}) and formal polynomial values agree exactly.',flush=True)
    sys.path.pop(0)
