from fractions import Fraction as F
from pathlib import Path
import ast
src = Path('src')
def q(x): return F(str(x))
def literal(name, key):
    for v in ast.walk(ast.parse((src/name).read_text())):
        if isinstance(v, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == key for t in v.targets):
            return ast.literal_eval(v.value)
    raise ValueError((name, key))
def strings(name):
    for v in ast.parse((src/name).read_text()).body:
        if isinstance(v, ast.For) and isinstance(v.iter, ast.Call) \
           and getattr(v.iter.func, 'id', None) == 'enumerate':
            return ast.literal_eval(v.iter.args[0])
    raise ValueError(name)
out = []
def keep(name, row, k, K, loss):
    gap = K-loss
    assert gap > 0
    out.append((name,row,k,(loss*10**6).__ceil__(),
                (gap*10**6).__floor__(),gap))
for i,v in enumerate(literal('S99u.py','rows'),1):
    k=v[0]
    a0,a1,w,g,el,A,c,J0,J1,z,be,p0,eta,s,u,ga,da,db,phi,qq,j = map(q,v[1:])
    K=q('1.5' if c==1 else '1.991')
    assert min(a0,c,qq,j,z+be)>0
    keep('S99u',i,k,K,c*qq/(4*(z+be)))
for i,v in enumerate(literal('S99w.py','rows'),1):
    k=v[0]
    a0,a1,w,g,el,nu,m,ep,ev,shift,vr,z,be,j,p,c,A,s,u,al,t,rho,ga,th,qq,xi,tau,eta,da,db = map(q,v[1:])
    assert 2*z+2*al+al*al>0 and min(t,qq,j,A,tau)>0
    K=1+c-q('2.66')/(4*q('4.9')*A)
    keep('S99w',i,k,K,c*qq/(4*(z+be)))
for i,v in enumerate(literal('R236.py','data'),1):
    k,a0,a1,w,el,ep,m,nu,T,g,ev,vr,z,be,j,p,c,A,s,u,al,t,rho,ga,th,qq,xi,tau,eta,dummy,bal,da,db = map(F,v.split())
    special=(i-1)%3==0
    om=q('5.4' if special else '4.9')
    C=q('2.84' if special else '2.66')
    err=q('.00004') if special else F(0)
    l=q('.33492' if k==9 else '.31766')
    assert 2*z+2*al+al*al>0 and min(t,qq,j,A,tau)>0
    K=1+c-C/(4*om*A)
    loss=c*qq/(4*(z+be))+qq*err/(8*om*A*a0*l*(z+be))
    keep('R236',i,int(k),K,loss)
for name,om,C in [('G286','5.87','3.26'),('G287','6.82','3.78')]:
    for i,v in enumerate(strings(name+'.py'),1):
        v=list(map(F,v.split()))
        l,U,a0,a1,m,P,nu,g,cr,el,FF,GG,d0,Lm,z,be,j,p,c,A,s,u,al,t,rho,ga,th,qq,xi,tau,eta,o=v[:32]
        assert 2*z+2*al+al*al>0 and min(t,qq,j,A,tau)>0
        if name=='G287':
            psi=v[32]
            assert 2*psi-q('1.703')*U*psi*psi>0
        K=1+c-q(C)/(4*q(om)*A)-o
        keep(name,i,9 if i==1 else 10,K,c*qq/(4*(z+be)))
assert len(out)==20
assert min(v[-1] for v in out)>F(462414,10**6)
for name,row,k,loss_up,reserve_down,_ in out:
    print(name,row,k,loss_up,reserve_down)
