"""Uniform sign of V238's restored trace. Run with src/ as sole argument."""
import ast
from pathlib import Path
from fractions import Fraction as F
import sys

if not __debug__:
    raise RuntimeError("Run without -O")
src=Path(sys.argv[1])
def rows(name):
    # Extract decimal parameters only. No archived source is executed.
    root=ast.parse((src/(name+'.py')).read_text())
    if name=='G277':
        fields={}
        for fs in ast.walk(root):
            if (isinstance(fs,ast.Assign) and isinstance(fs.targets[0],ast.Tuple)
             and isinstance(fs.value,ast.Call) and isinstance(fs.value.func,ast.Name)
             and fs.value.func.id=='row'):
                args=ast.literal_eval(fs.value.args[0])
                fields.update(zip([x.id for x in fs.targets[0].elts],map(F,args.split()),strict=True))
        return [fields]
    for fs in root.body:
        if isinstance(fs,ast.Assign) and any(isinstance(x,ast.Name) and x.id in ('rows','data') for x in fs.targets):
            vals=ast.literal_eval(fs.value)
            break
        if isinstance(fs,ast.For):
            ptr=fs.iter.args[0] if isinstance(fs.iter,ast.Call) else fs.iter
            if isinstance(ptr,ast.List):
                vals=ast.literal_eval(ptr)
                break
    else:
        raise ValueError(name)
    def labels():
        for x in ast.walk(root):
            if isinstance(x,ast.Assign) and isinstance(x.targets[0],ast.Tuple):
                fields=[v.id for v in x.targets[0].elts]
                if all(t in fields for t in ['a0','a1','z','be','j','c','A']):
                    return fields
        raise ValueError(name)
    fs=labels()
    out=[]
    for v in vals:
        if isinstance(v,str):
            out.append(dict(zip(fs,map(F,v.split()),strict=True)))
        else: # S99u, S99w print their parameter arrays in decimal.
            out.append(dict(zip(['tie']+fs,[F(str(x)) for x in v],strict=True)))
    return out

def check(name,i,d):
    a0,a1,z,be,j,c,A=[d[t] for t in ['a0','a1','z','be','j','c','A']]
    q=d['q0'] if name=='S99u' else d['q']
    assert min(a0,j,c,A,q,z+be)>0 and a0<a1 and z>F('.5')
    if name=='S99u':
        K=F('1.5') if c==1 else F('1.991')
        return K-c*q/(4*(z+be))
    t,al,tau=[d[t] for t in ['t','al','tau']]
    assert min(t,tau)>0
    C=2*z*(1+t)+2*al+2*t*be+al**2
    assert C==2*t*(z+be)+(al+1)**2+2*z-1 and C>2*t*(z+be)
    ang=d.get('Cang')
    eta=F(0)
    sub=F(0)
    if name in ['S99w','R236']:
        l,U=map(F,('.3349 .341' if d['tie']==9 else '.31766 .3229').split())
        ang,om=F('2.66'),F('4.9')
        if name=='R236' and i in (1,4):
            ang,om,eta=F('2.84'),F('5.4'),F('.00004')
            l=F('.33492') if d['tie']==9 else F('.31766')
    elif name in ['G286','G287']:
        l,U=d['l'],d['U']
        ang,om=map(F,('3.26 5.87' if name=='G286' else '3.78 6.82').split())
        sub=d['o']
    elif name in ['R229','R230']:
        l,U=F('.27842'),F('.28194')
        if name=='R229':
            om,eta=F('4.98'),F('.00004')
        else:
            om,ang=F('5.98'),F('3.26')
    elif name in ['R232','R233']:
        l,U=map(F,('.28985 .29381' if d['tie']==12 else '.30281 .30731').split())
        if name=='R232':
            om,ang=F('5.94'),F('3.26')
        else:
            om,ang=F('4.93'),F('2.5682')+F('.27')*d['nu']
    elif name in ['V239','T234','G277']:
        l,U=F('.26824'),F('.2714')
        om=F(5)
        if name!='V239': eta=F('.00002')
        if name=='G277': sub=d['o']
    else:
        raise ValueError(name)
    K=1+c-ang/(4*om*A)-sub
    if name in ['G287','G277']:
        psi=d.get('psi',d.get('ww'))
        assert sub>0 and 2*psi-F('1.703')*U*psi*psi>0 and a1*U<1
    assert c/(2*a1*U)-A*tau*tau>0 and 0<l<U
    loss=(c+eta/(2*om*A*a0*l))*q/(4*(z+be))
    return K-loss

n=0
for group,target in [('S99u S99w R236 G286 G287','.462'),('R229 R230 R232 R233','1.802'),('V239 T234','1.88'),('G277','.60')]:
    for name in group.split():
        vals=[check(name,i,d) for i,d in enumerate(rows(name),1)]
        assert min(vals)>F(target)
        print(name,len(vals),'minimum reserve rounded down in millionths',int(10**6*min(vals)))
        n+=len(vals)
assert n==40
print('All',n,'active parameter rows pass')
