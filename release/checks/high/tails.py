"""Expand the finite p<=1 tails as rational functions, then take Bernstein
coefficients directly from powers. This is separate from grid interpolation.
Run in the proof bundle with Python, SymPy. Uses the exact 'value' formulas.
"""
import ast
from math import comb
from pathlib import Path
from sympy import QQ
from sympy.polys.fields import field
from domains import bands

def rat(x):
    a,b=__import__('fractions').Fraction(str(x)).as_integer_ratio()
    return QQ(a,b)

def check_band(band):
    k,n,p0,_,_,_,tail,cen,_=band
    last=1/rat(tail)
    path=Path('replays')/f'tie{k}'/(cen[0]+'.py')
    tree=ast.parse(path.read_text())
    fun=next(x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name=='value')
    env=dict(f=rat,Q=QQ,_audit_divide=lambda a,b:a/b)
    exec(compile(ast.Module([fun],[]),str(path),'exec'),env)
    def cuts(s):return list(map(rat,s.split()))
    scut,ccut=[],[]
    pcut=[rat(p0),rat(1)]
    if k==14 or (k==16 and n==17):
        ccut=cuts('2')
    elif k==15 and n>16:
        ccut=cuts('2.1 1.45')
        scut=cuts('.45')
        pcut.insert(1,rat('.47' if n==21 else '.44'))
    elif k==15 or n>=25:
        ccut=cuts('6 3.3 2.8 2 1.5')
        scut=cuts('.04 .125 .2 .45')
        if k==15:pcut.insert(1,rat('.33'))
    elif n==18:
        ccut=cuts('3 2')
        scut=cuts('.15')
    else:
        ccut=cuts('3 2 1.5')
        scut=cuts('.15 .45')
        if n in (19,21,22):pcut[0]=rat('.29' if n==22 else '.30')
    assert pcut[0]<=rat(p0)
    scut=[rat(0)]+scut+[last]
    assert len(scut)==1+len(ccut)
    ds=10 if k==15 and n>16 else 14
    dp=9 if k==16 and n<=19 else 10
    _,x,y=field("x,y", QQ)
    degrees=set()
    minima=[]
    # For x^i the coefficient at j in the degree-d Bernstein basis is
    # (j choose i)/(d choose i), zero when i>j. Apply on both axes.
    def transform(d):
        return [[QQ(comb(j,i),comb(d,i)) for i in range(j+1)] for j in range(d+1)]
    sx,py=transform(ds),transform(dp)
    for i,C in enumerate(ccut):
        a,b=scut[i:i+2]
        for lo,hi in zip(pcut,pcut[1:]):
            env.update(a=a,b=b,C=C,p0=lo,p1=hi,sm=hi==rat('.33'))
            v=env['value'](x,y)
            assert v.denom.is_ground and v.denom[(0,0)]>0
            num=v.numer
            degree=num.degrees()
            assert degree[0]<=ds and degree[1]<=dp
            degrees.add(degree)
            # Translate powers to [0,1]^2 first. Use the exact common denominator.
            A=num.ring.gens
            poly=num.compose([(A[0],a+(b-a)*A[0]),(A[1],lo+(hi-lo)*A[1])])
            zero=QQ(0)
            intermediate=[[sum(z*poly.get((i,h),zero) for i,z in enumerate(row)) for h in range(dp+1)] for row in sx]
            m=min(sum(z*line[h] for h,z in enumerate(row)) for line in intermediate for row in py)/v.denom[(0,0)]
            assert m>0,(k,n,i,lo,m)
            minima.append(m)
    print(f'{path} {len(minima)} pieces, degrees {degrees}, minimum {min(minima)}',flush=True)
    return len(minima)

if __name__=='__main__':
    count=sum(check_band(b) for b in bands)
    print(count,'sets of strictly positive Bernstein coefficients')
