"""Exact FLINT adapter, based on the parent chi8/fast.py; no sign tests removed.

The radial Bernstein transform returns each coefficient times binom(D,i),
not the original common scale. Every use is a same-index ratio and cancels
this positive factor. Spectral grids still use the original exact matrix.
"""
import sys,os,ast,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'vendor'))
os.environ['OPENBLAS_NUM_THREADS']='1'
from flint import fmpz_poly as Poly,fmpz
from fractions import Fraction as F
from functools import lru_cache
from math import lcm,gcd,comb
import numpy as np
def num(x):
    if isinstance(x,P):return x
    assert not isinstance(x,float)
    x=F(x);return P([x.numerator],x.denominator)
class P:
    __slots__=('z','n')
    def __init__(self,a,n=1):
        self.z=a if type(a)==Poly else Poly([int(v) for v in a]);self.n=int(n)
        assert n>0
    @property
    def a(self):return np.array([int(self.z[i]) for i in range(max(5,len(self.z)))],dtype=object)
    def __add__(self,x):
        x=num(x);u=lcm(x.n,self.n);return P(self.z*(u//self.n)+x.z*(u//x.n),u)
    def __neg__(self):return P(-self.z,self.n)
    def __sub__(self,x):return self+(-num(x))
    def __rsub__(self,x):return num(x)+(-self)
    def __mul__(self,x):x=num(x);return P(self.z*x.z,self.n*x.n)
    def __pow__(self,j):assert j>=0;return P(self.z**j,self.n**j)
    def __truediv__(self,x):return self*F(1,x)
    __rmul__=__mul__
    __radd__=__add__
def machinery(D):
    one=Poly([1,1])
    @lru_cache(None)
    def fastgrid(a,b):
        q=lcm(a.denominator,b.denominator)
        return Poly([int(a*q),int((b-a)*q)]),[fmpz(q)**(D-i) for i in range(D+1)]
    def midgrid(a,b):return (fastgrid(a,(a+b)/2),fastgrid((a+b)/2,b))
    def Bv(G,A):
        if not isinstance(G,tuple):return G[:,:len(A.z)]@A.a[:len(A.z)]
        assert len(A.z)<=D+1
        out=[]
        for T,sc in G:
            f=Poly([z*w for z,w in zip(A.z,sc)])(T)
            v=Poly([0]*(D+1-len(f))+f.coeffs()[::-1])(one)
            out.extend([int(v[i]) for i in range(D,-1,-1)])
        return np.array(out,dtype=object)
    return midgrid,Bv
def module(path):
    s=Path(path).read_text();tree=ast.parse(s)
    rownode=next(x for x in tree.body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='ROWS' for t in x.targets))
    s='\n'.join(s.splitlines()[:rownode.end_lineno])+'\n'
    D=64 if 'len(A.a)<=65' in s else 96
    start=s.index('def grid(');end=s.index('def Bv(')
    s=s[:s.index('def num(')]+s[start:end]+s[s.index('cstar=',end):]
    import re
    s=re.sub(r'  G=np.vstack\(\[gc\(a,l0\),gc\(l0,b\)\]\).*','  G=midgrid(a,b)',s)
    midgrid,Bv=machinery(D);g=globals().copy();g.pop('run',None);g.update(midgrid=midgrid,Bv=Bv)
    exec(compile(s,str(path),'exec'),g)
    return g
def run(path):
    g=module(path)
    if 'run' in g:g['run'](g['ROWS'])
    else:
        for row in g['ROWS']:g['verify'](*row)
def knot(path):
    """Use native exact polynomial operations; retain the original directed grid/floors."""
    s=Path(path).read_text();tree=ast.parse(s)
    rownode=next(x for x in tree.body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='rows' for t in x.targets))
    s='\n'.join(s.splitlines()[:rownode.end_lineno])+'\n'
    s=s[:s.index('def num(')]+s[s.index('def grid('):]
    g=globals().copy();exec(compile(s,str(path),'exec'),g)
    for row in g['rows']:assert g['verify'](row)
