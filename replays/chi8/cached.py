import os,sys,pathlib,math,re,time
os.environ['OPENBLAS_NUM_THREADS']='1'
from flint import fmpz_poly as Poly,fmpz
from fractions import Fraction as F
from functools import lru_cache
from math import lcm,gcd,comb
import numpy as np
def num(x):
 if isinstance(x,P): return x
 assert not isinstance(x,float)
 z=F(x)
 return P([z.numerator],z.denominator)
class P:
 __slots__=("z","n")
 def __init__(self,a,n=1):
  self.z=a if type(a)==Poly else Poly(a)
  self.n=n
  assert n>0
 @property
 def a(self):
  return np.array([int(self.z[i]) for i in range(max(5,len(self.z)))],dtype=object)
 def __add__(self,x):
  x=num(x);u=lcm(x.n,self.n);return P(self.z*(u//self.n)+x.z*(u//x.n),u)
 def __neg__(self):return P(-self.z,self.n)
 def __sub__(self,x):return self+(-num(x))
 def __rsub__(self,x):return num(x)+(-self)
 def __mul__(self,x):
  x=num(x);return P(self.z*x.z,self.n*x.n)
 def __pow__(self,j):
  assert j>=0;return P(self.z**j,self.n**j)
 def __truediv__(self,x):return self*F(1,x)
 __rmul__=__mul__
 __radd__=__add__
one=Poly([1,1])
@lru_cache(None)
def fastgrid(a,b):
 q=lcm(a.denominator,b.denominator)
 return q,Poly([int(a*q),int((b-a)*q)]),[fmpz(q)**(96-i) for i in range(97)]
def midgrid(a,b):return (fastgrid(a,(a+b)/2),fastgrid((a+b)/2,b))
def Bv(G,A):
 if not isinstance(G,tuple):return G[:,:len(A.z)]@A.a[:len(A.z)]
 m=len(A.z);assert m<=97
 out=[]
 for q,T,sc in G:
  f=Poly([z*w for z,w in zip(A.z,sc)])(T)
  v=Poly([0]*(97-len(f))+f.coeffs()[::-1])(one)
  out.extend([v[i] for i in range(96,-1,-1)])
 return np.array(out,dtype=object)
def module(f):
 s=f.read_text(); a=s.index('def grid(');e=s.index('def Bv(')
 s=s[:s.index('def num(')]+s[a:e].split('def midgrid(')[0]+s[s.index('cstar=',e):]
 s=re.sub(r'  G=np.vstack\(\[gc\(a,l0\),gc\(l0,b\)\]\).*','  G=midgrid(a,b)',s)
 # Entire raw radial polynomials no longer depend on y in the tail. Reuse them.
 if not f.name.startswith('G107'):
  start=s.index("  W=F('.43082928')-tail")
  end=s.index("   aa=(interp",start)
  chunk=s[start:end].replace('   vals=np.array([[build(k+l) for k,l in zip(base,extra)] for extra in angs])','   polys.append([[k+l for k,l in zip(base,extra)] for extra in angs])')
  assert 'polys.append' in chunk
  chunk=chunk.replace('  def build(s):return Bv(G,s)*Z//(T*s.n)\n','')
  s=s[:start]+"  if y<=15:\n   polys=[]\n"+''.join(' '+ln+'\n' for ln in chunk.splitlines())+"  def build(obj):return Bv(G,obj)*Z//(T*obj.n)\n  for q,both in enumerate(polys):\n   vals=np.array([[build(z) for z in case] for case in both])\n"+s[end:]
 s=s.split('if __name__')[0].replace('\nrun(ROWS)','')
 g=globals().copy()
 exec(compile(s,str(f),'exec'),g)
 return g
if __name__=='__main__':
 files=sorted([p for p in pathlib.Path('../outer').glob('*replay.py') if not p.name.startswith('S097')])
 for f in files:
  if sys.argv[1:] and not any(f.name.startswith(t+'-') for t in sys.argv[1:]):continue
  t=time.process_time()
  g=module(f)
  print(f.name,len(g['ROWS']),'init',time.process_time()-t,flush=True)
  for j,row in enumerate(g['ROWS']):
   stamp=pathlib.Path(f.stem+'-'+str(j)+'.ok')
   if stamp.exists():continue
   g['run']([row])
   stamp.write_text(str(row[:4])+'\n')
   print('OK',f.stem,j,round(time.process_time()-t,3),flush=True)
