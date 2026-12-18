import numpy as np, math, json
from scipy.special import comb
def bern(z,n):
 u=np.asarray(z)[:,None]
 j=np.arange(n+1)
 return comb(n,j)*u**j*(1-u)**(n-j)
def cheb(n):
 return (1-np.cos(np.arange(n+1)*np.pi/n))/2
def diff(z,n):
 k=np.arange(n+1); D=np.diff(np.eye(n+1),axis=0)*n
 return bern(z,n),bern(z,n-1)@D,bern(z,n-2)@np.diff(D,axis=0)*(n-1)
def initial(b,e,c):
 return 4*(1-1.414213563*(1+b*b/6+(.01990+e*c)*b**4)*(1+b*b/2+b**4/8+.021*b**6)+(1+e*b*b)*(b*b+b**4/3+b**6/15))
def node(x,b,e,c,n):
 A=np.zeros((2*n+2,2*n+2));G=np.zeros(2*n+2)
 A[0,0]=1;G[0]=initial(b,e,c)
 A[1,:2]=[-1,1] 
 A[n,:n+1]=np.eye(n+1)[-1];A[n,n+1]=-1
 A[n+1,n-1:n+3]=[-2,2,1,-1]
 A[-1,-1]=1;G[-1]=4
 for j in range(2):
  z=(1-np.cos((np.arange(n-2+j)+.5)*np.pi/(n-2+j)))/2
  if not j:z=np.r_[0,z[1:]]
  C,H,K=diff(z,n)
  if j:
   s=(1+z)/(1-z)
   K=(1-z[:,None])**4/4*K-(1-z[:,None])**3/2*H
   H=(1-z[:,None])**2/2*H
  else:s=z
  p=1+s*s;R=b/p+2*x*s/p**2
  H1=H.copy()
  if not j:H1[0]=K[0]
  T=-x*x*(s*s/p)[:,None]*K+(p/np.where(s>0,s,1))[:,None]*H1+(x*b*(s*s-1)/p-2*x*x*s/p**2)[:,None]*H+(1+b*R)[:,None]*C
  if not j:sl=slice(2,n);sl2=slice(n+1)
  else:sl=slice(n+2,2*n+1);sl2=slice(n+1,2*n+2)
  A[sl,sl2]=T;G[sl]=4*(1-e*b**3*R)
 return np.linalg.solve(A,G).reshape(2,n+1)
def profile(xl,xh,e,n,dx,db,eps):
 c=.339 if e>0 else .333
 X=cheb(dx); B=cheb(db)
 data=np.array([[node(xl+(xh-xl)*x,.22+.03*b,e,c,n) for b in B] for x in X])
 A=np.einsum('ij,kl,jlmn->ikmn',np.linalg.inv(bern(X,dx)),np.linalg.inv(bern(B,db)),data)-eps
 G=np.rint(A*10**13).astype('int64')
 G[:,:,0,1]=G[:,:,0,0]
 G[:,:,1,0]=G[:,:,0,-1]
 G[:,:,1,1]=3*G[:,:,0,-1]-2*G[:,:,0,-2]
 return G

def candidate():
 return [profile(0.68,0.76,e,32,5,4,0.00002).tolist() for e in [-.0852,.0852]]

print(json.dumps(candidate(),separators=(',',':')))