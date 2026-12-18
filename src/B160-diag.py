import numpy as np
from itertools import pairwise,product
from scipy.optimize import differential_evolution
I=float; sq=np.sqrt; pos=lambda x:np.maximum(x,0);cap=np.minimum
rows=[(28,.040,.105,1.69,2.64,3.88,.23,1.53),(28,.040,.12,1.61,2.38,3.80,.17,1.50),(28,.045,.125,1.70,2.54,3.32,.19,1.55),(28,.045,.135,1.66,2.40,3.02,.17,1.53),(28,.050,.147,1.685,2.403,2.88,.145,1.56),(28,.055,.172,1.66,2.186,1.91,.10,1.55)]
def Imax(x,y):return np.maximum(x,y)
def Imin(x,y):return -Imax(-x,-y)
def clip(x,a,b):return Imax(a,Imin(b,x))
def bound(t,P,l0,l,e,g,E,row,b0,b,y0,Y,r0,r1):
 V,amp,phi,K,C,H0,D0,Wf=map(I,rows[row])
 u=(I(8)/3)/(phi*g)
 l0=Imax(l0,I(.1)/P)
 Y=Imin(Y,I(.99)-Imax(Imax(I(.1),t*l0)/I(1.432),t/I(3.100)))
 mask=(Y>=y0)
 Y=Imax(Y,y0)

 B=b*b*Y; a=b*Y; rho=I(.4628)-I(.110)*P; rp=I(.4628)-I(.110)*t; d=I(.4616)-I(.107)*P
 Ux=sq(Imin(I(1),rp*(1-I(.674)*I(1.303)*l0)/(d-I(.324531))))
 L=sq(l/I(.9375)); A=l+r1*L
 Q=Imax(I(.9339),1-b*b*(Y+l*P)); v=P*(l/2+r1*L+r1*r1/I(1.875)); m=sq(Q-b*b*v)
 h=P*A+Y*(1-m)
 rc=Imax(r0,I(.840)*L/I(5.222))
 N=b*b*(I(2.611)*(1-rc*rc)+I(.840)*(l+rc*L))/I(1.6925)
 Nx=P*(I(4)/3*(1-r0*r0)+I(.246)*A)/I(1.6925)
 mu=b*sq(((P+Y-b0*b0*Y*(Y+2*l0*t)+b*sq(Nx*v/Q))/(2*sq(Q)-1))**2+Nx)
 z=cap((mu+sq(mu*mu+4*b*sq(I(.62)*P)))**2/4,I(.300))
 mu=cap(mu,I(.382)); rs=z/sq(.8169)
 U0=1+(I(.0012)+e*e*Y*(1-I(1.9339)*b0*b0*Y))/d
 F=1/K+(C-K)/K**2*(1-Q)+D0*b*b*h
 bc=b*b*sq(rp*P*I(1.225))/(1-B)
 mu0=(1-E)*mu+E*I(.25)
 bm=clip(mu0/(I(1.9339)*y0),b0,b)
 g0=I(1.1424)*(1-bm*mu0)*sq(rho/(1-I(1.9339)*bm*bm*y0))
 Wmin=K-C*(1-Q)
 J=U0/(2*g)
 U=(I(.4815)-d)*U0
 gain=I(.895)+I(.105)*rs/m
 beta=gain*sq(Q)/m*sq(z*b*(sq(z)-I(.4815)*b))/(m-rs)
 valid=(sq(z)-I(.97)*b>0)&(Wmin-I(.4815)*Wf>0)
 kk=(Wmin*I(.674)/I(.4616)+Wf*I(.2969))/(2*g)
 AT=gain*sq(Q)/m*I(.4815)*b/(m-rs)
 S=[];ds=[]
 for T in [t,P]:
  te=e*b0*sq(T)
  C1=(1-E)**2*(u/3+mu/(4*te))+E**2*(V+I(2.702))/(2*g)
  c0=sq(Q)/m*sq(N*T)*sq(Ux**2+(e*a+(Ux+e*a)*rs/(m-rs))**2)+bc*b*sq(v)/m*T/P
  Z0=I(.22); A1=C1*(1+Z0); A2=C1*(1+1/Z0)*AT*AT
  D=kk-I(.297)*A2-A1*beta*beta;ds.append(D)
  D=np.maximum(D,1e-12)
  C2=A2*U+A1*c0*c0*(kk-I(.297)*A2)/D
  W0=K-C*b0*b0*(y0+l0*T)+H0*b*b*(T*l+Y*(1-m))
  C3=(W0*U0-Wf*(I(.0199)+I(.107)*t)*U0-pos(e*(1-B)-bc)**2/F)/(2*g)
  Xr=I(.642)/(2*u)
  Yr=I(.278667)*L/(2*u)+H0*b*b*T*L*J
  rs0=clip(Yr/(2*Xr),r0,r1)
  Cr=Yr*rs0-Xr*rs0*rs0
  Ch=(bc*bc*(V+I(2.702))+I(11.021)*b*b*(T*A+Y*(1-m))*(Ux+e*a)**2)*E**2/(2*g)+e*a*(mu/m)**2*b*v/4*sq(T)/P
  lhs=np.minimum.reduce([g0*sq(ll)+e*(1-B*ll)*sq(T)-(I(.2401)*g/2+I(.1393335)/u+u*e*e*b*b*T/2)*ll for ll in [l0,l]])
  S.append(lhs-(C2+C3+Ch+Cr+I(1.074)/u))
 guard=amp*g-b*sq(P*(1+e*e*Y*(1-I(1.9339)*b0*b0*Y)/rho))
 return np.min(np.where(mask,np.where(valid,np.minimum.reduce(S),-1),1)),np.min(np.where(mask,guard,1)),np.min(np.where(mask,np.minimum.reduce(ds),1))
def grid(bcuts,ycuts,rcuts):
 return np.array([(*b,*y,*r) for b,y,r in product(pairwise(bcuts),pairwise(ycuts),pairwise(rcuts))],float).T
grid0=grid([.22,.228,.235,.242,.246],[.5,.68,.76,.81,.86,.90,.94,.99],[0,.17,.31,.46,.63,.8,1])
grid1=grid(np.linspace(.22,.246,9),np.linspace(.5,.99,24),np.linspace(0,1,18))
def obj(v,box,row):
 e,g,E=v
 p,q=l=0,0
 S,A,D=bound(*box,e,g,E,row,*grid0)
 return -min(S,A*2,D/20)
def go(box):
 if (box[1]*box[3]<.1):return (box,None)
 out=[]
 for row in range(6):
  z=differential_evolution(obj,[(.15,1.4),(2.,7.),(.12,.68)],args=(box,row),popsize=6,maxiter=47,tol=1e-5,polish=False,seed=314+row)
  out.append((float(-z.fun),row,*z.x))
 res=max(out)
 ans=bound(*box,*res[2:],res[1],*grid1)
 return box,(res,ans)
if __name__=="__main__":
 import multiprocessing as mp
 boxes=[(p0,p1,l0,l1) for p0,p1 in pairwise([.1,.122,.15,.18,.213,.246,.278,.305,.330,.360]) for l0,l1 in pairwise([.375,.60,.72,.82,.88,.9241])]
 with mp.Pool(8) as pool:
  for out in pool.imap(go,boxes):
   print(out,flush=True)
