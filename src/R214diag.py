import numpy as np, math
nu=1.225;mu=.04675
def hinge(t):
 if t<=.18:return 0,0
 if t<.73:return .33*.73**2*((t-.18)/.55)**3, 3*.33*.73**2*(t-.18)**2/.55**3
 if t<.83:return t*t*(.33+.30*(t-.73)),t*(2*(.33+.30*(t-.73))+.30*t)
 return .36*t*t,.72*t




def data(z,t,s,a=.239,M=1.284,B=.262,u0=.027,ramp=.00081,K=0,DF=0,full=False,case=1,mode=1,debug=False):
 t=max(.000001,t)
 p=1-t*t
 T=(.212*z+math.sqrt((1.30-.212**2)*(1.30-z*z)))/1.30
 T=(a*z+math.sqrt((M-a*a)*(M-z*z)))/M
 X=T**3+.17*(1-T*T)
 g,gp=hinge(t)
 u=1/s
 q=max(0,min(1,(.96-z)/.71));b=1-q;r=b*b*(1+q*(.18+.4*b+.30*b**4))
 rp=(2.36*b+.66*b**2-1.6*b**3+1.8*b**5-2.1*b**6)/.71 if z<.96 else 0
 eta=.2*r*(1-r)*(1-.4*r**5);e=.2*(2*r-1+.4*r**5*(6-7*r))
 Y=2.4*z*max(.96-z,0)
 u=1/s;theta=B*t/(1-B*min(s*t,2.10));D=u+theta 
 knot=[1.11,1.18,1.23,1.29,1.36,1.44,999];nodes=[1.054,1.079,1.130,1.175,1.208,1.225,1.225]
 j=next(i for i,v in enumerate(knot) if s<v)-1;ns=(nodes[j+1]-nodes[j])/(knot[j+1]-knot[j])
 nu=nodes[j]+ns*(s-knot[j]);nd=ns*s
 j=int(s>=1.18)
 l0=.57+.08*j;h0=.67+.065*j
 jl=.623*u**.70;jh=.35*s*(1-s/4) 
 delta=1.28-.35*s*(1-s/8)-.89*u**.70
 f=.10+.47525*u-.015*max(0,1-1.18*u)
 c1=.0549/1.82;c2=1.06*.623**2/1.58;c3=(.57**2-.22**2)/1.82;c4=(.65**2-.57**2)/1.82
 df=(-.075688-.0544*(.2591-a) if not DF else -.083478+.0544*(a-.131))
 p0=c1+c3+j*c4+(.2079-c1+c2-c3*1.015**1.82-j*c4*1.18**1.82)*u**1.82-c2*u**3.4
 pl=p0+df*u*u;ph=.67**2+.1225*(1-s/8)+(.735**2-.67**2)*j*(1-1.18*u)
 al=.0065-.82*p0-df*u*u-(theta-.06*u)*u*jl**2
 ah=.1225*(1-s/4)-u*D*jh**2
 Yy=r*pl+(1-r)*ph-u*eta+Y
 Z=u*u0*5*min(max(0,s-1.18),.37) if .4<z<.6 else 0
 U=(u0 if 1.18<=s<1.55 else 0)*min(1,max(0,(z-.4)*5))
 N=rp**2*(f*f+u*D*delta**2)
 L=rp*(pl-ph+2*f*(l0+(h0-l0)*(1-r))+u*e-2*u*D*delta*(r*jl+(1-r)*jh))-z*Z-U
 C=2.4*(z<.96)-N-Z
 A=r*al+(1-r)*ah+r*(1-r)*((h0-l0)**2+u*D*(jl-jh)**2)-z*U

 if z<.74 and t<.953: A-=.0015;Yy-=.036
 q=T*hinge(T)[0]
 Q=(q-t*g)*case
 H=Yy-.006-nu*(t*g+Q)
 k1=H+mu*t*t;k2=3*H-mu*t*t+2*nu*g/t
 S=6.8*(1-.5*t*t)
 I=(4*mu*t+2*nu*g/t**2)/S
 I+=(2*nu*g/(46*t**3) if T<.73 else 0)
 Rm=math.sqrt(p)
 slope=4 if t>=.70 else 2.60
 gamma=2*nu-(4*nu+nd)**2/(4*(slope+2)*nu)
 E=2*mu*t;W=k1+nu*gp
 def f(Y):
  U1=Y*a+E*t**2+2*nu*gp*t-nd*g
  V=Y*(z-t*a)+E*(X-t**3)
  B=Y*Y*(M-a*a)+E*E*Rm*(X-t**3)+2*E*Y*a*p
  D0=(2*k2-V)/p
  K=W+t*t*(k2/p+I)
  F=U1+t*D0+2*I*t
  vi=F/(2*K)
  slopeJ=(2*k2*(1-t*vi)-V)/p
  A0=A-H-mu*(1-2*t*t)+nu*gp*t*t-nd*t*g+gamma*Q+Y*z-(L+Y)**2/(4*C)
  out=A0-B/(4*k2)+D0*D0*p/(4*k2)+I-F*F/(4*K)
  return out,slopeJ
 A0=f(0)[0]
 Y=(f(-1)[0]-f(1)[0])/(2*(f(1)[0]+f(-1)[0]-2*A0))
 yy=max(0,Y) if mode else 0
 sc,J=f(yy)
 if debug: print('t,z,s,g,gamm,H,K2,Q,Y,sc,j,A0,L')
 return sc,t,z,s,Y,J,Q,gamma,H,k2,DF,case,A0,L

def TU(z):
 return (.676+1.36*(.96-z)-1.9*(.96-z)**2) if z>=.74 else (.96457-.25582*(z-.53)-.51693*(z-.53)**2-.25747*(z-.53)**3 if z<=.65 else .82650-.68645*(z-.82)-1.03283*(z-.82)**2-1.25918*(z-.82)**3)
def best(z,aa=.239,MM=1.284):
 T=(aa*z+math.sqrt((MM-aa*aa)*(MM-z*z)))/MM
 return min(data(z,t,s,a=aa,M=MM,DF=u,case=case) for s in [1.14,1.17999,1.18,1.2299,1.23,1.28999,1.29,1.35999,1.36,1.43999,1.44,1.549999] for u in [0,1] for case in (0,1) for t in [x for x in [.65,.68,.7,.729999,.73,.79,.82999,.83,.919,.95299,T] if x<=T])

for MM,aa in [(1.225,.239),(1.244,.2231),(1.27,.213),(1.280,.204),(1.284,.201),(1.284,.164)]:
 print(MM,aa)
 for z in [.40,.735,.765,.79,.8,.805,.81,.815,.82,.84,.86,.88,.91,.96-1e-8]:
  a=best(z,aa=aa,MM=MM);print(" ".join(f"{v:.5f}" for v in a[:6]))