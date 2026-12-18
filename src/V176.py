from fractions import Fraction as F
from math import comb
Q=10**12
def cast(x):return x if isinstance(x,I) else I(x)
class I:
 __slots__=("l","h")
 def __init__(s,x,y=None):
  s.l=F(x)*Q//1;s.h=-((-F(y if y!=None else x)*Q)//1)
 def __neg__(s):return raw(-s.h,-s.l)
 def __add__(s,o):
  o=cast(o);return raw(s.l+o.l,s.h+o.h)
 __radd__=__add__
 def __sub__(s,o):return s+-cast(o)
 def __rsub__(s,o):return cast(o)+-s
 def __mul__(s,o):
  t=cast(o)
  a=s.l*t.l;b=s.l*t.h;c=s.h*t.l;d=s.h*t.h
  return raw(min(a,b,c,d)//Q,-(-max(a,b,c,d)//Q))
 __rmul__=__mul__
 def __truediv__(s,o):
  t=cast(o);assert t.l>0
  return s*raw(Q*Q//t.h,-(-Q*Q//t.l))
 def __rtruediv__(s,o):return cast(o)/s
 def __repr__(s):return f"({s.l/Q:.8f},{s.h/Q:.8f})"
 def __pow__(s,n):
  if n==2:return raw(0 if s.l*s.h<=0 else min(s.l**2,s.h**2)//Q,-(-max(s.l**2,s.h**2)//Q))
  if n==1:return s
  if n==0:return I(1)
  return s**(n//2)*s**(n//2)*s**(n%2) if n>0 else 1/(s**(-n))
def raw(l,h):
 s=I.__new__(I);s.l=l;s.h=h;return s
def root(x):
 l=0;h=2*Q
 while h-l>1:
  a=(l+h)//2
  if a**10<=x*Q**9:l=a
  else:h=a
 return l
def mix(x,y,r):
 a=x+(y-x)*raw(r.l,r.l);b=x+(y-x)*raw(r.h,r.h)
 return raw(min(a.l,b.l),max(a.h,b.h))
def check(s,r,stage,C,d):
 w=I('.062709','.065433');dp=I(0) if outer else I('.245836','.250232')
 if stage<2:
  h0=I('1.28')-I('.155')*s-I('.235')*s**2
  p0=-I('.155')-I('.47')*s;j0=p0+I('.002')*s;j0s=-I('.468')
  M=s;MS=I(1)
  kn=['.76','.80','.84','.87','.90','.94','1'];vh=['.00487','.00321','.00149','.00030','.00009','0','0']
  j=next(j for j in range(6) if s.h<=I(kn[j+1]).h)
  a=I(kn[j]);b=I(kn[j+1]);assert s.l>=a.l
  hs=(I(vh[j+1])-I(vh[j]))/(b-a)
  h0=h0-I(vh[j])-hs*(s-a);p0=p0-hs
 else:
  h0=I('.89')/raw(root(s.l),root(s.h)+1)**7
  p0=-I('.70')*h0/s;j0=p0;j0s=-I('1.7')*p0/s
  M=1/s;MS=-M**2
 h1=I('1.28')-H1*s+H2*s**2
 p1=-H1+2*H2*s
 h=mix(h1,h0,r);p=mix(p1,p0,r);j=mix(p1,j0,r);js=mix(2*H2,j0s,r)
 hz=h0-h1;jz=j0-p1
 if stage==0:g=(s-I('.77'))/I('.196');gs=1/I('.196')
 elif stage==1:g=I(1);gs=I(0)
 else:g=(I('1.32')-s)/I('.32');gs=-1/I('.32')
 U=1/((1-w*s)*s);Us=U*(w*s*U-1/s);Ux=I(0) if outer else I(".25083684",".25341739")*(s*U)**2
 A=U*h+la*j+eps
 if A.l<=0:return None
 As=Us*h+U*p+la*js;Az=U*hz+la*jz
 B=g*M;Bs=gs*M+g*MS
 v=B/(2*A);vs=(Bs/2-v*As)/A
 T=C*v;Ts=C*vs
 vz=(B/2-r*v*Az)/A;Tz=C*vz
 Tx=(-dp*B/2-T*Ux*h)/A
 H=T*(2*(la*j+eps)-U*r*T)/s
 J=(la-d)*p+la*r*(j0-p0)+eps-U*r*T
 dA=C*(2*la*js*v-Us*r*C*v**2+2*J*vs-d*r*C*vs**2)
 dL=C*(2*la*jz*r*v+2*J*vz-2*d*(hz+Tz)*r*vs)/s
 dC=-d*Tz*(2*hz+Tz)/s**2
 dX=(2*(J-d*r*Ts)*Tx-Ux*r*T**2)/s
 dY=-2*d*Tx*(hz+Tz)/s**2
 E=I('.38')-d*(r*Tx/s)**2
 if E.l<=0:return None
 return H,dA-I('.25')*r*dX**2/E,dL-I('.5')*r**2*dX*dY/E,dC-I('.25')*r**2*dY**2/E,E,T,A


def main(outer,g,m,j,sa,sb,stage,low,up,ra,rb,nd,rd,cd):
 ls=[Q]*7;hs=[-Q]*7
 for l in range(nd):
  s=raw(sa+(sb-sa)*l//nd,sa+(sb-sa)*(l+1)//nd)
  d=1/(1-raw(low,up)*s)
  for l in range(rd):
   r=raw(ra+(rb-ra)*l//rd,ra+(rb-ra)*(l+1)//rd)
   for l in range(cd):
    C=raw(2052000000*l//cd,2052000000*(l+1)//cd)
    Z=check(s,r,stage,C,d)
    assert Z
    for idx in range(7):
     ls[idx]=min(ls[idx],Z[idx].l);hs[idx]=max(hs[idx],Z[idx].h)
 def up6(z):return -(-z//10**6)
 return [up6(-ls[0]),up6(-ls[1]),up6(-ls[2]),up6(hs[2]),up6(-ls[3]),up6(-ls[4]),up6(hs[5]),up6(-ls[6])]

H1=I('.35');H2=I('.04375')
def grid(X):return [I(j).l for j in X.split()]
saxis=grid('.77 .80 .84 .87 .90 .94 .966 1 1.06 1.14 1.32')
for la,eps in [(I('1.06'),I('.040'))]:
 for t in (I('.575'),):
  print(la,eps,t)
  for j,(sa,sb) in enumerate(zip(saxis,saxis[1:])):
   zz=[]
   for outer in range(2):
    zz.append(main(outer,0,0,j,sa,sb,0 if j<6 else (1 if j<7 else 2),0,(I('.25341739')*t).h,0,Q,8,8,1))
   print(sa/Q, [max(e) for e in zip(*zz)])
