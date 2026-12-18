"""Independent necessary n4/n5 continuation certificates.
V056 IV, V055 IV, T085 II and T089 V; exact pressure interpolation retained.
"""
from independent_radial import R,x,q,bern,lower,calibration,center
from math import factorial
from fractions import Fraction
import json
G0={q(y):q(z)/10**12 for y,z in [('1.5',324652467358),('2',135335283237),('3',11108996538),('4',335462628),('5',3726653),('6',15230),('7',23)]}
def Gpoly(r,y):
 cc=[G0[y],-y*G0[y]]
 for i in range(2,14):cc.append((-y*cc[-1]-cc[-2])/i)
 return sum((c*(r-y)**i for i,c in enumerate(cc)),R.zero)
def cells(h,rho,M,split=False):
 out=[(h,rho,q('1.5'),True)]
 out+= [(rho,q('2.34'),q(2),False),(q('2.34'),q('2.5'),q(2),False)] if split else [(rho,q('2.5'),q(2),False)]
 out += [(q(y)-q('.5'),q(y)+q('.5'),q(y),False) for y in range(3,8)]
 return [(max(l,h),min(w,M),y,ed) for l,w,y,ed in out if max(l,h)<min(w,M)]
def checkquad(a,z,c,h,l,w,ed,degrees,label):
 # quadratic a u^2-z u+c, already scaled by tJ
 vals=[lower(a,degrees[0],0,label+' a')]
 if ed:vals += [lower(2*h*a-z,degrees[1],0,label+' slope'),lower(h*h*a-h*z+c,degrees[2],0,label+' endpoint')]
 else:vals += [lower(4*a*c-z*z,degrees[3],0,label+' discrim')]
 return vals

def plain(tag,b0,b1,h,M,lam,k,rho,cs,N,den,R0,anchor,degrees):
 b0,b1,h,M,lam,k,rho,R0,anchor=map(q,(b0,b1,h,M,lam,k,rho,R0,anchor));cs=[q(c)/den for c in cs];out=[]
 assert b1-lam<R0-1/R0
 for b in (b0,b1):
  for l,w,y,ed in cells(h,rho,M):
   span=w-l;r=l+span*x;t=r*r;_,J,Y,Yp=calibration(r,span,cs,k,b,b0,2,N)
   G=Gpoly(r,y);L=t*t*(G-q('1e-8'))/2;d=b-lam
   Z=(R0-d)*anchor+d*(1+t/2)*(G+q('1e-8'))+k*(b1-b0)**2/4
   a=(t-4)*Y+r*Yp;z=t*(J*Z+b*Y);c=t*(J*L+Y-r*Yp)
   # Old printed discriminant omits one factor t. Using full one raises degree2.
   vals=checkquad(a,z,c,h,l,w,ed,[degrees[0],degrees[1],degrees[2],degrees[3]+2],tag)
   out.append(vals)
 print(tag,'rows',len(out),'min a',min(z[0] for z in out),'min other',min(z1 for z in out for z1 in z[1:]),flush=True)

plain('V055-IV','.800','.831','1.38','5','.02828','.16053','1.67',[759942,2051772,-1141381,-711915,-10710,78717,638697,27610,-595000,-11737,252809,190,-43136],12,10**7,'1.4789','.335017469',[15,32,32,58])
plain('T085-II','.80','.848','1.38','5','.04','.16','1.61',[79905,205185,-119890,-71393,25088,10543,9202,-459,-4843],8,10**6,'1.498','.325627236',[11,28,28,50])

# V056 case IV, retaining all four choices b,e and both Gaussian enclosures.
b0,b1,h,M,k,lam,rho,xi=map(q,['.759','.803','1.38','5.2','.151068','.058923','1.53','.12'])
cs=[q(z)/10**8 for z in [10159447,26457765,-21498968,-12751618,13234840,4718530,-5502686,-1461161,1607527,193189,-252048]]
mins=[1e100]*3;count=0
for b in (b0,b1):
 for l,w,y,ed in cells(h,rho,M,True):
  span=w-l;r=l+span*x;t=r*r;D,J,Y,Yp=calibration(r,span,cs,k,b,b0,2,10)
  W=q('.055')*(r-q('2.5')+xi*D)**2*(D+q('.4')*(r-q('2.5')))
  W1=D*W.diff(x)/span-q('.75')*W;W2=D*W1.diff(x)/span-W1
  V,V1,V2=D**8*W,D**7*W1,D**6*W2
  eta=r-q('.24') if w<=q('2.34') else q('2.1')
  for sign in [-1,1]:
   g=Gpoly(r,y)+q(sign)/10**8;L=t*t*g/2;Lr=r**3*g/2;delta=(b1-b0)**2/4
   Z=(q('1.45891')-b+lam)*q('.345000576')+(b-lam)*(1+t/2)*g
   LP=L*(t*V/3-V2)+Lr*V1
   for e in [h,r]:
    a=(t-4)*Y+r*Yp-2*b*t*L*V/3+b*r*L*V1+LP*(2*eta+e)
    lin=-t*(J*Z+b*Y)+t*L*((b*b/3-1)*V+V2)+(2-t)*r*L*V1-LP*(eta*eta+2*eta*e)-t*(k*J+L*V/3)*delta
    c=t*(J*L+Y-r*Yp)+t*L*b*V+LP*e*eta*eta
    vals=checkquad(a,-lin,c,h,l,w,ed,[31,32,33,64],'V056-IV')
    mins[0]=min(mins[0],vals[0]);mins[1 if ed else 2]=min(mins[1 if ed else 2],*vals[1:]);count+=1
print('V056-IV','rows',count,'min a,edge,disc',mins,flush=True)

# T089 case V only, sufficient above .774 after T090.
n=5;d=4;b0,b1,h,M,k,lam,rho,p,j,alpha,B=map(q,['.75','.817','1.38','5.4','.1145047','.044','1.6','2.725','.0412683','.0104168','2.403'])
cs=[q(z)/10**10 for z in [160020815,3877582654,-1057267246,-2624808473,129326455,1298512883,383906619,-499618614,-293055723,127913798,90661657,-16396265,-10874733]]
mins=[1e100]*3;count=0
for b in (b0,b1):
 for l,w,y,ed in cells(h,rho,M):
  span=w-l;r=l+span*x;t=r*r;D,J,Y,Yp=calibration(r,span,cs,k,b,b0,2,12)
  al=q('.265961520267621785');ee=[(-y*y/2)**i/factorial(i) for i in range(201)]
  g0=q(Fraction(round(Fraction(str(al*sum(ee)))*10**18),10**18));T0=q(Fraction(round(Fraction(str(1-al*y**n*sum(e/(n+2*i) for i,e in enumerate(ee))))*10**18),10**18))
  G,integ=center(r,y,n,19,g0,0);T=T0-span*(integ-integ.evaluate(x,(y-l)/span));L=r**n*G
  Z=(q('1.4589')-b+lam)*q('.34500561')+(b-lam)*(T+q('1e-9'))
  v=j*(r-p)**2;v1=2*j*(r-p);v2=2*j;delta=(b1-b0)**2/4;eta=2+q('.35')*(r-q('2.5'))
  LP=J*(t*L*v/d-2*j*p*r**(n-1)*G)
  for e in [h,r]:
   a=(t-n)*Y+r*Yp-2*b*t*J*L*v/d+b*r*J*L*v1+LP*(2*eta+e)
   lin=-t*(J*Z+b*Y+k*delta*J)+t*J*L*(((b*b-delta)/d-1)*v-alpha+v2)+(n-2-t)*r*J*L*v1-LP*(eta*eta+2*eta*e)
   c=t*(J*(L*(1+b*v+alpha*(n+2)*b/B)-q('.000002'))+Y-r*Yp)+LP*e*eta*eta
   vals=checkquad(a,-lin,c,h,l,w,ed,[48,50,96,98],'T089-V');mins[0]=min(mins[0],vals[0]);mins[1 if ed else 2]=min(mins[1 if ed else 2],*vals[1:]);count+=1
print('T089-V','rows',count,'min a,edge,disc',mins,flush=True)
print('NECESSARY RADIAL CONTINUATIONS PASS',flush=True)
