"""New exact reconstruction from manuscript data, no archived verifier import.
Checks S066/S078/S076 polynomial signs. Geometric prerequisites remain separate.
Python + SymPy; all assertions rational, floats only in output.
"""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from fractions import Fraction
from math import comb,factorial
from pathlib import Path
import re,sys,json
R,x=ring('x',QQ)
def q(v):
 a=Fraction(str(v));return QQ(a.numerator,a.denominator)
def bern(p,N):
 assert p.degree()<=N,(p.degree(),N)
 return [sum(p.get((j,),0)*QQ(comb(i,j),comb(N,j)) for j in range(i+1)) for i in range(N+1)]
def lower(p,N,bnd,label):
 v=min(bern(p,N)); assert v>q(bnd),(label,float(v),bnd);return float(v)
def center(r,y,n,deg,g0,F0):
 cs=[q(g0),-y*q(g0)]
 for j in range(2,deg+1):cs.append((-y*cs[-1]-cs[-2])/j)
 G=sum((c*(r-y)**j for j,c in enumerate(cs)),R.zero)
 H=G*r**(n-1); H=sum((c*x**(j[0]+1)/(j[0]+1) for j,c in H.items()),R.zero)
 # r=l+span*x. integrate in r, not x.
 return G,H
src=Path('../../../src')
data3={q('1.5'):('.2590351913','.4778328105'),q(2):('.1079819330','.7385358701'),q(3):('.0088636968','.9707091135'),q(4):('.0002676605','.9988660157')}
def calibration(r,span,cs,k,b,b0,shift,N,base=4,mid='2.5'):
 D=(r+q(shift))/base;J=D**(N+1)
 M=sum(c*(r-q(mid))**j*D**(N-j) for j,c in enumerate(cs))-k*(b-b0)*D**N
 Y=D*M;Yp=D*M.diff(x)/span-q(Fraction(N,base))*M
 return D,J,Y,Yp

def run66():
 cs=list(map(q,'.115196 .121128 -.112249 -.038843 .011497 .021753 .013884 -.008523 -.006383'.split()))
 out=[]
 for bp,bmax,cut in [('.78','.624232','1.5'),('.896','.644748','1.56')]:
  b=q(bp);h=q('1.38')
  cells=[(h,q(cut),q('1.5'),True),(q(cut),q('2.5'),q(2),False),(q('2.5'),q('3.5'),q(3),False)]
  cells+= [(q('3.5'),q(4),q(4),False),(q(4),q('4.6'),q(4),False)] if bp=='.78' else [(q('3.5'),q('4.6'),q(4),False)]
  for l,w,y,edge in cells:
   span=w-l;r=l+span*x;t=r*r;D,J,Y,Yp=calibration(r,span,cs,q('.155758'),b,q('.78'),2,8)
   g0,F0=data3[y];G,H=center(r,y,3,13,g0,F0);F=q(F0)+span*(H-H.evaluate(x,(y-l)/span))
   L=r**3*(G-q('1e-8'));Z=q(bmax)+b*(q('.50000015')-F)
   a=(t-3)*Y+r*Yp;z=J*Z+b*Y;c=J*L+Y-r*Yp
   av=lower(a,11,0,'S66 a')
   if edge: vals=[lower(2*h*a-t*z,27,0,'S66 slope'),lower(h*h*a-h*t*z+t*c,27,0,'S66 endpoint')]
   else: vals=[lower(4*a*c-t*z*z,52,0,'S66 discriminant')]
   out.append([bp,str(l),str(w),av,vals])
 print('S066',json.dumps(out),flush=True)
 # exact all-rank support discriminants, as stated in S66
 for b,pstar in [('.78','.7632'),('.896','.6735')]:
  for lo,hi in [(0,1),(1,'1.9044')]:
   y=q(lo)+(q(hi)-q(lo))*x;P=1+q('.127')*y-q('.006')*y**2+q('.03656')*y**3-q('.01376')*y**4
   # Construct Q,D as polynomials in y explicitly.
   Q=1+q('.381')*y-q('.030')*y**2+q('.25592')*y**3-q('.12384')*y**4
   D=P-(q('.381')-q('.030')*y+q('.25592')*y**2-q('.12384')*y**3)
   M=1+y/3+y**2/15+y**3/105+y**4/945+y**5/8600
   print('S066 support',b,lo,hi,lower(4*Q*D-(q(b)*P+q(pstar)*M)**2,10,0,'support'),flush=True)

def run78():
 s=(src/'S078-RANK-THREE-DISK-ARC-0712-TO-078.md').read_text()
 rows=[line.split() for line in s.splitlines() if re.match(r'    0\.7\d+  ',line)]
 csrows=[list(map(q,z.split(','))) for z in re.findall(r'^    \((-?\d+(?:,-?\d+)+)\)$',s,re.M)]
 assert len(rows)==len(csrows)==9,(len(rows),len(csrows))
 for row,cc in zip(rows,csrows):
  b0,b1,h,de,rho=map(q,row[:5]);N=int(row[5]);Bvals=list(map(q,row[6:]));cc=[c/10**9 for c in cc];cs,k,wt=cc[:-2],cc[-2],cc[-1]
  mins=[1000]*4
  for b,Bmax in zip([b0,b1],Bvals):
   cells=[(h,rho,q('1.5'),True)]+[(q(l),q(w),q(y),False) for l,w,y in [(rho,'1.65',2),('1.65','1.8',2),('1.8',2,2),(2,'2.5',2),('2.5',3,3),(3,'3.5',3),('3.5',4,4),(4,'4.3',4),('4.3','4.6',4)]]
   for l,w,y,edge in cells:
    span=w-l;r=l+span*x;t=r*r;D,J,Y,Yp=calibration(r,span,cs,k,b,b0,2,N)
    g0,F0=data3[y];G,H=center(r,y,3,13,g0,F0);F=q(F0)+span*(H-H.evaluate(x,(y-l)/span))
    L=r**3*(G-q('1e-8'));Z=Bmax/10**9+(b+de)*(q('.50000015')-F)
    a=(t-3)*Y+r*Yp+wt*r*(t-9)*J*L;z=J*(Z-10*wt*L)+b*Y;c=J*(1-wt*r*(t+1))*L+Y-r*Yp
    mins[0]=min(mins[0],lower(a,38,0,'S78 a'))
    if edge:
     mins[1]=min(mins[1],lower(2*h*a-t*z,38,0,'S78 slope'));mins[2]=min(mins[2],lower(h*h*a-h*t*z+t*c,40,0,'S78 endpoint'))
    else:mins[3]=min(mins[3],lower(4*a*c-t*z*z,76,0,'S78 disc'))
  print('S078',row[:2],mins,flush=True)

def run76():
 specs=[(8,'.611','.637','1.9','8.5','2.30'),(8,'.637','.667','1.8','7.5','2.30'),(9,'.603','.633','1.9','10.35','2.35'),(10,'.597','.604','1.9','10.70','2.50')]
 coeffs=['.19345571,.29256343,-.29256157,-.16339357,.19083796,.07527689,-.06959330,-.01887511,.01212213,.10672126,.01195834','.18406437,.27469999,-.29676691,-.13724926,.17485558,.04800257,-.05218589,-.01084693,.00589661,.10747515,.01142371','.16227189,.40403143,-.24696375,-.28258317,.17551588,.12017367,-.06341006,-.02105631,.00970263,.08281952,.01755231','.10847784,.51357529,-.16781264,-.42171507,.15105543,.18902391,-.07555882,-.02498781,.01022799,-1.70724421,.02710731']
 for idx,((n,b0,b1,h,mx,cut),cs0) in enumerate(zip(specs,coeffs)):
  b0,b1,h,mx,cut=map(q,(b0,b1,h,mx,cut));cc=list(map(q,cs0.split(',')));cs,k,wt=cc[:-2],cc[-2],cc[-1];mins=[1000]*4
  for b in (b0,b1):
   d=b-q('.235');eps=max(k,0)*(b1-b0)**2/4
   for y in range(2,12):
    l=max(h,q(y)-q('.5'));w=min(mx,q(y)+q('.5'))
    if l>=w:continue
    cells=[(l,cut,True)]+([(cut,w,False)] if cut<w else []) if y==2 else [(l,w,(y==6 and idx in [0,2,3]) or (y==7 and idx in [2,3]))]
    al={8:QQ(1,48),9:q('.007598900579074908'),10:QQ(1,384)}[n];ex=sum(QQ((-y*y)**j,2**j*factorial(j)) for j in range(261))
    g0=Fraction(round(Fraction(str(al*ex))*10**16),10**16)
    tail=1-al*sum(QQ((-y*y)**j*y**n,2**j*factorial(j)*(2*j+n)) for j in range(261));T0=q(Fraction(round(Fraction(str(tail))*10**16),10**16))
    for l,w,edge in cells:
     span=w-l;r=l+span*x;t=r*r;D,J,Y,Yp=calibration(r,span,cs,k,b,b0,3,8,4,'3.5')
     G,H=center(r,q(y),n,17,g0,0);T=T0-span*(H-H.evaluate(x,(q(y)-l)/span));L=r**n*(G-q('2e-14'));Z=(q('1.44157')-d)*q('.35378637')+d*(T+q('.00003'))+eps
     a=(t-n)*Y+r*Yp-wt*t*J*L;z=J*(Z-wt*(n-1)*b*L/2)+b*Y;c=J*(1+wt*(t-n+1))*L+Y-r*Yp
     mins[0]=min(mins[0],lower(a,38,0,'S76 a'))
     if edge:
      mins[1]=min(mins[1],lower(2*h*a-t*z,38,0,'S76 slope'));mins[2]=min(mins[2],lower(h*h*a-h*t*z+t*c,76,0,'S76 endpoint'))
     else:mins[3]=min(mins[3],lower(4*a*c-t*z*z,76,0,'S76 disc'))
  print('S076',n,str(b0),str(b1),mins,flush=True)

if __name__=='__main__':
 for tag in sys.argv[1:] or ['66','78','76']:globals()['run'+tag]()
