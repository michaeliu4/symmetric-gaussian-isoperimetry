"""Independent exact support checks from the displayed formulas.
No geometric sampling and no import of original verifiers.
"""
from independent_radial import R,x,q,bern
from math import prod

def coeffmin(p,lo=0,hi=1,N=None,mode='bern'):
 p=p.compose(x,q(lo)+(q(hi)-q(lo))*x)
 if mode=='bern':vs=bern(p,N if N is not None else p.degree())
 else:vs=[p.get((j,),0) for j in range(p.degree()+1)]
 m=min(vs);assert m>0,(float(m),lo,hi,mode);return float(m)

def poles(mu,rstar,two_r0,aa,cc,dd,lam,ell,k,cut,up):
 y=x*x;de=1+q(dd)*y;Q=q(aa)*de+q(cc);Q1=q(aa)*de*de+q(cc)*(1-q(dd)*y)
 A=q(two_r0)*de*de+Q1;B=x*(de*de+q(mu)*Q*de);C=q(rstar)*de*de-Q1+y*Q*de
 lam,ell,k=map(q,(lam,ell,k));dis=4*A*C-B*B;sl=ell*B-2*k*A
 dis1=4*(A+lam*ell*ell*de*de)*(C+lam*k*k*de*de)-(B+2*lam*ell*k*de*de)**2
 return [coeffmin(dis,0,cut,10),coeffmin(sl,cut,q(cut)+1,mode='power'),coeffmin(dis1,cut,up,10),coeffmin(dis1,up,q(up)+1,mode='power')]

for tag,bs,rstar,two,a,c,d,lam,ell,k,cut,up in [
 ('G069',['.707','.77'],None,'.49','.118','.085','.68','.2','4.344','.964','.36','1.65'),
 ('G072',['.696','.707'],'.22','.53','.118','.085','.68','.2','4.344','.964','.36','1.65'),
 ('R072',['.79','.896'],None,None,'.135','.115','.75','.2','4.338','1.238','.45','1.6'),
 ('R072a',['.77','.79'],None,None,'.128','.115','.75','.22','4.34','1.2','.42','1.6')]:
 for b in bs:
  if tag=='G069':rs=q('.221')+q('.15')*(q(b)-q('.707'));tr=q(two)
  elif tag=='G072':rs=q(rstar);tr=q(two)
  else:
   r0=q(b)/q('2.70' if tag=='R072' else '2.715');rs=r0-q(lam)*q('.19' if tag=='R072' else '.17');tr=2*r0
  print(tag,b,poles(b,rs,tr,a,c,d,lam,ell,k,cut,up),flush=True)

for tag,Ulo,Uhi,b,a,rstar in [('G069','1.22','1.86','.707','2.67','.221'),('G072','1.625','1.812','.696','2.5','.22')]:
 b,a,rs=map(q,(b,a,rstar));U=x;Vnum=1-(U*(U-b)-1)**2
 pol=(4+U*U)*(b*(2/a-3/(a*a)+(U-b)**2/(2*a*a))-q('.2')*(U-q('1.22'))**2-rs)+(b/(2*a*a)-q('.2'))*Vnum
 print(tag,'joint variance',coeffmin(pol,Ulo,Uhi,4),flush=True)
for tag,cs in [('R072',[('1.46','1.59','.19','1.5',None),('1.59','1.932','.19','1.5','.896')]),('R072a',[('1.418','1.48','.17','1.46',None),('1.48','1.864','.17','1.46','.79')])]:
 for lo,hi,v,c,b in cs:
  p=(4+x*x)*(q(v)-(x-q(c))**2)-1
  if b is not None:p+=(x*(x-q(b))-1)**2
  print(tag,'variance',lo,hi,coeffmin(p,lo,hi,4),flush=True)
for n,mu,y0 in [(3,'.79','.108'),(3,'.77','.0995'),(9,'.603','.094'),(10,'.597','.097')]:
 y=q(y0)-x;b=q(mu)
 p=(2+y-n*(n-1)*y*y)**2-(3-2*(n-1)*y)**2*(y*y+4*y*(1-y)/(b*b))
 vals=[p.get((j,),0) for j in range(p.degree()+1)];assert min(vals)>0
 print('polar covariance',n,mu,list(map(float,vals)),flush=True)

for tag,b,h,coeff,pstar in [
 ('S076','.637','1.90',['.157606','.020837','.009615','-.001719'],'.79'),
 ('S076','.667','1.80',['.15443','.01733','.01212','-.002628'],'.79'),
 ('S079','.672','1.75',['.1544300','.0173300','.0121200','-.0026280','0'],'.78923'),
 ('S079','.687','1.68',['.1460211','.0173427','.0100410','-.0012352','-.0003709'],'.78923'),
 ('S079','.708','1.57',['.1388906','.0326412','-.0112833','.0079687','-.0020048'],'.78923')]:
 P=1+sum(q(c)*x**(j+1) for j,c in enumerate(coeff));Q=P+2*x*P.diff(x);D=P-(Q-1).quo(x)
 M=sum(x**j/prod(range(1,2*j+2,2)) for j in range(7))+q('1.3')*x**7/prod(range(1,16,2))
 pol=4*Q*D-(q(b)*P+q(pstar)*M)**2
 bounds=[];h2=q(h)**2
 for lo,hi in [(0,h2/2),(h2/2,h2)]:bounds.append(coeffmin(pol,lo,hi,14))
 for lo,hi in [(0,h2/2),(h2/2,h2)]:
  assert min(bern(P.compose(x,lo+(hi-lo)*x),5))>=1 and min(bern(Q.compose(x,lo+(hi-lo)*x),5))>=1
  assert min(bern(D.compose(x,lo+(hi-lo)*x),5))>q('.52')
 print(tag,'short support',b,h,bounds,flush=True)
print('support PASS',flush=True)
