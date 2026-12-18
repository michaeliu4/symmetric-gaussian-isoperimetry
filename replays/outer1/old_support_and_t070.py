"""Independent finite checks of old rank3/4 support and T070 calibration."""
from pathlib import Path
exec(Path('independent_support.py').read_text().split('for tag,bs')[0])

def poly_poles(tag,bs,B0,v,lam,ell,k,co,cut,smax,splits,tail,trunc=None):
 B0,v,lam,ell,k=map(q,(B0,v,lam,ell,k));Y=x*x;Q=sum(q(c)*Y**i for i,c in enumerate(co));Q1=Q+x*Q.diff(x)
 if trunc:
  assert coeffmin(Q,0,trunc,6)>0 and coeffmin(Q1,0,trunc,6)>0
 else:
  assert q(co[0])-q(co[1])**2/(4*q(co[2]))>0
  assert q(co[0])-(3*q(co[1]))**2/(4*5*q(co[2]))>0
 def pp(mu,Q,Q1):
  r0=mu/B0;A=2*r0+Q1;B=x*(1+mu*Q);C=r0-lam*v-Q1+x*x*Q
  return 4*A*C-B*B,B-2*k*A/ell,4*(A+lam*ell*ell)*(C+lam*k*k)-(B+2*lam*ell*k)**2
 for b in bs:
  D0,S,D1=pp(q(b),Q,Q1);vals=[coeffmin(D0,0,cut),coeffmin(S,cut,smax)]
  for lo,hi in splits:vals.append(coeffmin(D1,lo,hi))
  if trunc:
   qc=Q.evaluate(x,q(trunc));_,st,dt=pp(q(b),R(qc),R(qc));vals += [coeffmin(st,trunc,q(trunc)+1,mode='power'),coeffmin(dt,trunc,q(trunc)+1,mode='power')]
  else:vals.append(coeffmin(D1,tail,q(tail)+1,mode='power'))
  print(tag,b,vals,flush=True)
poly_poles('R047',['.95','1'],'2.536','.067','.35','2.64','1.34',['.349','-.035','.00325'],'.85','4.2',[('.85','1.5'),('1.5','2.2')],'2.2')
poly_poles('R049',['.932','.95'],'2.5552','.082','.3','2.949','1.389',['.336','-.0365','.00365'],'.78','4.4',[('.78','1.4'),('1.4','2.24')],'2.24')
poly_poles('R051',['.913','.932'],'2.5763','.135','.229','3.056','1.206',['.316','-.0369','.00431'],'.65','4.6',[('.65','1.4'),('1.4','2.1'),('2.1','2.23')],'2.23')
poly_poles('R054-55',['.896','.913'],'2.5947','.155','.25','3.174','1.174',['.302','-.0502','.01056','-.000837'],'.605','2.4',[('.605','1'),('1','1.6'),('1.6','2.1'),('2.1','2.4')],'2.4','2.4')
poly_poles('R053',['.884','.895'],'2.4019','.024','.39','3.118','1.768',['.3514','-.0344','.00249'],'.95','4.6',[('.95','1.5'),('1.5','2.4')],'2.4')
poly_poles('R056',['.870','.884'],'2.4099','.053','.386','3.177','1.677',['.3388','-.040875','.0048085','-.0002086'],'.89','2.64',[('.89','1.3'),('1.3','1.8'),('1.8','2.2'),('2.2','2.64')],'2.64','2.64')
for n,b,y0,B0 in [(3,'.95','.236','2.536'),(3,'.932','.2122','2.5552'),(3,'.913','.1909','2.5763'),(3,'.896','.1747','2.5947'),(4,'.884','.2365','2.4019'),(4,'.870','.2179','2.4099'),(4,'.848','.1899','2.433'),(4,'.860','.2048','2.4192')]:
 b,y0,B0=map(q,(b,y0,B0));d=n-1;y=y0-x;P=(2+y-n*d*y*y)**2-(3-2*d*y)**2*(y*y+4*y*(1-y)/(b*b));assert min(P.values())>0
 f=lambda z:z*z/(1+2*z)
 assert 2/(1-d*f(y0)-f(1-d*y0))<B0
 print('covariance',n,str(b),float(min(P.values())),flush=True)
# R54 short-axis Stein polynomial in y.
y=x;Q=q('-.339')-q('.164')*y+q('.0138')*y*y-q('.0288')*y**3;Q1=Q+2*y*Q.diff(x)
A=q('1.773')+Q1;B=1+q('.896')*Q;C=q('.815')-q('.6506')*q('1.773')-Q1+y*Q
print('R054 short Stein',coeffmin(A,0,'1.44',3),coeffmin(4*A*C-y*B*B,0,'.75',7),coeffmin(4*A*C-y*B*B,'.75','1.44',7),flush=True)
# Moment budgets needed for these poles. Split each pressure cap at stated U.
for tag,n,mu0,B0,lo,split,hi,c,v in [('R047',3,'.95','2.536','1.873','1.885','2','1.8','.067'),('R049',3,'.932','2.5552','1.8237','1.8345','1.967','1.8','.082'),('R056',4,'.87','2.4099','2.166','2.194','2.23','2.05','.053'),('R058',4,'.848','2.433','2.091','2.129','2.221','2','.10')]:
 mu0,B0,c,v=map(q,(mu0,B0,c,v));d=n-1;w=1-B0/(n+2);U=x
 V1=((B0-2)*U*U-mu0*U)/2
 V2num=U*U*(d*w-w*w*U*U)
 print(tag,'moment',coeffmin(v-(U-c)**2-V1,lo,split,2),coeffmin((2*d+U*U)*(v-(U-c)**2)-V2num,split,hi,4),flush=True)
for tag,lo,split,hi,a,b,c,v in [('R051','1.7719','1.81','1.956','.51526','.932','1.6','.135'),('R054-55','1.7265','1.76','1.943','.51894','.913','1.55','.155')]:
 U=x
 for low,high,mu in [(lo,split,q(a)*U),(split,hi,q(b))]:
  P=(4+U*U)*(q(v)-(U-q(c))**2)-2*U*U+2*mu*U+U*U*(U-mu)**2
  print(tag,'moment',coeffmin(P,low,high,4),flush=True)

# T070: its eighteen Bernstein rows, directly reconstructed.
r=x;t=r*r;c=q('.0435');de=q('.008');Bp=r+q('1.351');Bm=r+q('1.345')
D=lambda B:2*t*B*B
N=lambda mu:2*r*(2*r-q(mu))-(t-3)*(t-3-q(mu)*r)
N1=N('.884');N2=N('.870')-q('.001');Jm=q('.78')+q('.30')*(2-r)**2;Jp=q('2.74')*r-q('7.245')
H=lambda B,NN,JJ:B*B-JJ*NN-de*D(B)*(t-5-q('.884')*r)
J=(2*r+q('2.23'))/3;z=(J*J-t)/2+q('.056')*(q('2.23')-r)**2
Hp=q('.080')-q('.22')*(q('3.55')-r)
rows=[((J+q('1.345'))*J*J*(1-z+z*z/2-z**3/6)/2-r**3*Jm,'1.52','2.23',9),(N1,'1.52','2.23',4),(N2,'2.23','3.2',4),(c*D(Bp)-H(Bp,N1,q('.78')),'1.9','2.23',6),(c*D(Bp)-H(Bp,N2,q('.78')),'2.23','3.2',6),(c*D(Bm)-H(Bm,N2,Jp),'3.2','3.38',6),(-N2,'3.38','3.55',4),(Hp*D(Bm)-H(Bm,N2,Jp),'3.38','3.55',6),(Bp+q('1.9')*(t-3)*(r-q('2.23'))-q('.4')*t*Bp,'3.38','3.55',3)]
for idx,(p,l,h,n) in enumerate(rows):print('T070',idx+1,coeffmin(p,l,h,n),flush=True)
for mode in ['low','high']:
 if mode=='low':Ds=D(Bp);Hs=H(Bp,N1,Jm);A=q('.88')*Bp*Bp+Hs+q('.021')*Ds;C=c*Ds*(r-q('2.166'))**2;e=r-q('1.52');bands=[('1.52','1.90'),('1.64','1.90'),('1.52','1.64')]
 else:Ds=R.one;Hs=Hp;A=q('.234')+Hs;C=c*(r-q('2.23'))**2;e=q('8.52')*(q('3.55')-r)-13*(q('3.55')-r)**2;bands=[('3.38','3.55'),('3.38','3.495'),('3.495','3.55')]
 L=q('2.166')*c*Ds-r*Hs
 print('T070',mode,'A',coeffmin(A,*bands[0]),'disc',coeffmin(A*C-L*L,*bands[1]),'slope',coeffmin(-L-e*A,*bands[2]),flush=True)
 if mode=='low':print('T070 low endpoint',coeffmin(A*e*e+2*L*e+C,*bands[2]),flush=True)
 else:
  for l,h in [('3.495','3.503'),('3.503','3.55')]:print('T070 high endpoint',coeffmin(A*e*e+2*L*e+C,l,h),flush=True)
# R053 elementary kernel sign bounds.
N0=-r**4+q('.884')*r**3+10*r*r-q('4.475')*r-9
pp=(q('.22')*r*r-1)*(r+q('1.346'))**2+q('.64')*(4*r*r-q('1.79')*r-q('.84'))
assert coeffmin(pp,'1.6','2.6',mode='power')>0
assert coeffmin(N0-q(3),'2.22','3.2',4)>0
pp=(q('.22')*r*r-1)*(r+q('1.341'))**2+q('2.30')*N0
assert min(bern(pp.compose(x,q('3.2')+q('.3')*x),4))>q('6.77')
print('R053 kernel PASS; OLD SUPPORT AND T070 PASS',flush=True)
