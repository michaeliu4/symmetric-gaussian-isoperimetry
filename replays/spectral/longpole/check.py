import sympy as S,json
from pathlib import Path
from math import comb
Q=S.Rational
s,z,U=S.symbols('s z U')
def coeff(p,x):return S.Poly(S.expand(p),x).all_coeffs()[::-1]
def bern(p,x,l,r,N=None):
 a=S.Poly(S.expand(p.subs(x,l+(r-l)*z)),z);N=max(a.degree(),N or 0)
 return min(sum(a.nth(i)*Q(comb(j,i),comb(N,i)) for i in range(j+1)) for j in range(N+1))
def powers(p,x,a):return min(coeff(p.subs(x,z+a),z))
# id,n,pressure endpoints,L0,y0,beta0,U interval,c,v,eta,lambda,a1,a2,a3,first split
rows=[
('R075-I',4,'.75','.80','5.4','.109','2.573','1.748','2.178','1.74','.25','.215','.145','.13','.12','.67','.50'),
('R075-II',4,'.80','.848','5','.142','2.502','1.918','2.208','1.8','.22','.238','.162','.137','.128','.57','.50'),
('R077-I',5,'.73','.77','6','.119','2.44','2.094','2.422','2','.29','.189','.108','.130','.127','.57','.58'),
('R077-II',5,'.77','.817','5.1','.153','2.371','2.273','2.45','2.06','.22','.230','.140','.141','.146','.44','.58'),
('R077-III',6,'.707','.756','6.5','.126','2.332','2.425','2.646','2.2','.30','.172','.114','.123','.129','.59','.58'),
('R079-1',5,'.702','.73','6.5','.101','2.488','1.975','2.399','1.95','.32','.172','.109','.123','.116','.740','.39'),
('R079-2',5,'.75','.77','5.4','.135','2.403','2.184','2.422','2.05','.24','.215','.135','.136','.140','.497','.52'),
('R079-3',6,'.687','.707','7','.111','2.368','2.32','2.618','2.15','.34','.158','.092','.123','.119','.684','.41'),
('R079-4',6,'.73','.756','5.6','.145','2.30','2.539','2.646','2.35','.17','.205','.136','.130','.159','.406','.59'),
('R079-5',4,'.72','.759','6.2','.093','2.614','1.652','2.153','1.63','.28','.182','.126','.113','.098','.766','.34'),
('R079-6',4,'.78','.80','5.2','.127','2.531','1.849','2.178','1.73','.26','.226','.146','.133','.122','.621','.44')]
out=[]
for label,n,*vals in rows:
 lo,hi,L,y0,B,u0,u1,c,v,eta,lam,a1,a2,a3,cut=map(Q,vals);d=n-1;y=s
 quart=(2+y-n*d*y*y)**2-(3-2*d*y)**2*(y*y+4*y*(1-y)/lo**2)
 qco=coeff(quart.subs(y,y0-z),z);assert min(qco)>0
 f=lambda y:y*y/(1+2*y)
 Bstar=2/(1-d*f(y0)-f(1-d*y0))
 assert Bstar<B and (n+2)*lo/B>=u0 and u1*(u1-hi)>=d
 l=L-eta;k=c-eta
 assert eta<1/(L-lo) and k/l>1/(1+(L-lo)**2)
 V=(2*d+U*U)*(v-(U-c)**2)-d*U*U+d*hi*U+U*U*(U-hi)**2
 vmin=bern(V,U,u0,u1,4)
 defect=max(Q(0),Q(d,2)-u0*(u0-hi));loss=defect**2
 assert vmin>loss
 H=1+a3*s*s;H2=H*H;Qnum=a1*H+a2;Q1num=a1*H2+a2*(1-a3*s*s)
 assert a1-a2/8>0
 values=[]
 for pressure in (lo,hi):
  r0=pressure/B;A=2*r0*H2+Q1num;BB=s*(H2+pressure*Qnum*H);C=(r0-lam*v)*H2-Q1num+s*s*Qnum*H
  D0=4*A*C-BB**2;turn=l*BB-2*k*A
  D1=4*(A+lam*l*l*H2)*(C+lam*k*k*H2)-(BB+2*lam*l*k*H2)**2
  checks=[bern(D0,s,0,cut,10),powers(turn,s,cut),bern(D1,s,cut,Q('1.6'),10),powers(D1,s,Q('1.6'))]
  assert min(checks)>0,(label,pressure,checks)
  values.append(list(map(str,checks)))
 out.append({'id':label,'quartic':list(map(str,qco)),'variance_min':str(vmin),'variance_correction':str(loss),'polar':values})
 print(label,'quartic',float(min(qco)),'variance',float(vmin),'correction',float(loss),'polar',[[round(float(Q(c)),12) for c in row] for row in values],flush=True)
# Two elementary rank-seven alternatives and R090's inherited normal floor.
for n,pressure,y0,limit in [(7,'.704','.135','7.7'),(7,'.676','.121','8.14'),(5,'.5567','.047',None)]:
 p,y0=Q(pressure),Q(y0);d=n-1;y=s
 P=(2+y-n*d*y*y)**2-(3-2*d*y)**2*(y*y+4*y*(1-y)/p**2)
 cc=coeff(P.subs(y,y0-z),z);assert min(cc)>0
 if limit:assert Q(limit)**2*y0>n+1
 print('trace floor',n,pressure,str(y0),float(min(cc)),flush=True)
# R075 rank-independent short support discriminator at the two pressure/ratio endpoints.
Y=s;P0=1+Q('.125')*Y+Q('.023')*Y**2-Q('.005')*Y**3
Q0=1+Q('.375')*Y+Q('.115')*Y**2-Q('.035')*Y**3
F0=Q('.625')+Q('.010')*Y+Q('.058')*Y**2-Q('.005')*Y**3
M0=1+Y/3+Y**2/15+Y**3/105+Y**4/945+Y**5/8600
for pressure,ratio in [('.83','.724'),('.848','.710')]:
 b=bern(4*Q0*F0-(Q(pressure)*P0+Q(ratio)*M0)**2,Y,0,Q('1.905'),10);assert b>0
 print('R075 short',pressure,ratio,float(b),flush=True)
Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n')
