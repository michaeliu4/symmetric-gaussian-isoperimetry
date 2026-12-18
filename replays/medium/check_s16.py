from mpmath import iv
iv.dps=80
q=lambda x:iv.mpf(str(x));rt=iv.sqrt
B=q('.18');B2=B*B;beta=q('1.009')/q('.488')
def hi(tag,v,cap):
 cap=q(cap);assert v.b<cap.a,(tag,v,cap)
 print(tag,'margin',float((cap-v).a))
def lo(tag,v,cap):hi(tag,-v,-q(cap))
def mx(a,b):return a if a.a>b.b else b if b.a>a.b else iv.mpf([max(a.a,b.a),max(a.b,b.b)])
def mn(a,b):return a if a.b<b.a else b if b.b<a.a else iv.mpf([min(a.a,b.a),min(a.b,b.b)])
rows=[['A','.489',None,None,'1.412','.060','.25416','.200','1.280','.917','.777','3.75','4.25','.60'],['B','.492','.78','.71','1.12','.040','.190','.240','1.040','.821','.635','2.875','2.73','.53'],['C','.493','.56','.57','.69','.034','.105','.328','.825','.725','.504','2.37','2.05','.43'],['D','.494','.38','.46','.545','.034','.073','.410','.763','.695','.465','2.18','1.80','.38'],['E','.494','.318','.423','.49','.034','.062','.460','.743','.685','.453','2.10','1.71','.366']]
D0=q(1);t0=q('1.48');gam0=lam0=kap0=ell0=None
for row in rows:
 tag=row[0];g=q(row[1]);w,zet,u,ell,gp,tp,lp,Yp,kp,dp=map(q,row[4:]);L=q('.816') if tag=='A' else mn(q('.816'),lam0*D0)
 lo(tag+' g',1-(2+B2*(2+L))*g+3*B2*g*g,0)
 if tag!='A':
  om,rho=map(q,row[2:4]);e=B2*kap0;cc=D0*e;rr=gam0-g+(2-g)*e
  lo(tag+' translated',2*om*(g-e)+(g+ell0*gam0)*om*om-rr,0)
  lo(tag+' top',(rho-g*B)*(rho-B*(1+om))**2-(1+rho*rho)*B*(1-g)*om*om/(1-cc),0)
  hi(tag+' W',mx(g*B+cc/(g*B),rho+cc/rho)/(1-cc),row[4])
  hi(tag+' u',B*mn(w,w+g*B-w*g/gam0*(1-e/(g*g*(1-cc)))),row[6])
 rstar=mx(q(3),rt(beta*w/B));zeta=mx(q('.01435')*beta*w*w,B2*(2-2/beta+(1+rstar)*(rstar-3)**2/(4*beta)))
 hi(tag+' zeta',zeta,row[5])
 C=q('.146') if D0.b<=q('.5').a else q('.148');xi=q('.74');RR=1-u-zet
 A=(1-C*xi/2)*RR;H=(1-C*xi/2)*(1-u)-C/(2*xi)
 zstar=4*A/(3*A+rt(9*A*A+8*A*(H-A)))
 hi(tag+' gamma',1/(2*A*H),row[8]);hi(tag+' lambda',2*zstar*zstar*(1-zstar)/(A+(H-A)*zstar)**2,row[10])
 hi(tag+' t',rt(gp/2)*(1+C*rt(tp)+C*C*tp/8),row[9])
 ws=mn(q('1.412'),B+rt(t0*D0/q('.484')));P1=RR/(1+q('1.14')*ws)
 if tag in ['A','B']:P=P1
 else:P=(1-u-zet/2)**2/(1+q('1.14')*u/B+mx(q(0),q('1.14')*B*gam0*D0/q('.488')-u))
 z0=q('.10') if tag=='E' else q(0)
 lo(tag+' exterior',(P+B*z0/q('.586'))/(1+B/q('.586')),row[7])
 J=q('2.18')*tp;qs=rt(lp*J);HH=(tp+B*qs)/q('.967');jj=(rt(J/2)+B*(1+D0*HH)*rt(lp/2))**2+D0*HH*HH
 ds=D0/(1+D0);Z0=1+B2*D0*(2*HH+jj);Z1=ds+B2*D0*(2*ds*HH+jj)
 Ap=q('1.3055')*tp+q('.09')*(q('1.68')*jj+lp)+q('.0162')*(HH+Yp)+q('.004')
 UY=Ap+lp*Z0/2+rt(2*lp*Ap*Z1)+B*(qs+B*lp)/(1+D0)
 hi(tag+' Y',UY,row[11])
 UE=UY-q('.97')*tp-q('.09')*q('.97')*q('.959')**2*qs+q('.97')*q('.020')*lp+q('.97')**2*(1+B2/8)/4
 den=1-(B*w+q('1.20')*B2 if tag=='A' else mn(B*w+q('1.20')*B2,q('2.13')*cc))
 hi(tag+' kappa',UE/den,row[12]);ee=B2*kp;rr=gp-g+(2-g)*ee
 if tag=='A':size=(1-g)/(g+ell*(g-(2-g)*ee)+2*(g-ee)*rt(ell))
 else:
  lo(tag+' size-monotonic',(g-ee)**2-ell*rr*rr,0)
  size=(1-g)*rr/((g-ee)**2+(g+ell*gp)*rr)
 hi(tag+' D',size,row[13])
 D0,t0,gam0,lam0,kap0,ell0=dp,tp,gp,lp,kp,ell
print('All S16 row comparisons passed directed intervals.')
