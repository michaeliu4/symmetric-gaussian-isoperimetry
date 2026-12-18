from mpmath import iv
iv.dps=80
q=lambda x:iv.mpf(str(x));rt=iv.sqrt
B=q('.18');z=B*B;g=q('.495')
def hi(name,x,y):
 y=q(y);assert x.b<y.a,(name,x,y)
 print(name,'margin',float((y-x).a))
def lo(name,x,y):hi(name,-x,-q(y))
rows=[
 ['A','.24','.617','.604','.31','1.27','1.118','.959','.218','1.045','.570','.745','.787','1.61','.993','.164','.144','.117','.329','.64','.234','.245','.310','.42','.32','.170','.392','.250','1.29','.76471','.20460','.802'],
 ['B','.20','.610','.580','.29','1.20','1.104','.960','.212','1.024','.546','.734','.740','1.54','.973','.141','.126','.103','.310','.61','.235','.215','.279','.38','.30','.151','.365','.237','1.3055','.72481','.20351','.766']]
rows.append(['S19','.20','.600','.575','.29','.986','1.098','.961','.211','1.006','.541','.722','.725','1.51','.956679','.125','.119','.097','.302','.598','.237','.197','.265','.35','.29','.142','.354','.232','1.3055','.720338','.210232','.759'])
for row in rows:
 name=row[0];D,t,gamma,lam,kap,K,msq,r,J,qs,H,j,Y,Ap,om,P,N,L,u,n0,v,F,s1,s2,z0,z1,z2,mu,B0cap,B1floor,M1cap=map(q,row[1:]);e=z*kap; extra=q('.0015') if name=='S19' else q('.0017')
 m2=1-z*(1+D*(2*lam+q('.37')/q('.967')));lo(name+' m2',m2,row[7]);hi(name+' angular r',B*(1+D*(t+B*rt(q('2.18')*t*lam))/q('.967'))/rt(msq),row[8])
 chi=q(108)/q('9.7')**2+7*r*r/3;h=lam+rt(q('.37')*lam/q('.967'))
 hi(name+' J',(chi*t+B*h)*(1/q('.8875')+r*r/(chi*q('.967'))),row[9]);hi(name+' q',rt(lam*J),row[10]);hi(name+' H',(t+B*qs)/q('.967'),row[11])
 hi(name+' j',(rt(J/2)+B*(1+D*H)*rt(lam/2))**2+D*H*H,row[12])
 cost=(q('.09')*rt(lam/q('.967'))+mu*B*r*rt(lam/q('1.934')))**2/(4*(q('.8055')-(q('.126')*mu)**2/2));hi(name+' square cost',cost,extra)
 Aval=q('1.3055')*t+q('.09')*(q('1.68')*j+lam)+q('.0162')*(H+Y)+extra;hi(name+' Ap',Aval,row[14])
 Z0=1+z*D*(2*H+j);d0=D/(1+D);Z1=d0+z*D*(2*d0*H+j)
 hi(name+' Y',Aval+lam*Z0/2+rt(2*lam*Aval*Z1)+B*(qs+B*lam)/(1+D),row[13])
 lo(name+' K',K*(1-e*D)-1-(B+P)**2,0)
 for y in [q('.8'),q(1)]:lo(name+' shape top '+str(float(y.a)),(P+B*(y-g))*(P-B*y*om)**2-(1-g)*K*B*om*om,0)
 chi0=q('1.009')*K*(B+P)/2
 hi(name+' normal N',q('1.009')*(B+P)**2+e*D,row[17])
 hi(name+' L',B+P+q('.001')+B*e*D/(1-N),row[18])
 hi(name+' gradient error',(P+B*(1-g)+q('.002'))*rt(Y)+L*chi0*kap*B*rt(D),row[22])
 h1=4*L*L+2*L*F/s2;h2=1+msq-v/(2*s1)
 hi(name+' z0',(F*F+2*L*F*s2+v*s1/2+n0*h1)/(h1+h2),row[25]);hi(name+' z1',h1/(h1+h2),row[26]);hi(name+' z2',u*u*h2/(h1+h2),row[27])
 p0=g-q('1.505')*e;p1=(g-e)**2/(1-g)
 B0=(q('1.3055')-mu)*t+q('.09')*lam+q('.0162')*(H+Y)+extra+(q('1.5')+q('.015')*mu)*lam+B*(qs+B*lam)-q('.09')*mu*msq*qs+mu*rt(p0/2)-p0
 B1=(1-mu/rt(8*p0))*p1+B*(qs+B*lam)/(1+D)-q('.0162')*lam*(2*H+j)
 M1=rt(2*lam*Ap*(1+z*(2*D*H+(1+D)*j)))
 hi(name+' B0',B0,row[29]);lo(name+' B1',B1,row[30]);hi(name+' M1',M1,row[31])
# S20 endpoint ratios and reprice are purely algebraic rational formulas.
a0=q('.99')*q('.903');A0=a0*a0/(a0-q('.1512'));a1=q('1.04544');A1=a1*a1/(a1-q('.3024'))
hi('S20 k constant',q('.720338')+q('.075')*A0-q('.237')*a0,'.590')
hi('S20 k r',q('1.014')*A0-q('.99')*(a0-q('.354')*A0)-q('.309'),'.275')
hi('S20 k D',q('.297')*A0+q('.079113')-B*(q('.541')+B*q('.29'))/q('1.20')+q('.0162')*q('.29')*(2*q('.722')+q('.725')),'.321')
hi('S20 joint constant',q('1.84998')-q('.067')*A1,'1.752')
hi('S20 joint r',q('1.014')*A1-q('.99')*(a1-q('.354')*A1),'.973')
hi('S20 joint D',q('.26774')-A1*(q('.354')*q('.420')+q('.232'))+a1*q('.420')+q('.297')*A1-q('.36')*q('.541')/q('1.20'),'.422')
print('S17 A/B and S19 row checks and S20 repricing passed.')
