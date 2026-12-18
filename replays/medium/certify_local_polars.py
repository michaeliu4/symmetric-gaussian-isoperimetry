"""Continuous local-r eigenvalue and normal-norm bounds of T261/T264."""
exec(open(__file__.replace('certify_local_polars.py','certify_r256_257.py')).read().split("B=q('.18')")[0])
for tag,B,g,e,K,S,rjoin,rmax,lo0,loslope,m0,mslope,mg,pmax,ratio,n0,nslope,alph in [
 ('T261','.18','.495','.0319464','1.041','1.009','.067','.1281','.068','.65','.103','.69','.149','.115','.42','.101','.41','.22'),
 ('T264','.20','.494','.020','1.05','1.011','.075','.14612','.070','.8','.111','.6','.156','.132','.444','.109','.46','.10')]:
 B,g,e,K,S,rjoin,rmax,lo0,loslope,m0,mslope,mg,pmax,ratio,n0,nslope,alph=map(q,[B,g,e,K,S,rjoin,rmax,lo0,loslope,m0,mslope,mg,pmax,ratio,n0,nslope,alph])
 r=rjoin*z;p0=lo0+loslope*r;rho=B+p0;m=m0+mslope*r;n=n0+nslope*r;D=r/ratio;y=q('.80') if tag=='T261' else q('.78')
 pos(tag+' local top',p0*p0*(p0+(y-g)*B)-K*B*r*r/ratio)
 L1=K*e*D/(2*g*B);L2=K*e*D/(2*(lo0+y*B))
 for name,cost in [('low',(B*(1-g))**2+L1*L1/alph),('high',(p0+L2)**2+L2*L2/alph)]:pos(tag+' local norm '+name,m*m-S*K*(1+alph)*cost)
 expr=(g*B)**2+B*(rho+g*B)*r+2*e*(rho-B)*rho+K*e*e*D+2*e*m*m
 pos(tag+' local normal',n*n-expr)
 r=rjoin+(rmax-rjoin)*z;rho=B+pmax;m=mg;n=n0+nslope*r;D=q('.20') if tag=='T261' else q('.24')
 expr=(g*B)**2+B*(rho+g*B)*r+2*e*(rho-B)*rho+K*e*e*D+2*e*m*m
 pos(tag+' global normal',n*n-expr)
print('All T261/T264 local/global polar fit branches passed exact arithmetic.')
