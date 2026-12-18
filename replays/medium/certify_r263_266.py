"""Independent continuous entry-ray arithmetic for R263/R265 and tightened static windows."""
exec(open(__file__.replace('certify_r263_266.py','certify_r256_257.py')).read().split("B=q('.18')")[0])
# R263
B=q('.20');g=q('.492');e=q('.0488');ga=q('.65')+q('.24')*z;d=q('.33')+q('.16')*z
rr=ga-g+(2-g)*e;om=q('.224')+q('.188')*z;hh=q('.19')+q('.13')*z;rho=B+hh;K=q('1.10')+q('.10')*z;m=q('.275')+q('.195')*z;n=q('.192')+q('.10')*z
pos('R263 size',d*((g-e)**2+(g+q('.367')*ga)*rr)-(1-g)*rr)
pos('R263 translation',2*om*(g-e)+(g+q('.367')*ga)*om*om-rr)
pos('R263 K',K*(1-e*d)-1-rho*hh)
for y in [q('.675'),q(1)]:pos('R263 top '+str(y),(hh+B*(y-g))*(hh-B*y*om)**2-B*K*(1-g)*om*om)
L1=q('.0901')+q('.056')*z;L2=q('.0274')+q('.0045')*z
pos('R263 L1',q('.4')*g*L1-K*e*d);pos('R263 L2',2*(hh+q('.135'))*L2-K*e*d)
for name,cost in [('low',q('.1016')**2+L1*L1/q('.34')),('low2',L1*L1*(1+1/q('.34'))),('high',(hh+L2)**2+L2*L2/q('.34'))]:pos('R263 norm '+name,m*m-q('1.011')*q('1.34')*K*cost)
V=g*g*B*B+B*(rho+B*g)*rr+e*m*m;pos('R263 normal',n*n-V)
ss=q('.024')+q('.035')*z;RR=rho+q('.011')
B1=q('.41')*ga*d*(m*m/(8*ss)-q('.435')*q('.18')/2);C1=RR*m*n+2*ss*(RR+B)*(n+q('.007'))
pos('R263 B1 chord',q('.0312')+q('.0455')*z-B1);pos('R263 C1 chord',q('.027')+q('.072')*z-C1)
pos('R263 constant chord',q('.07228')+q('.0688')*z-(V+q('.042')*ga+B*ss*(q('1.22')+ga)))
pos('R263 gamma face',ga-(q('.5701')+q('.1053')*z+q('.07228')+q('.0688')*z+(-q('.0217')+q('.0455')*z)*ga/2+(q('.027')+q('.072')*z)*(q('.8063')+q('.149')*z)/2+q('.0013')))
# R265 twin ray
B=q('.22');g=q('.490');ga=q('.665')+q('.225')*z;kap=q('.745')+q('.475')*z;e=B*B*kap;gm=g-q('1.51')*e;rr=ga-gm;d=q('.32')+q('.15')*z;hh=q('.194')+q('.138')*z;om=q('.218')+q('.206')*z;K=q('1.095')+q('.125')*z;m=q('.257')+q('.21')*z;n=q('.202')+q('.109')*z;rho=B+hh;RR=rho+q('.009')+q('.007')*z;ss=q('.022')+q('.033')*z
pos('R265 size',d*((g-e)**2+(g+q('.367')*ga)*rr)-(1-g)*rr)
pos('R265 translation',2*(g-e)*om+(g+q('.367')*ga)*om*om-rr)
pos('R265 K',K*(1-e*d)-1-rho*hh)
for y in [q('.675'),q(1)]:pos('R265 top '+str(y),(hh+B*(y-g))*(hh-B*y*om)**2-(1-g)*K*B*om*om)
L1=q('.0587')+q('.0984')*z;L2=q('.0185')+q('.0168')*z
pos('R265 L1',2*g*B*L1-K*e*d);pos('R265 L2',2*(hh+q('.675')*B)*L2-K*e*d)
for name,cost in [('low',q('.1122')**2+L1*L1/q('.235')),('low2',L1*L1*(1+1/q('.235'))),('high',(hh+L2)**2+L2*L2/q('.235'))]:pos('R265 norm '+name,m*m-q('1.013')*K*q('1.235')*cost)
V=lambda gamma:g*g*B*B+B*(rho+g*B)*(gamma-gm)+e*m*m
pos('R265 normal',n*n-V(ga))
u=q('.91');Fu=u*(2-u)
Af=lambda gamma:Fu*V(gamma)+(q('.052')*u+(1-u)**2)*gamma+u*u*B*ss*(kap+gamma)
Pf=lambda gamma:u*u*B*q('2.062')*gamma*d*(m*m/(8*ss)-q('.41')*q('.20')/2)
Cf=u*u*(RR*m*n+2*ss*(RR+B)*(n+q('.009')))
Ast=q('.0826')+q('.0826')*z;Pst=q('.0268')+q('.0447')*z;Cst=q('.0232')+q('.0681')*z
pos('R265 A chord',Ast-Af(ga));pos('R265 P chord',Pst-Pf(ga));pos('R265 C chord',Cst-Cf)
pos('R265 gamma face',ga-(q('.57773')+q('.09187')*z+Ast+(Pst-q('.06082'))*ga/2+Cst*(q('.4085')+q('.065')*z)+q('.00085')))
pos('R265 P at lower gamma',q('.0325')-Pf(gm))
pos('R265 kappa face',q('.15')*(q('.969')*kap+q('.097'))-(q('.25')-q('.425')*gm+Af(gm)+Cst*Cst/(8*(q('.06582')-q('.0325')))))
print('R263/R265 continuous physical-entry rays passed exact arithmetic.')
