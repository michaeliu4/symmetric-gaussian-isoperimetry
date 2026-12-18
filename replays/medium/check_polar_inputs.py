from mpmath import iv
iv.dps=80
q=lambda x:iv.mpf(str(x));rt=iv.sqrt
def hi(tag,v,cap):
 cap=q(cap);assert v.b<cap.a,(tag,v,cap)
 print(tag,'upper',float(v.b),'margin',float((cap-v).a))
def lo(tag,v,cap):hi(tag,-v,-q(cap))
def mx(a,b):return a if a.a>b.b else b if b.a>a.b else iv.mpf([max(a.a,b.a),max(a.b,b.b)])
# .18 corrected T261 data.
g=q('.495');B=q('.18');e=B*B*q('.986');D=q('.20');rho=q('.295');K=q('1.041');S=q('1.009');P=q('.115')
lo('T261 K',K*(1-D*e)-1-rho*P,0);hi('T261 N',S*rho*rho+D*e,'.095')
L1=K*e*D/(2*g*B);L2=K*e*D/(2*(P+q('.8')*B))
G2=S*K*q('1.22')*mx(q('.0909')**2+L1*L1/q('.22'),(P+L2)**2+L2*L2/q('.22'))
hi('T261 norm',rt(G2),'.149')
H4=(S*K)**2*(K*(B*B*(1-g)**2+B*q('.1281')*(P-B*(1-g)))+2*P*P*K*e+(q('2.05')*K*e)**2*D)
hi('T261 H4 coefficient',H4,'.01213')
trace=(1-e)/S-2*(1-g)*K*e/g
lo('T261 G trace',trace,'.890');lo('T261 compensator',q('.485')*trace,'.430')
# .20 T264 data.
g=q('.494');B=q('.20');e=q('.020');D=q('.24');rho=q('.332');P=q('.132');K=q('1.05');S=q('1.011')
lo('T264 K',K*(1-D*e)-1-rho*P,0);hi('T264 N',S*rho*rho+D*e,'.117')
L1=K*e*D/(2*g*B);L2=K*e*D/(2*(P+q('.78')*B))
G2=S*K*q('1.1')*mx(q('.1012')**2+10*L1*L1,(P+L2)**2+10*L2*L2)
hi('T264 norm',rt(G2),'.156')
H4=(S*K)**2*(K*(B*B*(1-g)**2+q('.1462')*B*(P-B*(1-g)))+2*P*P*q('1.03')*K*e+(q('2.06')*K*e)**2*D)
hi('T264 H4 coefficient',H4,'.01455')
# .22 T265 normal and fourth prices.
g=q('.492');B=q('.22');e=q('.022264');D=q('.23');P=q('.14');rho=q('.36');K=q('1.06');S=q('1.013')
L1=K*e*D/(2*g*B);L2=K*e*D/(2*(P+q('.78')*B))
G2=S*K*q('1.09')*mx((B*(1-g))**2+L1*L1/q('.09'),(P+L2)**2+L2*L2/q('.09'))
hi('T265 norm',rt(G2),'.164')
factor=(S*K)**2
hi('T265 H4 constant',factor*(K*B*B*(1-g)**2+2*P*P*q('1.05')*K*e),'.01640')
hi('T265 H4 r',factor*K*B*(P-B*(1-g)),'.00760')
hi('T265 H4 D',factor*(q('2.08')*K*e)**2,'.00278')
hi('T265 commutator negative trace',(q('.252')*q('.218'))**2/(4*g*q('.20')),'.0077')
constant=(g*B)**3+2*P*rho*rho*e+K*rho*e*e*D+q('.361')*q('.164')**2*e+q('.164')*q('.10')*e*q('.175')*q('.48')
slope=B*((g*B)**2+rho*g*B+rho*rho)
hi('T265 TN constant',constant,'.00237');hi('T265 TN slope',slope,'.0397')
# .22 small displacement T267 H4 via independent trace expansion.
e=q('.0155');D=q('.0676');m=q('.112')
Gtrace=q('1.022')+e*m*m+2*e*(q('.073')/q('.251')+q('.35')*m)+q('.15')**2*D
H4=(B*(1-g))**2*(1-q('.20')**2*g*(1-g))+e*m**4+4*e*(q('.073')**3/q('.251')+q('.35')*m**3)+6*m*m*q('.15')**2*D+4*m*q('.15')**3*D*D+q('.15')**4*D**3
hi('T267 Gtrace',Gtrace,'1.035');hi('T267 H4',H4,'.01265')
neg=q('.185')**2*(rt(q('1.023'))*q('.097')*e+q('2.06')*q('.22')*q('.32'))**2/(4*g*q('.20'))
hi('T267 negative trace',neg,'.00187')
print('All reconstructed polar matrix scalar constants passed directed intervals.')
