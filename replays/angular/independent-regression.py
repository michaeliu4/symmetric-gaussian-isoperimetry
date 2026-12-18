"""Exact independent reduced checks for S98zzq, R265, R266.
All displayed decimals parsed as rational; square-root comparisons are squared
only after both sides are shown nonnegative. Does not verify geometric inputs.
"""
from fractions import Fraction as F
from math import factorial,comb
from pathlib import Path
import json
R=lambda x:F(str(x))
out={}
def frac(x):return {'exact':str(x),'decimal':float(x)}
def tail(J,delta,k,A,y,P):
 J,delta,A,y,P=map(R,[J,delta,A,y,P]); eps=delta/(2*k-R('.646'));lam=R('.975')/(2*eps);c=k/lam
 assert eps>=(P*y)**2 and J>A>c
 arg=lam*(J-A); assert arg>0
 exp_upper=1/sum(arg**i/factorial(i) for i in range(51))
 return [(J/A)**k*exp_upper/(eps*J*(A-c))*sum(F(comb(k-1,i)*factorial(j+i),1)/(J**i*lam**(j+i+1)) for i in range(k)) for j in [1,2,3]]
qrows=[('.83','1.420',16,'1.88'),('.86','1.377',14,'1.85'),('.90','1.333',13,'1.83'),('.94','1.250',11,'1.77'),('.987','1.150',9,'1.67')]
rrows=[('.78','1.330',17,'1.77'),('.805','1.325',16,'1.78'),('.84','1.315',14,'1.80'),('.87','1.291',13,'1.79'),('.90','1.256',12,'1.77'),('.93','1.207',11,'1.72'),('.95','1.153',10,'1.67'),('.968','1.117',9,'1.66'),('.98614','1.0846',9,'1.61')]
for name,rows,J,P,caps in [('S98zzq',qrows,'3.20','.254',['.002','.000715','.00041']),('R265',rrows,'3.16','.25342',['.00146','.00054','.00030'])]:
 vals=[tail(J,d,k,A,y,P) for y,d,k,A in rows]
 for v in vals:assert all(a<R(b) for a,b in zip(v,caps))
 out[name+'_tails']=[{'y_max':row[0],'bounds':[frac(z) for z in v]} for row,v in zip(rows,vals)]
# R265 residual mixed estimate via independent power-to-Bernstein in y.
import sympy as S
y=S.symbols('y');sr=S.Rational
P=sr('.25342');h=1-P**2*y
caprows=[('.50','.78','1.33','0'),('.78','.805','1.325','-.28'),('.805','.84','1.315','-.49'),('.84','.87','1.291','-.95'),('.87','.90','1.256','-1.35'),('.90','.98614','1.207','-1.80')]
vals=[]
for lo,hi,cap,slope in caprows:
 lo,hi,cap,slope=map(sr,[lo,hi,cap,slope]);dd=cap+slope*(y-lo)
 pol=S.Poly(sr('.930')*sr('.112')**2*dd-P**2*y**2*h*(dd-h),y)
 n=pol.degree();cs=[]
 for i in range(n+1):
  cs.append(sum(co*sum(sr(comb(k,j)*comb(i,j),comb(n,j))*lo**(k-j)*(hi-lo)**j for j in range(min(i,k)+1)) for (k,),co in pol.terms()))
 assert min(cs)>0;vals.append(float(min(cs)))
out['R265_residual_bernstein']=vals
# R265 complete scalar tilt coefficients, the two affine endpoint checks.
P=R('.25342');mu,zeta,kap=map(R,['.3764','.371','.5035']);A=1+mu*(1-zeta);J=R('3.16');c1,c2,c3=map(R,['.00146','.00054','.00030'])
for cc,r0,rr,uu,ww,target in [('.80','.350','.65','.32','.84','.947'),('.73','.356','.64','.31','.85','.9222')]:
 c,r0,r,u,w,target=map(R,[cc,r0,rr,uu,ww,target]);tau=c*P;D=1+r0;gam=tau*D
 pure=mu**2*tau/2*((1-zeta)**2+kap**2*J+zeta**2*(1-zeta)**2/(kap**2-zeta**2))
 tail=mu**2*kap**2*(J*J*c1+2*J*c2+c3)/4+mu**2*tau*P**2*kap**2*(J*c1+c2)
 endpoints=[]
 for v in [F(0),F(1)]:
  sg=(gam+R('.03452')*r0+(u*(D-gam)+R('1.5')*tau*(1-(1-r*r/2)*v)/u)/2)/(2+r)
  loss=2*mu*((1-kap+R('.0048')*kap)*sg+(kap-zeta)*R('.0935')*v+R('.112')*kap/2*(w*(D-gam)+v/w)+P*P*kap*D/2)+(pure-A*mu*zeta*R('.03125'))*v
  endpoints.append(loss)
 el=R('3.78')/(R('.25')**2*R('.90'))
 gap=A*A-1-tail*el-max(endpoints)-r0
 assert gap>0
 inverse=1/((1-tau)*(1+(1-P*P)**2*(1+R('.465')*P*P)**2*r0))
 assert inverse<target
 out['R265_c'+cc]={'loss_endpoints':[frac(x) for x in endpoints],'contradiction_gap':frac(gap),'inverse_ratio':frac(inverse)}
# R266 ellipsoid after Young, exact triangle vertices; all overestimates monotone.
r0=R('.3884');D=1+r0;t=1-kap
rows=[('.50','.78','.079','.73','.17400','.16921','.02574','.12927'),('.78','.90','.105','.73','.18384','.17459','.02183','.12950'),('.90','.932','.113','.73','.18676','.17603','.02016','.12915'),('.932','.98614','.127','.717','.18912','.17619','.01971','.12933')]
result=[]
for row in rows:
 lo,hi,w,c,Qcap,Dcap,mcap,ecap=map(R,row);a=P*hi;B=P*P*hi;tau=P*c
 m=R('.021843')+mu*(kap-zeta)*P*(R('.86')-R('.25')*lo)-A*mu*zeta*R('.0625')*lo
 assert 0<m<mcap
 vals=[]
 for gam,X in [(F(0),F(0)),(tau*D,F(0)),(tau*D,tau*D)]:
  Y=tau*(D-gam);V=R('1.018')*(D-gam)/R('.477')
  U1=(4*t*kap*a)**2*(gam-X)+4*kap**4*a**4*V;U2=R('2.5')*Y+P*P*X/4
  assert U1>=0 and U2>=0
  Q=t*t*(R('1.5')*Y+X)+2*t*kap*B*X+2*kap**2*a**2*(gam-X)+(U1/w+w*U2)/2
  dw=t*(gam+R('.03452')*r0)+kap*B*D
  vals.append((Q,dw));assert Q<Qcap and dw<Dcap
 # Verify printed ecap by squaring the sqrt in 266.1 against a positive bound.
 root_bound=2*ecap-mu*Dcap-mcap
 assert root_bound>0 and root_bound**2>mu*mu*Qcap+2*mu*mcap*Dcap+mcap*mcap
 gap=R('.52956')-R('.01134')-ecap-r0;assert gap>0
 inv=1/((1-P*c)*(1+(1-P*P*hi)**2*(1+R('.465')*R('.25')**2)**2*r0))
 assert inv<R('.900')
 result.append({'y':[str(lo),str(hi)],'Qmax':frac(max(v[0] for v in vals)),'Dmax':frac(max(v[1] for v in vals)),'m':frac(m),'gap':frac(gap),'inverse':frac(inv)})
out['R266_rows']=result
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2))
for k,v in out.items(): print(k, v if not k.endswith('tails') else 'all tail bounds passed')
print('ALL RATIONAL ASSERTIONS PASSED')
