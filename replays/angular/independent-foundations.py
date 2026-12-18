"""Supplementary exact signs for the range-independent normal-tilt interfaces."""
from fractions import Fraction as F
from pathlib import Path
import json,sympy as S
from math import comb
R=lambda x:F(str(x));sr=S.Rational
p=S.symbols('p');out={}
# Frozen-radius quadratic in the full odd test: signs independent of the surface.
for name,mu,zeta,kap,J in [('S98zzq','.351','.343','.474','3.20'),('R265','.3764','.371','.5035','3.16')]:
 mu,zeta,kap,J=map(sr,[mu,zeta,kap,J]);A=1+mu*(1-zeta)
 q2=S.Poly(2*A*mu*zeta+mu**2*((zeta*zeta+kap*kap)*p*p-2*(1-2*zeta+kap+(2*zeta-kap)*p)**2-kap*kap*J),p)
 disc=S.discriminant(q2.as_expr(),p)
 assert q2.LC()>0 and disc<0
 out[name+'_q2']={'leading':str(q2.LC()),'disc':str(disc)}
# Matrix sandwich quartics used for Sym C upper caps, with original weakest inputs.
def bern1(expr,var,lo,hi):
 pol=S.Poly(expr,var);n=pol.degree();vals=[]
 for i in range(n+1):
  vals.append(sum(co*sum(sr(comb(k,j)*comb(i,j),comb(n,j))*lo**(k-j)*(hi-lo)**j for j in range(min(i,k)+1)) for (k,),co in pol.terms()))
 return min(vals)
u=S.symbols('u')
for A,rr,cut,c in [('1.067','.193','.388','1'),('.86','.170','.32','.80')]:
 A,rr,cut,c=map(sr,[A,rr,cut,c]);b=sr('.22');m=sr('.471')*b
 pol=m*(1+u*u-b*u)*(A-u+rr)**2-u*(1-b*u)*(A-u-rr)**2
 vals=[bern1(pol,u,sr(0),cut),bern1(pol,u,cut,c)]
 assert min(vals)>0
 out['sandwich_'+str(A)]=list(map(str,vals))
# S98zzq's complete scalar tilt, including positivity of the affine slopes.
mu,zeta,kap,J,P=map(sr,['.351','.343','.474','3.20','.254']);A=1+mu*(1-zeta)
D,G,v=S.symbols('D G v');tau=sr('.244');r0=sr('.322');r=sr('.616');uu=sr('.399')
sg=(G+sr('.03452')*r0+(uu*(D-G)+sr('1.5')*tau*(1-(1-r*r/2)*v)/uu)/2)/(2+r)
loss=2*mu*((1-kap+P*P*kap/2)*sg+(kap-zeta)*sr('.120')*v+sr('.125')*kap/2*(sr('.93')*(D-G)+v/sr('.93'))+P*P*kap*D/2)+(sr('.02443')-sr('.00462'))*v
assert S.diff(loss,D)>0 and S.diff(loss,G)>0
vals=[loss.subs({D:1+r0,G:tau*(1+r0),v:k}) for k in [0,1]]
assert max(vals)<sr('.17758')
gap=sr('.51439')-sr('.01216')-sr('.000214')-max(vals)-r0
assert gap>0
out['S98zzq_scalar']={'loss':list(map(str,vals)),'gap':str(gap)}
# The R265 slopes claimed before its endpoint reduction.
mu,zeta,kap,P=map(sr,['.3764','.371','.5035','.25342']);A=1+mu*(1-zeta);J=sr('3.16')
for c,r0,r,uu,ww in [('.80','.350','.65','.32','.84'),('.73','.356','.64','.31','.85')]:
 c,r0,r,uu,ww=map(sr,[c,r0,r,uu,ww]);tau=P*c
 pure=mu**2*tau/2*((1-zeta)**2+kap**2*J+zeta**2*(1-zeta)**2/(kap**2-zeta**2))
 sg=(G+sr('.03452')*r0+(uu*(D-G)+sr('1.5')*tau*(1-(1-r*r/2)*v)/uu)/2)/(2+r)
 loss=2*mu*((1-kap+sr('.0048')*kap)*sg+(kap-zeta)*sr('.0935')*v+sr('.112')*kap/2*(ww*(D-G)+v/ww)+P*P*kap*D/2)+(pure-A*mu*zeta*sr('.03125'))*v
 assert S.diff(loss,D)>0 and S.diff(loss,G)>0
 out['R265_slopes_'+str(c)]=[str(S.diff(loss,D)),str(S.diff(loss,G))]
# Reconstruct the combined augmented/angular budgets in S98zzp and S98zzr.
for name,U,eta,lam,alpha,hh,muu,delta0,C2,Co,Ct,Aceil,Fceil in [
 ('S98zzp','1.38','.23','8.66','.278','.84','.511','.12','1.230','.767','.277','1.26','3.45'),
 ('S98zzr','1.375','.21','8.36','.284','.815','.441','.10','1.146','.498','.270','1.244','2.90')]:
 U,eta,lam,alpha,hh,muu,delta0,C2,Co,Ct,Aceil,Fceil=map(R,[U,eta,lam,alpha,hh,muu,delta0,C2,Co,Ct,Aceil,Fceil])
 P=R('.254');eta2=R('.16');delta=2-U*P*P;cost=U+eta+lam*P*P/(4*eta2)
 cj=2*(1+delta0)/R('1.6825');dj=(1+1/delta0)*muu*muu
 kk=cost*cj*R('2.198')-(lam-U)
 zz=2*U+lam/(4*alpha)-cost*cj*R('3.2')
 rr=cost*dj-(lam-U)*(1-P*P/2)
 ss=cost*cj*hh*P+(lam-U)*P*P
 CL=C2+Co/(U-1)+2*P*Ct+Ct*Ct/eta-R('.03125')*U
 ll=CL+lam*(eta2+P*P)+cost*cj*hh*P-(lam-U)*R('.03125')/2
 assert kk<0 and zz<0 and rr<0
 aa=lam*alpha/delta;ff=(ll+ss*ss/(-4*rr))/delta
 assert aa<Aceil and ff<Fceil
 out[name+'_variance']={'k':str(kk),'z':str(zz),'radial':str(rr),'mixed':str(ss),'VA_ceiling':str(aa),'L_ceiling':str(ff),'decimal_VA':float(aa),'decimal_L':float(ff)}
# The separate .125 normal-mixed coefficient used in S98zzq.
y=S.symbols('y');P=sr('.254');d0=sr('2.58')-sr('1.45')*y+P*P*y*y;v0=1-P*P*y
poly=sr('.930')*sr('.125')**2*d0-P*P*y*y*v0*(d0-v0)
vals=[bern1(poly,y,sr('.5'),sr('.85')),bern1(poly,y,sr('.85'),sr(1))]
assert min(vals)>0
out['S98zzq_mixed125']=list(map(str,vals))
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2));print('ALL EXACT FOUNDATION SIGNS PASSED')
