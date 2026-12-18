"""Independent exact checks of scalar interfaces, boundaries, and tail truncations."""
from fractions import Fraction as Q
from math import factorial,comb
from pathlib import Path
import json,ast
P=Path(__file__).resolve().parent;out=[]
def ck(name,x,strict=True):
 x=Q(x);ok=x>0 if strict else x>=0;out.append({'name':name,'value':str(x),'decimal':float(x),'pass':ok});assert ok,(name,x)
def exp_upper(x,N=40):
 # Last-term ratio dominates the whole positive tail.
 assert x>=0 and x<N+2
 return sum(x**k/factorial(k) for k in range(N+1))+x**(N+1)/factorial(N+1)/(1-x/(N+2))
def exp_neg_upper(x,N=90):return 1/sum(x**k/factorial(k) for k in range(N+1))

def atan_partial(x,N):return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(N))
pi_upper=16*atan_partial(Q(1,5),33)-4*atan_partial(Q(1,239),32)
ck('sqrt_two_upper',Q('1.414213562373096')**2-2)
ck('sqrt_pi_over_two_upper',2*Q('1.253314137315501')**2-pi_upper)
ck('inverse_sqrt_pi_lower',1-pi_upper*Q('.564189583547756')**2)

# Actual contact interval enters the a-boxes and the local reset range.
bm,bp=Q('.25083'),Q('.25342');B=Q('.064516')
ck('a_lower',bm/2-Q('.125'));ck('a_upper',Q('.25')-bp*Q('.98614'))
ck('reset_root_gt_.88',1-Q('.88')**2-bp*Q('.88'));ck('denominator_unclipped',1-bp*Q('1.4'));ck('clip_2.1_positive',1-bp*Q('2.1'))
ck('cap_at_.65',Q('.793')-(Q('.607')+Q('1.24')*(Q('.8')-Q('.65'))),False)
ck('cap_terminates_.752',Q('.74')-(Q('.607')+Q('1.24')*(Q('.8')-Q('.752'))))
ck('cap_terminates_.694',Q('.74')-(Q('.607')+Q('1.24')*(Q('.8')-Q('.694'))))
ck('T202_inactive_high_support',Q('.80')-Q('.793'))
ck('safe_low_delta_cut',1-Q('.881')**2-bp*Q('.881'))

# Reconstructed nodal barrier: P_j +(2/9)b²/(1+s²)−.15b².
# Verify C1 joins and endpoint asymptotes for both beta coefficients.
s=ast.parse((P/'original/B197.py').read_text());dat=ast.literal_eval(next(n.value for n in s.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='dat' for t in n.targets)))
for name in ['B199-low50','B197-carrier']:
 tree=ast.parse((P/'original'/(name+'.py')).read_text());other=ast.literal_eval(next(n.value for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='dat' for t in n.targets)));assert dat==other
for j,d in dat.items():
 for term in [0,1]:
  L,R=d['L'][term],d['R'][term];dl,dr=Q(d['DL']),Q(d['DR'])
  assert Q(L[-1],1)/dl==Q(R[0],1)/dr
  assert (len(L)-1)*Q(L[-1]-L[-2],1)/dl==(len(R)-1)*Q(R[1]-R[0],2)/dr
  assert L[0]==L[1]
 ck('carrier_infinity_'+j,4-Q(d['R'][0][-1],d['DR']))
for end,debit,name in [(Q(1),Q('.0043'),'left'),(Q('2.4'),Q('.0106'),'right')]:
 ck('carrier_debit_'+name,debit-bp**2*(Q('.15')-Q(2,9)/(1+end**2)))
ck('carrier_anchor',4*(1-Q('1.414214'))+Q('.108')*bm**2-(-Q('1.659')+(Q(2,9)-Q('.15'))*bm**2))
# Y_j(0) upper from C envelope and gamma >= (1-.005325)b.
r=bp**2;rt=Q('1.414213562373096');Cpoly=1+r/6+Q('.055')*r*r
ck('zero_normal_mean_envelope',Q('.967675')-rt*(exp_upper(r/2)*Cpoly-1)/r)
# C envelope already exceeds V174's global C upper at b_min.
ck('C_envelope',Q('.564189583547756')*(1+bm**2/6+Q('.055')*bm**4)-Q('.57020668'))
ck('gamma_relative_upper',Q('.005325')*bm-(Q('.25212797')-bm))
ck('gamma_relative_lower',Q('.005325')*bp-(bp-Q('.25212748')))
ck('weight_outward_upper',Q('.697')-Q('.57020668')-Q('.25212797')/2)
ck('weight_inward_upper',Q('.445')-Q('.57020668')+Q('.25212748')/2)
ck('weight_inward_positive',Q('.57020639')-Q('.25212797')/2)

# The short-longitudinal denominator and both shoulder simplifications.
c=Q(1,15)/Q('.00288')
ck('J_positive',28-c)
ck('longitudinal_2.4',28-c/Q('3.4')-1/Q('.048'))
ck('longitudinal_2.5',28-c/Q('3.5')-1/Q('.047'))
ck('longitudinal_far',Q('.11')-Q('.75')**2*4/(Q('8.8')*4-Q('11.83')))
ck('native_B197',Q('.19')*Q('.48180')**2-Q('.042'))
ck('native_B199',Q('.19')*Q('.24180')**2+Q('.011')-Q('1.302')/Q('31.46')*(1-Q('.2819'))**2)
ck('native_root_floor',Q('1.7')*Q('.04675')-Q('.2819')**2)
s0=Q('.86');AA=lambda s:2*s*s+7*(s-1)**2*(1+s);DD=lambda s:4*s+7*(3*s*s-2*s-1)
ck('native_A_lower',AA(s0)-DD(s0)**2/22-Q('1.7'))
ck('native_caps',Q('.042')-Q('1.302')/Q('31.46'))
ck('native_far',Q('.19')-Q('1.33')/Q('31.46'))
ck('single_clip_mid',Q('.08')-Q('.072'));ck('single_clip_far',Q('.16')-Q('.072'))
ck('hinge_constant',Q('.0166')-Q('.254')*Q('1.225')*Q('.36')*Q(4,27))
ck('hinge_linear',Q('.075')-Q('.254')*Q('1.225')*Q('.36')*Q(2,3))

for w,cap in [(Q('.4'),Q('.91')),(Q('.5'),Q('.83')),(Q('.6'),Q('.74'))]:
 e=(w-Q('.125'))**2/Q('1.33');lhs=Q('1.5')-e/2-cap*Q('1.33')
 ck('far_geometry_lhs/'+str(w),lhs);ck('far_geometry_square/'+str(w),lhs**2-e)
 ck('far_geometry_lowbranch/'+str(w),(1-cap*(w-Q('.125'))**2)**2-Q(1,2))
beta=Q('.444')/Q('.71');rbar=beta**2*(1+Q('.18')+Q('.4')*beta+Q('.3')*beta**4)
ck('high_angle_eta',Q('.20')-Q('.08')*rbar**5-Q('.19'))
ck('far_cross_mean_credit',bm**2*Q('.4827')-Q('.03'))
ck('left_cross_mean',Q('.00646')-2*B*Q('.49')*Q('.10'))
ck('low_fstar',Q('.22')**2*(1-B)-(Q('.4827')-Q('.27'))**2)
ck('high_angle_center_argument',Q('.27')+Q('.22')*Q('1.015')-Q('.515')*(Q('.694')*Q('1.015')+B))

def power_bounds(v,nu,de):
 v=Q(v)**nu;scale=10**30;N=v.numerator*scale**de//v.denominator
 lo=0;hi=1<<((N.bit_length()+de-1)//de)
 while hi-lo>1:
  mid=(hi+lo)//2
  if mid**de<=N:lo=mid
  else:hi=mid
 return Q(lo,scale),Q(lo+1,scale)
I=Q('1.06')*Q('.623')**2/Q('1.58');j=(Q('.65')**2+Q('.0065'))/Q('1.82')
C=Q('.2079')+I-j
for d,delta in [(Q('1.015'),Q('.57')**2-Q('.22')**2),(Q('1.18'),Q('.65')**2-Q('.57')**2)]:C-=delta*(power_bounds(d,91,50)[0]-1)/Q('1.82')
ck('shoulder_C_upper',Q('.21')-C);ck('shoulder_I_lower',I-Q('.26'))
v=Q('2.5');pl,pu=power_bounds(v,9,50);nl,nu=power_bounds(v,-7,5)
sl,su=power_bounds(v,-41,50);dl,du=power_bounds(v,-12,5)
ck('positive_tangent_height',Q('1.18')-pu);ck('negative_tangent_height',nl-Q('.277'))
ck('positive_tangent_slope_right',Q('.086')-Q('.18')*su);ck('positive_tangent_slope_left',Q('.18')*sl-Q('.084'))
ck('negative_tangent_slope_right',Q('.156')-Q('1.4')*du);ck('negative_tangent_slope_left',Q('1.4')*dl-Q('.155'))

# T175 arm envelopes at every required endpoint; convexity supplies intervals.
for lo,hi,slope,label in [(Q('2.4'),Q('2.5'),Q('.14'),'B194'),(Q('2.5'),Q(4),Q('.084'),'B193')]:
 for v in [lo,hi]:
  hh=Q('.469')-slope*(v-Q('2.5'));ck(label+'/h_endpoint/'+str(v),hh**10*v**7-Q('.89')**10)
ck('far_h_low',Q('.68')**5*4-Q('.89')**5)
ck('far_power_low',Q('.65')**25*4**8-1)
ck('high_h_2.5',Q('.679')-(Q('1.28')-Q('.35')*(Q('2.5')-Q('.125')*Q('2.5')**2)))
ck('high_h_plateau',Q('.66')-(Q('1.28')-Q('.35')*(Q('2.65')-Q('.125')*Q('2.65')**2)))
ck('high_P_plateau',Q('.10933')-(Q('.35')**2*(Q('2.65')-Q('.125')*Q('2.65')**2)+Q('1.18')*(Q('.67')**2-Q('.735')**2)))
for v in [Q('2.4'),Q(4)]:ck('lower_center_argument/'+str(v),Q('.65')*v-Q('.17965')-Q('.515')*(Q('.96')*v+B))
# Positive Taylor remainder on inward domain is below 10^-100.
ck('Taylor_300_remainder',Q(1,10**100)-Q(3)**17*Q(17)**301/factorial(301))
# Outward tails; derivative of log-integrand is decreasing.
for c2,c1 in [(Q('.08'),Q('.100')),(Q('.0868'),Q('.1045'))]:
 for k,H,rl,rh in [(16,3,'4','4'),(4,6,'2','2'),(3,7,'1.7320508','1.7320509'),(2,9,'1.4142135','1.4142136'),(1,12,'1','1')]:
  rl,rh=Q(rl),Q(rh);decay=k*H+c1*rl*H+c2*k*H*H;rate=Q(k)*H/(1+H)+c1*rl+2*c2*k*H
  ck(f'outward_tail/{c2}/{k}',Q('1e-5')-rh*Q(1+H)**k*exp_neg_upper(decay)/rate)
for c2,c1 in [(Q('.58'),Q('.102')),(Q('.5868'),Q('.106'))]:
 H=12;ck('zero_angle_tail/'+str(c2),Q('1e-5')-exp_neg_upper(c2*H*H-c1*H)/(2*c2*H-c1))
# Far half-normal integral: e^(a u) series, even/odd half-Gaussian moments.
a=Q('.065');sqrtpi2=Q('1.253314137315501');terms=[]
for j in range(32):
 if j%2==0:
  m=sqrtpi2
  for i in range(1,j,2):m*=i
 else:
  m=Q(1)
  for i in range(2,j,2):m*=i
 terms.append(a**j*m/factorial(j))
# Every parity subsequence ratio is a²/(j+2), so bound each tail geometrically.
integral=sum(terms)+terms[-2]*(a*a/32)/(1-a*a/32)+terms[-1]*(a*a/33)/(1-a*a/33)
ck('far_half_normal',2-(2*Q('.697')+Q('.445')*integral))
(P/'logs/interfaces.json').write_text(json.dumps(out,indent=2));print(len(out),'exact checks passed')
