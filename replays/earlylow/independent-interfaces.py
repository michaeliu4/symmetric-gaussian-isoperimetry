"""Independent scalar interface checks. Rational arithmetic; roots bracketed at 10^-30."""
from fractions import Fraction as Fr
from math import isqrt
def q(x): return Fr(str(x))
def lo(x): return Fr(isqrt((x*10**60).numerator//(x*10**60).denominator),10**30)
def up(x): return lo(x)+Fr(1,10**30)
def emit(name,vals):
    assert min(vals)>0,(name,vals)
    print(name,[float(v) for v in vals],flush=True)

# Physical coverage, shared strict centering and pressure branch switches.
emit('S99z seams',[
 q('.347')**2-1-q('.228')+q('1.12'),
 1-q('1.191')*q('1.12')/4-q('.63'),
 q('1.04')**2-(1+q('.228')-q('.16')),
 q('1.37')**2-(1+q('.228')+q('.25')),
 q('1.685')**2-(1+q('.235')+q('1.60')),
 q('.018133')-q('.017')*q('1.064'),
 q('.45')-1/q('2.223'),q('1.050')-q('.990')-q('.025'),
 q('.021')-q('.06619')*q('.305')])
k=q('2.030'); J=q('.11275')*k+q('.054')*q('.27')
emit('V247 centering',[
 q('.06619')-2*q('.85')*J**2/(q('.75')*k),
 q('.305')-q('.235')*q('1.067')**4,
 q('.305')-((11+q('1.067'))*q('.34098')**2*q('1.067')**2-q('1.067')**4),
 q('.85')*J-q('.16')*q('1.113'),
 q('.16')-q('.85')*q('.375')**2/q('.75'),
 q('1.113')-(1+q('1.015')*q('.11083'))])

# Exact final pressure margins, with smaller low-pressure D bounds.
for label,rows in {
 'R329':[['.3181009','.275','.2755','.153'],['.31524','.275','.2652','.15115'],['.3037788','.266','.2428','.148'],['.30074','.266','.2353','.1461408']],
 'R331':[['.3181009','.282','.2588','.129974'],['.31524','.282','.2500','.128564'],['.3037788','.273','.2182','.1315577'],['.30074','.273','.2121','.1304384']],
 'R332':[['.3181009','.289','.2581','.100801'],['.31524','.289','.2494','.099356'],['.3037788','.279','.2208','.1020221'],['.30074','.279','.2146','.1008782']]
}.items():
 emit(label+' endpoint margins',[q(c)-q(a)-q(price)*q(D) for c,a,price,D in rows])

# R337 local improvement, every operation rational after stated narrowing.
l,P,A,w,theta,g,sg,e=map(q,['.3406','.34098','.31995','.73','.96','.482','.684','.055'])
r=g*l
alpha=(1-P*w)*(1-P*r)/((1+theta*w)*(1+theta*r))
J=l*(theta+l)*r*w/((1+theta*w)*(1+theta*r))
rho=P/theta*((1+theta*A)**2/(1+theta*r)**2-1)
H=alpha-J-rho-J*(A/l/g)**2/sg
X=P*(1+P/q('.673'))
extra=l*(r-(2*A-r)*e/sg+q('.228')*(r-A*e/sg)**2/(A-q('1.228')*r))
emit('R337 local constants',[J-q('.02696436'),H-q('.0857318'),q('.51374')-X,extra-q('.05546'),q('.228')*(J+H*e)-X*(q('.33289')-q('.31898'))])

# S99u and S99w feedback rederived from S99n section 3, applying outputs in order.
datasets={
 'S99u':{
 9: '.597 .3257 .973 1.13 .639 1.23 1.10 .475; .597 .3257 .973 .82 .590 1.23 1.047 .475; .244 .286 .855 .645 .390 .860 .755 .483; .153 .275 .822 .52 .303 .689 .640 .485',
 10:'.531 .3088 .973 .82 .522 1.16 .975 .478; .232 .276 .869 .535 .350 .790 .720 .484; .148 .266 .838 .49 .285 .649 .590 .487'},
 'S99w':{
 9:'.556 .333 .995 1.15 .644 1.23 1.1 .475; .556 .333 .995 .85 .590 1.23 1.047 .475; .273 .300 .896 .70 .430 .929 .80 .481; .177 .288 .861 .54 .335 .730 .647 .485; .130 .282 .843 .48 .290 .66 .61 .486',
 10:'.501 .316 .995 .83 .515 1.16 .97 .478; .246 .287 .904 .555 .365 .810 .735 .484; .189 .280 .882 .475 .320 .710 .650 .485; .132 .273 .860 .45 .278 .635 .584 .487'}}
for title,knots in datasets.items():
 for knot,raw in knots.items():
  l,p,ws,Xs,Ts,js=map(q,['.3349','.341','1.23','.142','.356','.323'] if knot==9 else ['.31766','.3229','1.16','.125','.317','.285'])
  amin=q('.247' if title=='S99u' else '.255')
  sg=q('.678' if title=='S99u' and knot==10 else '.684')
  J0=q(('.180' if knot==9 else '.166') if title=='S99u' else ('.181' if knot==9 else '.167'))
  wp,Gp=ws,q('.470')
  for idx,row in enumerate(raw.split(';')):
   D,A,Y,e,v,c,w,G=map(q,row.split())
   def shell(w,G):
    h=l*w*G;j=1-p*w-p*p*G
    delta=j-2*p*p*(Y-G)-p**3*w*Y**2/(G*sg)
    return (q('.28')+(1+p*p/8)/(6*delta)-q('1.5')*h)/(q('1.5')*j-J0)
   h=l*wp*Gp;j=1-p*wp-p*p*Gp
   delta=j-2*p*p*(Y-Gp)-p**3*wp*Y**2/(Gp*sg)
   X=min(Xs,p*A+p*p*e*D)
   Rp=p*p*D*(q('.570')-h)/delta
   Gamma=Rp+max(0,1-(j-js)/delta)*p*p*e*D
   def fhi(v):return (up(4*v*(1-v)+p*p*v*v)+p*v)/2
   def ftest(v):
    f=fhi(v) if v<q('.58') else 1/(2-p)
    return l*(v-A*f)**2/(f*(1-amin*f))-Gamma
   f=fhi(v) if v<q('.58') else 1/(2-p)
   hw=1/((1-v)*(amin+l*(w-A)**2/Gamma)+l)
   N=sg*(w-hw)+l*sg*(w-hw)**2/(sg+p*wp)-(c-w)*(1-l*w)
   metric=1-(2+X)*G+l*l*(3*G*G-G)
   margins=[delta,j-js,e-shell(wp,Gp),ftest(v),w-hw,N,metric]
   if v<q('.58'):margins.append(ftest(q('.58')))
   if c!=ws:
    c1=A+up(min(Ts,(q('.570')+js*e)*D)*(2+X/(1-p*wp)))
    c2=max(z/(1-v+l*z)+Rp/z*(1/sg+1/(1-p*wp)) for z in [l/(2+X),f])
    margins.append(c-min(c1,c2))
   emit(f'{title} k{knot} feedback {idx+1}',margins)
   print('outgoing L/D',float(shell(w,G)),flush=True)
   wp,Gp=w,G

# R234's eight apertures: independent lower T/upper T, normal, shell gates.
for knot,raw in [(9,'.33289 .68 .376 .509; .305 .65 .352 .477; .296 .594 .307 .458; .291 .555 .276 .447'),(10,'.31588 .65 .349 .459; .294 .62 .325 .441; .284 .561 .278 .426; .280 .535 .258 .421')]:
 l,P,amin,A,j,g0,c0,J0=map(q,['.33492','.34098','.2748','.33289','.323','.444','1.228','.181'] if knot==9 else ['.31766','.32285','.2652','.31588','.285','.454','1.151','.167'])
 d=knot+3;sg=q('.684');r=g0*l;m=1/(2+l)
 for idx,row in enumerate(raw.split(';')):
  A2,w,v,e=map(q,row.split())
  G=lambda s:s*(1-P*s)*(1-(s-l)/(2-P))
  h=G(w);delta=sg/((1-l*w)**2*(1-(w-P)/(2-l)))
  U=lambda t:w+delta*max(h-t,0)
  psi=lambda t:(1-(t-r)/(m-r))**2/r+4*(t-r)/(m-r)*(1-(t-r)/(m-r))/(r+m)+((t-r)/(m-r))**2/m
  def Qmin(A1,zeta):
   Q=lambda t:r*m*(w+delta*(h-t)-A1)**2-zeta*(r+m-t)*(1+w+delta*(h-t))
   c=Q(0);b=(Q(1)-Q(-1))/2;a=(Q(1)+Q(-1))/2-c
   assert a>0
   return c-b*b/(4*a)
  if idx==0:
   zeta=q('.026' if knot==9 else '.024')
   emit(f'R234 k{knot} preliminary W',[Qmin(A,zeta),q('.3165' if knot==9 else '.3005')-(A-q('.586')*zeta/(P+q('.586')))])
  if idx<2:
   A1=q(('.3165' if idx==0 else '.305') if knot==9 else ('.3005' if idx==0 else '.294'))
   zeta=q(('.029' if idx==0 else '.026') if knot==9 else ('.027' if idx==0 else '.022'))
   tlower=min((U(t)-A1)**2/(P*(psi(t)-q('.28'))) for t in [r,h])
   tupper=max(q('.570')*(d*a*a+P*a-1)+j*((P+o)*(A-a)-o*zeta)/l**2 for a in [amin,A1] for o in [q('.586'),q('.756')])
   emit(f'R234 k{knot} row{idx+1} W',[Qmin(A1,zeta),tlower-tupper])
  else:
   tlower=min((U(t)-A2)**2/(P*(psi(t)-q('.28'))) for t in [r,h])
   tupper=(q('.570')+j*prev_e)*(d*A2*A2+P*A2-1)
   emit(f'R234 k{knot} row{idx+1} T',[tlower-tupper])
  g=q('.47');Y=min(q('.995'),A2/l);qq=1-P*w-P*P*g
  de=qq-2*P*P*(Y-g)-P**3*w*Y**2/(sg*g)
  ratio=(q('.28')+(1+P*P/8)/(6*de)-q('1.50')*l*w*g)/(q('1.50')*qq-J0)
  emit(f'R234 k{knot} row{idx+1} v,e',[v-w*w/(1+w*w-P*w),e-ratio,r,h-r,m-h,c0-w+delta*(G(c0)-h)])
  prev_e=e

# R333 initial two normal updates; retain directed root brackets.
for knot,constants,updates in [
 (9,'.3349 .341 .3329 .2864 11 .323','.99 .0258 .373 .748 .820; .82 .023 .360 .725 .785'),
 (10,'.3176 .3229 .3159 .2755 12 .285','.94 .01935 .333 .687 .740; .74 .0172 .321 .666 .710')]:
 l,P,A,a0,d,j=map(q,constants.split());theta=q('.96');sg=q('.684');r0=q('.45')*l
 eta=(1-P*A)**2*(1+q('.45')*l*l)**2
 for idx,row in enumerate(updates.split(';')):
  c,G,v,C0,C1=map(q,row.split())
  al=(1-P*c)/(1+theta*c);H=eta*al;Y=l/q('.701')+al-H;X=P*(1+P/q('.673'))
  beta=q('.570')*P*P/(eta*(1-P*c));gamma=j/(eta*(1-P*c))-(1-eta)/eta
  alo=(lo(P*P+4*d*(1+G/beta))-P)/(2*d)
  fh=(up(4*v*(1-v)+P*P*v*v)+P*v)/2;fl=(lo(4*v*(1-v)+P*P*v*v)+P*v)/2
  E=l*(v-A*fh)**2/(fh*(1-a0*fh))
  vals=[Y*beta/gamma-X/(2*d*a0+P),H*G-X*(A-alo),E-G]
  for it,ceiling in [(0,C0),(1,C1)]:
   U=max(hi/(1-v+l*low)+G/low*(1/sg+it/(1-P*c)) for low,hi in [(r0,r0),(fl,fh)])
   vals.append(ceiling-U)
  emit(f'R333 k{knot} update {idx+1}',vals)

# S99u's two shifted covariance prices, not covered by its final-polynomial script.
for phase,line in [('I','1 .280 1.50 .870 .54 .112 .18 1.62 .364 .08 .3257'),('II','1.5 .275 1.991 .920 .42 .098 .32 1.05 .525 1 .286')]:
 c,A0,K,m,nu,B,shift,eY,eX,o0,A=map(q,line.split());v0=q('.2581');T=q('.960');om=q('4.90')
 de=(A+shift+T*v0)**2/(4*v0)-v0*m*m
 emit('S99u '+phase+' covariance',[eX-T*de-de*de/(4*eY)])
 for knot,l,p,J0,J1 in [(9,'.3349','.341',('.180' if phase=='I' else '.062'),('.108' if phase=='I' else '.027')),(10,'.31766','.3229',('.166' if phase=='I' else '.054'),('.098' if phase=='I' else '.017'))]:
  l,p,J0,J1=map(q,[l,p,J0,J1]);r=q('2.74')/(4*om*A0);h=p*q('.553')/(4*om*A0);z=(h+p*nu)**2/(4*r)
  j=2-max((c*T*T-o0)**2,(1-c*m*m)**2)/q('1.58');den=r*(2-B)-c*p*eY
  j0=(1-r)*B+(om-1)*A0*p*p+T*h+z-c*l*shift
  j1=(1-r)*q('.078')*m*m+om*A0*l*l*j+2*z-c*p*eX-(2*r*B*T+2*h+p*nu)**2/(4*den)
  emit(f'S99u {phase} k{knot} angular prices',[1+c-r-K,den-q('.390'),J0-j0,j1-J1])

# Complete half-reflection scalar prices in R329/R331/R332 (V230 section 3).
tables={
 'R329':[
  '9 .341 .12989 .08505 .15902 .3568 .128 .08506 .09378 .957 .490 .2755',
  '9 .336 .13139 .08505 .15889 .3504 .128 .08506 .0924 .957 .490 .2652',
  '10 .3229 .13149 .08762 .16146 .3399 .130 .07844 .08590 .960 .450 .2428',
  '10 .3188 .13272 .08762 .16135 .3345 .130 .07844 .08481 .960 .450 .2353'],
 'R331':[
  '9 .341 .12959 .08427 .15908 .3611 .131 .08858 .09617 .955 .510 .2588',
  '9 .336 .13109 .08427 .15895 .3546 .131 .08858 .09476 .955 .510 .2500',
  '10 .3229 .13117 .08694 .16153 .3448 .132 .08127 .08816 .959 .420 .2182',
  '10 .3188 .13240 .08694 .16142 .3394 .132 .08127 .08704 .959 .420 .2121'],
 'R332':[
  '9 .341 .12929 .08353 .15916 .3656 .133 .09203 .09855 .953 .510 .2581',
  '9 .336 .13078 .08353 .15902 .3591 .133 .09203 .09711 .953 .510 .2494',
  '10 .3229 .13088 .08624 .16158 .3489 .134 .08422 .09026 .957 .435 .2208',
  '10 .3188 .13211 .08624 .16147 .3435 .134 .08422 .08911 .957 .435 .2146']}
for label,table in tables.items():
 for idx,line in enumerate(table):
  k,U,d0,F,G,ell,hs,Bm,Bp,t,el,claim=map(q,line.split())
  l=q('.3349' if k==9 else '.3176');Delta=q('.00661' if k==9 else '.00262')
  rho=q('1.10');tau=q('.77');ff=q('1.42');r=F*0+q('.5');N=(1+ell)/2
  om=q('6.886' if label=='R329' else '6.855');A=q('3.78')/(2*om)
  nu=q(('.365' if k==9 else '.340') if label=='R329' else ('.370' if k==9 else '.350'))
  m=q('.935' if label=='R329' else '.93');gamma=q(('.038' if k==9 else '.034') if label=='R329' else ('.006' if k==9 else '.003'))
  xi=2*U*F/(1-Bp)
  h=U*q('.553')/(4*om*A)+U*U*hs/xi if label=='R329' else q('.163' if k==9 else '.146')
  z=(h+U*nu*N)**2/(4*r);j=2*N*N-(2*N-1)**2/q('1.58')
  M=A+(A*tau+gamma/l**2)*Delta
  J0=(ell/2-r)*Bm+A*U*U*(om*N*N-1-tau)+U*U*G/xi+h*t+z-gamma
  al=(1-r)*Bm*m*m+A*l*l*(om*j-ff)+2*z-gamma*(2+rho)*t*t
  be=2*r*Bp*t+2*h+U*nu*(2*N-1)+2*gamma*(1+rho)*t
  ep=r*(2-Bp)-gamma*rho
  if label!='R329':
   J0+=q('.0015');al-=q('.0915')*t*t;be+=q('.183')*t;ep-=q('.0915')
  price=xi*(M+J0*el)/d0
  emit(f'{label} row{idx+1} full-price',[ep,al-be*be/(4*ep),claim-price,om*N*N-1-tau,om*j-ff])
  print('price',float(price),'MD',float(xi*M/d0),'LD',float(xi*J0/d0),flush=True)
