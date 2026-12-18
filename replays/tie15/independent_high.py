"""Independent exact rational reconstruction of the k15 high-band scalar controls.
Source: 052ccab7... S98zzzy/z,S99a/b,V226/a/b,V227,V228,R215.
Tests scalar implications only; geometric input lemmas remain separate.
"""
import sympy as s
from math import isqrt, factorial
Q=s.Rational
r,t,w=s.symbols('r t w')
def q(x): return Q(str(x))
def bern(poly,x,lo,hi,n=None):
    p=s.Poly(s.expand(poly),x); n=p.degree() if n is None else n
    assert p.degree()<=n
    c=s.Poly(s.expand(p.as_expr().subs(x,q(lo)+(q(hi)-q(lo))*x)),x)
    return [sum(c.nth(j)*s.binomial(i,j)/s.binomial(n,j) for j in range(i+1)) for i in range(n+1)]
def signs(label,poly,x,cuts,n=None):
    mins=[min(bern(poly,x,a,b,n)) for a,b in zip(cuts,cuts[1:])]
    print(label,[float(v) for v in mins],flush=True); assert min(mins)>0
def sqrtbounds(x,places=30):
    scale=10**places; x=Q(x); z=isqrt(int(x.p*scale**2//x.q))
    return Q(z,scale),Q(z+1,scale)
def moment_upper(P,k):
    pi0,pi1=q('3.14159265'),q('3.14159266')
    a,b=sqrtbounds(pi0/k)[0]/2,sqrtbounds(pi1/k)[1]/2
    M={0:(a,b),1:(1/(2*k),1/(2*k))}
    poly=s.Poly(s.expand(P),w)
    for j in range(2,poly.degree()+1): M[j]=tuple((j-1)/(2*k)*z for z in M[j-2])
    return sum(c*M[j][1 if c>=0 else 0] for (j,),c in poly.terms())
print('Gaussian moment upper bounds',flush=True)
for name,xi,b,qq,kind,lim in [('V226',q('.143'),q('.2591'),1-q('.143')*q('.2591'),'old',q('.106')),
 ('V226b',q('.185'),q('.2591'),1-q('.185')*q('.2591'),'old6',q('.102')),
 ('V227F',q('.1875'),q('.2591'),1-q('.1875')*q('.2591'),'F',q('.10016')),
 ('V227g',q('.1875'),q('.2591'),q('.950'),'g',q('.1697')),
 ('V228F',q('.1897'),q('.2591'),1-q('.1897')*q('.2591'),'F',q('.100')),
 ('V228g',q('.1897'),q('.2591'),q('.9473'),'g',q('.170'))]:
    k=(1+qq+2*b*xi/3)/2
    poly=(qq*w**3/3)*(1+xi*w/6)
    order=6
    if kind.startswith('old'):
        poly*=1+(xi*w)**2/9; order=4 if kind=='old' else 6
    else:
        if kind=='g':poly=w*w/2*(1+2*xi*w/3+(xi*w)**2/9)
        z=xi*xi*w**4/18;poly*=1-z+z*z/2
    poly*=sum((-b*w-xi*w**3/3)**j/factorial(j) for j in range(order+1))
    out=moment_upper(poly,k);print(name,float(out),'margin',float(lim-out),flush=True);assert out<lim
print('Radial remainder controls',flush=True)
dp=1-t*t; V=1+t*t
for name,h,S,U,Uhi,price,cuts in [
 ('V226', '.139','.982','1.3933','1.402','.157',[0,'.2','.4',1]),
 ('V226last','.166','.982','1.3933','1.402','.149',[0,'.2','.4',1]),
 ('V226a','.153','.982','1.3933','1.402','.151',[0,'.2','.4',1]),
 ('V226b','.20','.976','1.3964','1.3974','.14',[0,'.4',1])]:
    h,S,U,Uhi,price=map(q,[h,S,U,Uhi,price]);W=U*dp+V
    clear=V**3*W**2
    val=(2*t+S*dp)*dp*(q('1.253315')*((2*U*dp+V)*V**2/(2*U**3)+h*h/2*(2*U**3*dp**3+4*U**2*dp*dp*V+6*U*dp*V**2+3*V**3)/(2*U**5))-h*V*W**2/Uhi**4)
    signs(name,price*clear-val,t,cuts,10)
for name,h,S,U0,U1,price in [('V227','.225','.976','1.3964','1.3970','.132'),('V228','.220','.976','1.3954','1.3969','.133')]:
    h,S,U0,U1,price=map(q,[h,S,U0,U1,price]);Us=[U0,U1]
    clear=V**5*(U0*dp+V)**2*(U1*dp+V)**2
    val=0
    for k,ak in enumerate([q('1.253315'),1,q('1.253315'),2,3*q('1.253315')]):
        m=k+1;U=Us[k%2];other=Us[1-k%2]
        val+=(-h)**k/factorial(k)*ak*(2*t+S*dp)*dp*V**(5-m)*(other*dp+V)**2/(2*U**(m+2))*sum((2*(j+1) if j<m else m)*(U*dp)**(m-j)*V**j for j in range(m+1))
    signs(name,price*clear-val,t,[0,'.2','.4',1],18)
print('Signed transported mixed upper cases',flush=True)
for name,e,delta,m,gamma,h in [
 ('V226-1','1.126','.0556','.40','.426','.157'),('V226-2','1.126','.048','.40','.414','.157'),
 ('V226-3','1.115','.048','.40','.405','.157'),('V226-4','1.165','.0556','.40','.470','.157'),
 ('V226-5','1.165','.048','.40','.448','.157'),('V226-6','1.105','.0485','.26','.384','.149'),
 ('V226a','.926','.0556','.342','.295','.151')]:
    e,delta,m,gamma,h=map(q,[e,delta,m,gamma,h]);P=q('1.915')*(1-q('.97')*r*r+delta*e*r-q('.0185')*e*e)+q('.213')*(e*e+e*r)
    A=1-delta*e*e-q('.262')*m*e*r;H=q('3.2')*A*A-q('.1941')*e*e*P;c0=q('.262')*q('.106')/(1-delta)
    C=c0*(1/(q('12.8')*q('.185'))+q('.131')*m*e*r-q('.0185')*e*e)+q('.262')**2*(q('.175')*e*e+h*(q('.982')*e*e+e*r))
    signs(name,q('.1335')*gamma*H-(q('.185')*c0*H+C)*P,r,[0,'.33','1.04'],4)
for name,e,m,rho,gamma in [('V226b-1','.923','.273','.02576','.263'),('V226b-2','.917','.270','.02547','.260'),('V227-1','.926','.280','.02641','.253'),('V227-2','.912','.280','.02641','.248'),('V227-3','.900','.280','.02641','.244')]:
    e,m,rho,gamma=map(q,[e,m,rho,gamma]);new=name.startswith('V227')
    P=q('1.915')*(1-q('.975' if new else '.97')*r*r+q('.050')*e*r-q('.02425' if new else '.0235')*e*e)+(q('.201')*(q('.976')*e*e+e*r) if new else q('.213')*(e*e+e*r))
    A=1-q('.050')*e*e-q('.262')*m*e*r;H=q('3.2')*A*A-q('.1941')*e*e*P;c0=q('.262')*q('.10016' if new else '.102')/q('.95')
    C=c0*(-q('.185')*q('.033')*P*e*e+1/(q('12.8')*q('.185'))+rho*e*r-q('.03398' if new else '.0335')*e*e)+q('.262')**2*(q('.1697' if new else '.175')*e*e+q('.132' if new else '.14')*(q('.976')*e*e+e*r))
    signs(name,q('.1367' if new else '.1365')*gamma*H-(q('.185')*c0*H+C)*P,r,[0,'.24','1.04'],4)
for e,tt,gamma in [('.900','.684','.217'),('.912','.693','.221'),('.926','.693','.224')]:
    e,tt,gamma=map(q,[e,tt,gamma]);P=q('2.5')*(1-q('.9736')*r*r+q('.0527')*e*r-q('.0245')*e*e)+q('.201')*(q('.976')*e*e+e*r)
    W=Q(4,3)*(P*(1+q('.00952')*e*e*tt)/8+4*tt/9+q('.46')*q('.262')*q('.283')*e*r*tt)-(Q(1,3)+q('.01894')*e*e)*tt
    Z=s.Poly(s.expand(q('.262')*q('.100')/q('.9473')*W+q('.262')**2*(q('.170')*e*e+q('.133')*(q('.976')*e*e+e*r))*tt),r)
    aa,bb,cc=Z.nth(2),Z.nth(1),Z.nth(0);assert aa<0
    upper=(cc-bb*bb/(4*aa))/q('.1362');print('V228',float(e),float(upper),'margin',float(gamma-upper),flush=True);assert upper<gamma
print('All reconstructed high-band controls passed',flush=True)
