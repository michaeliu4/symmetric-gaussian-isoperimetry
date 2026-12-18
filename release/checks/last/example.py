"""Diagnostic high-precision quadrature, independent of the sign proofs.
At s=.943, twenty equal nonzero curvature slots, d=27. The seven zero
slots are an allowed limit in the local estimates. Use a chosen example
pressure and minimize the two m squares under the applicable upper cap.
This is neither the original unspecified test nor a contact witness.
"""
from mpmath import mp as m
m.dps=48
v=m.mpf
s,b=v('.943'),v('.252')
l,u=v('.25'),1/m.sqrt(15)
x=1/m.sqrt(20)
def tube(t,k):
    if t<=-1/k:return 0
    return m.exp(-b*t-t*t/2+(m.log1p(k*t)-k*t)*20)
def node(i):
    S=(m.sqrt((b*i)**2+4)-b*i)/2
    R=1/(S*i)
    d=round(1/i**2)
    density=lambda t:m.exp(-b*t-t*t/2+d*(m.log1p(t/R)-t/R)) if t>-R else 0
    vals=[m.quad(density,[t1,t2]) for t1,t2 in [(-R,0),(0,m.inf)]]
    return vals,S,density,R
(left,L,_,_),(right,U,_,_)=node(l),node(u)
wminus,wplus=m.lu_solve([left,right],[1,1])
def tilde(i,a):
    _,S,density,R=node(i)
    deriv=lambda t:t*t*density(t)/(1+t/R) if t>-R else 0
    d=4*S*(wminus*m.quad(deriv,[-R,0])+wplus*m.quad(deriv,[0,m.inf]))/(2*S+b*i)
    h=v('1.28')-v('.155')*S-v('.235')*S*S
    f=v('.27')+v('.22')*S
    B=a*b
    e=v('.27')+v('.22')*m.sqrt(1-B)
    D=h*h/S**2+S**2*(v('.128')-v('.024')*S+v('.1039')*S*S)-1+(2*S*(e*e-f*f)-v('.44')*B*e+v('.44')*b*i*S*f)/(2*S+b*i)
    return (d-1-D)/S**2
k=s*x
Y=wminus*m.quad(lambda t:tube(t,k),[-1/k,0])+wplus*m.quad(lambda t:tube(t,k),[0,m.inf])
print('b',b,'s',s,'x',x,'Y',Y,'C',(wplus+wminus)/2,'gamma',wplus-wminus)
def score(a):
    B=b*a
    z=a/x
    assert z>=v('.93') and 27*a*a<v('1.291')-v('.95')*(a/b-v('.84')) and v('.79')<=a/b<=v('.87')
    q=s*s
    p=s*z+B
    delta=q-1+b*s*x
    Dl,Du=tilde(l,a),tilde(u,a)
    Df=Du+v('.08')*(u-x)
    f=v('.27')+v('.22')*s
    e=v('.27')+v('.22')*m.sqrt(1-B)
    h=v('1.28')-v('.155')*s-v('.235')*q
    P=s*(v('.128')-v('.024')*s+v('.1039')*q+Df)
    W=v('1.06')*(-v('.155')-v('.468')*s)+v('.040')
    G=(s-v('.77'))/v('.196')
    U=1/(s*(1-b*s*l))
    T=(Dl-Du-v('.08')*(u-l))*s*G/(2*(U*h+W))
    h+=T
    P+=2*W*T-U*T*T
    mean=min(v('.511'),(2*p*f+B*e)/(2*p*p+B))
    scalar=4*(1-Y)-delta*(h*h/(1-b*s*x)+s*P)+(q-1)*(f*f-e*e)+2*B*e*(f-e)+2*(f-mean*p)**2+B*(mean-e)**2
    Sx=(m.sqrt((b*x)**2+4)-b*x)/2
    W1=q*(x-l)**2/(28-v(1)/15/v('.00288')/(1+s))
    no_credit=scalar-v('.003')*(1+s)*(s-Sx)**2-W1
    slack=no_credit+2*(v('.2401')-e*e)*(p-1)**2
    print('a',a,'z',z,'lift',T,'m',mean,'W1',W1,'without Delta_f',no_credit,'with Delta_f',slack)
for a in ['.208','.210','.212','.214','.216']:
    score(v(a))
