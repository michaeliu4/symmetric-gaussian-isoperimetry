# G185 independent exact interval reimplementation from G182-183 formulas.
from math import isqrt
from fractions import Fraction
import builtins
N=2**152
class J:
    def __init__(self,x,y): self.l,self.u=x,y; assert x<=y
    def __add__(self,t): t=R(t); return J(self.l+t.l,self.u+t.u)
    __radd__=__add__
    def __neg__(self): return J(-self.u,-self.l)
    def __sub__(self,t):return self+(-R(t))
    def __rsub__(self,t):return R(t)-self
    def __mul__(self,t):
        t=R(t)
        a=[x*y for x in [self.l,self.u] for y in [t.l,t.u]]
        return J(builtins.min(a)//N,-(-builtins.max(a)//N))
    __rmul__=__mul__
    def inv(self):
        assert self.l>0
        return J(N*N//self.u,-(-N*N//self.l))
    def __truediv__(self,t):return self*R(t).inv()
    def __rtruediv__(self,t):return R(t)*self.inv()
    def __pow__(self,t): assert t==2; return self*self
    def __gt__(self,t):return self.l>R(t).u
    def __lt__(self,t):return self.u<R(t).l
    def __repr__(self):return str((self.l*10**12)//N)
def R(x):
    if isinstance(x,J): return x
    t=Fraction(str(x))*N
    return J(t.numerator//t.denominator,-(-t.numerator//t.denominator))
def q(t):
    t=R(t);assert t.l>=0
    return J(isqrt(N*t.l),isqrt(N*t.u)+1)
def min(*args):
    if len(args)==1: args=tuple(args[0])
    return J(builtins.min(x.l for x in args),builtins.min(x.u for x in args))
def max(*args):
    if len(args)==1: args=tuple(args[0])
    return J(builtins.max(x.l for x in args),builtins.max(x.u for x in args))
def p(x):return max(R(0),x)
def seg(*cuts):return list(zip(map(R,cuts),map(R,cuts[1:])))
def test(ta,tb,l0,l,row,e,k,u,b0,b,y,Y,ra,rb):
    phi,guard,K,A,H=map(R,{8:[.06,.035,1.662,.803,5.67],14:[.1,.04,1.574,.566,4.05]}[row])
    Y=min(Y,1-ta/R(2.05),R(1.187)-ta,1-R(.118)*b0*b0-l0*ta/R(1.733))
    if Y < y: return
    rhoa=R(.4738)-R(.067)*tb
    rhob=R(.4738)-R(.067)*ta
    av=l+rb*q(l/R(.96))
    v0=tb*(l/2+rb**2/R(1.92)+rb*q(l/R(.96)))
    Q=1-b*b*(Y+l*tb)
    m=q(Q-b*b*v0)
    Nx=tb*(R(4)/3*(1-ra*ra)+R(.2)*av)/R(1.75)
    rc=max(ra,R(.627)*q(l/R(.96))/R(5.222))
    n=tb*(R(2.611)*(1-rc**2)+R(.627)*(l+rc*q(l/R(.96))))/R(1.75)
    Y2=Nx+((tb+Y-b0**2*Y*(Y+2*l0*ta)+b*q(Nx*v0/Q))/(2*q(Q)-1))**2
    mu=b*q(min(Y2,R(2.07)))
    z=min(R(.238),(mu+q(mu**2+4*b*q(R(.62)*tb)))**2/4)
    rr=z/q(R(.854))
    n1=tb*(R(2.374)*(1-ra**2)+R(.20)*av)/R(1.75)
    A1=R(1.12)*Q/(Q-z)
    H1=b*b*v0*(1+1/R(.12))/(Q-z)
    c1=b*(q(z)+R(.485)*b)
    d1=1-H1-(A1-H1)*c1
    e1=b*b*n1+(A1-H1)*((R(.485)*b)**2-R(.485)*c1)
    assert d1>R(.3) and e1<0 and A1>H1
    R1=(A1-H1)*c1/d1
    R0=R1+e1/(rhob*d1)
    if 1+R1<l0: return
    cmin=b0*q(rhoa*l0*ta)
    cmax=b**2*q((1+R1)*rhob*tb)/(1-b**2*Y)
    delta=e*b*Y
    vv=u*u
    Uc=rhob*(R0+(R1-R0)*vv)
    Uc1=rhob*(R1-R0)
    U0=Uc-2*e*b0*y*cmin+delta**2
    E0=rhob+Uc-2*e*b0*y*cmin+e**2*Y*(1-b0**2*Y)
    CA=rhob+e**2*Y*(1-R(1.949)*b0**2*Y)
    beta=q(Q)*q(z*b*(q(z)-R(.485)*b))/(m*(m-rr))
    C=Y*(1-R(1.949)*b0**2*Y)/rhoa
    amp=guard-k*b*q(tb*l*(1+C*e**2))
    assert amp>0 and q(z)>R(.97)*b and U0-vv*Uc1>0 and C>R(.96)
    cp=1/K+A*b**2*(Y+l*tb)/K**2+R(.30)*b**2*(tb*av+Y*(1-m))
    xi=(R(.2)+mu)/2
    bs=max(b0,min(b,xi/(R(1.949)*y)))
    slope=(1-xi*bs)*q(rhoa/(1-R(1.949)*bs**2*y))
    vm=max(R(0),(l0-1-R0)/(R1-R0))
    assert vm<1
    amin=R(10); dm=R(10)
    for T in [ta,tb]:
        ht=T*av+Y*(1-m); W=K-(K+A)*b0**2*(y+l0*ta)+H*b**2*ht
        D=W/R(.485)
        X=R(7.54)+R(2.575)/(6*phi)+mu/(8*e*k*b0*q(l0*T))
        g=q(1-vv); a=delta*m+rr*g; d=m-rr
        w=1-vv+(a/d)**2
        dw=-1-a*rr/(g*d**2)
        J=q(Q)/m*(b*q(n*T*w/tb)+R(.485)*b*q(U0)/d)+cmax*b*q(v0)*T/(m*tb)
        Jp=q(Q)/(2*m)*(b*q(n*T/tb)*dw/q(w)+R(.485)*b*Uc1/(d*q(U0)))
        Hx=R(2.2)*b**2*ht
        den=D-X*beta**2
        dm=min(dm,den)
        f=D*X/den
        assert D>R(1.5)
        f0=D*E0-R(1.5)*(E0-CA)+f*J**2+Hx*(g+delta)**2-p(e*(1-b*b*Y)-cmax)**2/cp+R(2.575)*e**2*b*b*l*T/phi+R(7.54)*cmax**2
        f1=(D-R(1.5))*Uc1+2*f*J*Jp-Hx*(g+delta)/g
        for ll in (l0,l):
            rj=max(ra,R(.264)*q(ll)/R(1.826))
            j=(R(2.074)+R(.258)*ll+R(.264)*q(ll)*rj-R(.913)*rj**2)/(R(2.575)*ll)
            S=2*k*(slope-delta*mu**2*b*v0/(4*m*m*q(l0*ta))+e*(1-b**2*Y*l)*q(T/ll))-R(.2401)-phi*j
            for v in (vm,R(1)):
                amin=min(amin,S-k*k*(f0+f1*(v-vv)))
    return amin,amp,dm

wits=[
[(.7,.26,0),(.65,.29,0),(.625,.29,0),(.7,.27,.6)],
[(.775,.27,0),(.7,.27,0),(.725,.26,0),(.75,.25,.6)],
[(.775,.26,0),(.7,.26,0),(.725,.25,0),(.75,.24,.6)],
[(.85,.24,0),(.775,.24,0),(.75,.24,0),(.775,.23,.50)]]
for i,(ta,tb) in enumerate(seg(.2,.25,.275,.3,.318)):
 for j,(l0,l) in enumerate(seg(.45,.95,1.06,1.12,1.174)):
    row=8 if i+j==0 else 14
    vals=[]
    for ba,b in seg(.15,.183,.195,.2):
        for ya,yb in seg(.5,.72,.77,.81,.84,.87,.90,1):
            for ra,rb in seg(0,.35,.6,1):
                ans=test(ta,tb,l0,l,row,*map(R,wits[i][j]),ba,b,ya,yb,ra,rb)
                if ans: vals.append(ans)
    print(4*i+j+1,len(vals),*[min(z) for z in zip(*vals)])