"""Independent rational checks for the crossing lemma and the strict-radii input.

Uses only Python's standard library. Run with assertions enabled.
All signs use rational comparisons. Decimal output is supplementary.
"""
from fractions import Fraction as F
from math import factorial, isqrt, prod

# Ascending exact polynomial coefficients.
def poly(a):
    return a if isinstance(a,tuple) else (F(a),)
def add(*X):
    X = [poly(p) for p in X]
    return tuple(sum(x[i] for x in X if i<len(x)) for i in range(max(map(len,X))))
def times(*X):
    p=(1,)
    for q in X:
        q=poly(q)
        p=tuple(sum(p[i]*q[t-i] for i in range(len(p)) if 0<=t-i<len(q)) for t in range(len(p)+len(q)-1))
    return p
def printp(name,p):
    print(name,' '.join(map(str,p)))
    print([float(x) for x in p])

# The subsolution residual times (3-g)^3, evaluated at g=2h/5.
q=(F(1),-F(1,7),-F('.18'))
qph=(0,-F(1,7),-F('.36'))
c=F(8,135)
g=(0,F(2,5)); ig=(0,-F(2,5))
v=add(3,ig); u=add(2,ig)
diff=add(times(4,u,add(1,ig)), times(-c, add(times(u,qph,v), times(5,v,q),times(4,g,(0,1),q)), v,v))
printp('subsolution',diff)

# Lower polynomial for (beta - 1/3)/s with L raised to 1/3.
h0=times(c,(1,-F(4,21),-F('.64')))
h1=times(c,(1,-F(8,21),-F('1.92')))
beta=add(times((1,-F(1,3)),h0),times(2,h1),-F(1,9))
printp('beta',beta)
printp('Binet',(F(4*2**4*factorial(5),30240),))
assert diff[:2] == (0,0)
assert beta[:2] == (F(1,15), -F(8,105)) and beta[3] > 0
assert F(4*2**4*factorial(5),30240) == F(16,63)

# Worst endpoints of the inequalities after monotone estimates.
z=F(1,9)
def margin(name,v):
    print(name,v,float(v))
    assert v>0
margin('subsolution',min(add(diff,(0,0,-F('1.22'),F('.78'),-F('.327'),F('.058')))[2:]))
margin('coefficient collapse',F('.327')-2*F('.058')-F('.21'))
margin('quadratic disc',4*F('1.22')*F('.21')-F('.78')**2)
margin('L upper', F(2,15)-F(16,63)*z*z-F('.13'))
margin('beta 2', beta[2]+F('.262'))
margin('beta 1', F('.11')-F(8,105)-F('.262')*z)
margin('beta 0', F(1,15)-F('.11')*z-F('.05'))
margin('beta upper',F('.068')-3*c+(F(1,3)-F(2,15)*z**2)/3)
margin('T lower', (1-z/6)/3-F('.327'))
margin('T upper', F('.343')-F(1,3)-F('.068')*z)
margin('D_w lower', F('.02')-F(1,90)-F('.02')*z/6)
margin('D_w upper',F('.083')-F('.068')-F(2,15)*z)
assert 1/F('.46')-1-z > 0
margin('Delta lower',(1/F('.46')-1-z)**2-(1+z))
margin('Delta upper',F('.372')-F('.2')-F('.343')/2)
margin('D lower',1-z/6-F('.372')*z*z*(1+F('.768')*z)-F('.97'))
margin('Z upper',F('.384')-F('.372')/F('.97'))
margin('Z_w+beta',F('.30')-F('.372')*(F('.083')+F('1.7')*F('.372'))/F('.97')**2)
margin('Z_w',F('.35')-F(1,3)-F('.068')*z-F('.30')*z**3)
margin('-D_wt lower',1-F('.384')**2*z**3-2*F('.384')*z**2-2*(F(1,3)+F('.068')*z+F('.30')*z**3)-F('.305'))
margin('-D_wt upper',F(1,4)-F(7,30)-F('.05')*z-F('.60')*z**2)
margin('t_0<t_1',F('.327')+F('.2')*2-1/(2-z))
margin('t_0>T(u)',F('.97')/2-F('.343'))
margin('t_0 sign',F(2,15)-(F(1,3)+z/4)*(1/(2-z)-F('.327')/2))
margin('t_1 sign',F('.305')*(F('.2')+F('.327')*F('.46')/2)-F('.083'))
margin('tau',F('.327')**2-F('.184')**2*F(22,7))
margin('bk upper',F('.413')-F('.4')/F('.97'))
margin('radical for pressure gap', 1-2*F('.48')-F('.48')**2*z)
margin('gap const',2*F('.17')-F(1,3)); margin('gap linear',F('.17')*F('1.48')-F(1,4))

# Independent check of the radius cutoffs for ranks two through nine.
def atan(x,j): return sum((-1)**i*F(1,(2*i+1)*x**(2*i+1)) for i in range(j+1))
def pi_range(i): return 16*atan(5,i)-4*atan(239,i+1)
g=F('.79788456080286535587989211986876')
h=g+F(1,10**32)
assert g*g*pi_range(26)<2<h*h*pi_range(25)
def eval_chi(i,x):
    norm=prod(range(i-2,0,-2))
    a,b=(g/norm,h/norm) if i%2 else (F(1,norm),)*2
    d=x**(i-1)
    r=d
    s=d*x/i
    for j in range(1,81):
        d*=(-x*x)/(2*j)
        r+=d
        s+=d*x/(i+2*j)
    assert r>d and s>d*x/(i+160)
    return (a*(s-d*x/(i+160)),b*s),(a*(r-d),b*r)
for i,ref in enumerate((65,36,22,15,10,8,6,5),2):
    y=F(isqrt((i+1)*10**14)-1,10**7)
    (m,_),(d,_)=eval_chi(i,y)
    l,r=F(1,2),F(5)
    for j in range(28):
        z=(l+r)/2
        if eval_chi(i-1,z)[0][1]<m:
            l=z
        else:r=z
    (_,ml),(_,dl)=eval_chi(i-1,l)
    lb=10**4*(d-dl)
    print(i, f'scaled gap > {lb.numerator*10**6//lb.denominator / 10**6:.6f} (required {ref})')
    assert ml<m and l*l>i-2 and y*y<i+1 and lb>ref
