from fractions import Fraction as f
from math import isqrt,comb,factorial
from functools import reduce
def out(x): return float(x)
def rt(x,up):
    d=10**10
    return f(isqrt(int(x*d*d))+int(up),d)
def D(m,q,Q,K,up):
    v,U=[rt(z+K,not up) for z in (q,Q)]
    return sum((2*(i+1) if i<m else m)*U**(m-i)*v**i for i in range(m+1))/(2*U**(m+2)*v**m*(U+v)**2)
def H(i,up):
    return (i-1)*H(i-2,up) if i>=2 else (1 if i else f(1253314137315+up,10**12))
a,b,h,X=f('.291'),f('.33492'),f('1.50'),f('1.014')
B=a*h**3/6+a*a*h**4/12
E=sum(B**i/factorial(i) for i in range(10))+2*B**10/factorial(10)
K=1+a*(h+2*b/3)+a*a*h*h/3
Q=f('.9002')
def bound(s,j):
    y=f(0)
    for i in range(7):
        for r in range(1+2*j):
            k=i+r
            c=(-[f('.255'),b][j])**i/factorial(i)*comb(2*j,r)*(f('.2925')/3)**r
            y+=c*H(k,int(c>0))*D(k+1,s*s,Q,[1,K][j],c>0)
    return y*[1,E][j]
def mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]+=x*y
    return r
def add(*v):
    out=[0]*max(map(len,v))
    for a in v:
        for i,x in enumerate(a):out[i]+=x
    return out
def power(a,i):return reduce(mul,[a]*i,[1])
def lerp(u,v,j):
    h0,h1=bound(u,j),bound(v,j)
    c=(h1-h0)/(v*v-u*u)
    return [h0-c*u*u,0,c]
S=list(map(f,'0 .2 .35 .45 .55 .65 .8 .95 1.014 1.075 1.15 1.20 1.24 1.28 1.32 1.36 1.4 1.5 1.65 1.80 2.20 2.50 3'.split()))
print(out(E),out(K))
g=f(0)
for u,v in zip(S,S[1:]):
    L=lerp(u,v,1)
    if v<=X:L=add(mul(L,[0,1/X]),mul(lerp(u,v,0),[1,-1/X]))
    P=mul([f('.951'),1],L)
    Pw=add(*(mul([c],power([u,v-u],i)) for i,c in enumerate(P)))
    n=len(Pw)-1
    m=max(sum(Pw[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1))
    R=rt(1+v*v,True)
    z=f('.34098')*f('2.128')/R
    J=(9-v*v)/9/R**7*f('.9399')*sum((-z)**i/factorial(i) for i in range(6))/(1+f("1.703")*f(".2925")/R)**2
    S=(u-f(".951"))**2*(u+f(".951"))*(1+f("1.703")*u)/(u*u*(u-a)**2) if u>=1 else 0
    k=J+(f(".113")-m)*S
    print(out(u),out(m),out(J),out(k)); assert m<f('.113') and k>f('.016')
    
    g=max(g,m)
print('max',out(g))

slo=f('.9488')
def pol(v,w):
    s=[v,w-v]
    T=add([slo],mul([-1],s))
    A=mul([f('.46')*f('1.45')],mul(s,add([1],mul([-f('.42')/f('.34098')],s))))
    Q=mul([4],add([f('1.8')],mul([-1],s)))
    P=add(mul([f('.031')],mul(Q,mul(mul(T,T),add([slo],s)))),mul([-1],mul(mul(s,s),mul(A,add(mul([f('.0815')],Q),A)))))
    n=len(P)-1
    control=min(sum(P[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1))
    print('low price',out(v),out(control))
    
for v,w in zip('0 .50 .65 .705'.split(),'.50 .65 .705 .812'.split()):pol(f(v),f(w))

from fractions import Fraction as f
from math import isqrt,comb,factorial
from functools import reduce
def out(x): return float(x)
def rt(x,up):
    d=10**10
    return f(isqrt(int(x*d*d))+int(up),d)
def D(m,q,Q,K,up):
    v,U=[rt(z+K,not up) for z in (q,Q)]
    return sum((2*(i+1) if i<m else m)*U**(m-i)*v**i for i in range(m+1))/(2*U**(m+2)*v**m*(U+v)**2)
def H(i,up):
    return (i-1)*H(i-2,up) if i>=2 else (1 if i else f(1253314137315+up,10**12))
a,b,h,X=f('.280'),f('.31766'),f('1.50'),f('1.014')
B=a*h**3/6+a*a*h**4/12
E=sum(B**i/factorial(i) for i in range(10))+2*B**10/factorial(10)
K=1+a*(h+2*b/3)+a*a*h*h/3
Q=f('.9092')
def bound(s,j):
    y=f(0)
    for i in range(7):
        for r in range(1+2*j):
            k=i+r
            c=(-[f('.245'),b][j])**i/factorial(i)*comb(2*j,r)*(f('.281')/3)**r
            y+=c*H(k,int(c>0))*D(k+1,s*s,Q,[1,K][j],c>0)
    return y*[1,E][j]
def mul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]+=x*y
    return r
def add(*v):
    out=[0]*max(map(len,v))
    for a in v:
        for i,x in enumerate(a):out[i]+=x
    return out
def power(a,i):return reduce(mul,[a]*i,[1])
def lerp(u,v,j):
    h0,h1=bound(u,j),bound(v,j)
    c=(h1-h0)/(v*v-u*u)
    return [h0-c*u*u,0,c]
S=list(map(f,'0 .2 .35 .45 .55 .65 .8 .95 1.014 1.075 1.15 1.20 1.24 1.28 1.32 1.36 1.4 1.5 1.65 1.80 2.20 2.50 3'.split()))
print(out(E),out(K))
g=f(0)
for u,v in zip(S,S[1:]):
    L=lerp(u,v,1)
    if v<=X:L=add(mul(L,[0,1/X]),mul(lerp(u,v,0),[1,-1/X]))
    P=mul([f('.955'),1],L)
    Pw=add(*(mul([c],power([u,v-u],i)) for i,c in enumerate(P)))
    n=len(Pw)-1
    m=max(sum(Pw[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1))
    R=rt(1+v*v,True)
    z=f('.32285')*f('2.128')/R
    J=(9-v*v)/9/R**7*f('.9399')*sum((-z)**i/factorial(i) for i in range(6))/(1+f("1.703")*f(".281")/R)**2
    S=(u-f(".955"))**2*(u+f(".955"))*(1+f("1.703")*u)/(u*u*(u-a)**2) if u>=1 else 0
    k=J+(f(".113")-m)*S
    print(out(u),out(m),out(J),out(k)); assert m<f('.113') and k>f('.016')
    
    g=max(g,m)
print('max',out(g))

slo=f('.9535')
def pol(v,w):
    s=[v,w-v]
    T=add([slo],mul([-1],s))
    A=mul([f('.46')*f('1.45')],mul(s,add([1],mul([-f('.42')/f('.32285')],s))))
    Q=mul([4],add([f('1.8')],mul([-1],s)))
    P=add(mul([f('.031')],mul(Q,mul(mul(T,T),add([slo],s)))),mul([-1],mul(mul(s,s),mul(A,add(mul([f('.0815')],Q),A)))))
    n=len(P)-1
    control=min(sum(P[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1))
    print('low price',out(v),out(control))
    
for v,w in zip('0 .50 .65 .705'.split(),'.50 .65 .705 .812'.split()):pol(f(v),f(w))
