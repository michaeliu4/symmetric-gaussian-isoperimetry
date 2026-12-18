"""Optional exact-arithmetic replay of the seven scalar rows of Reflections R157.
Polynomial coefficients are in ascending order. No external package required.
"""
from fractions import Fraction as R
from math import comb

def add(*args):
    z = [R(0)]*max(map(len,args))
    for p in args:
        for i,c in enumerate(p): z[i] += c
    while len(z)>1 and z[-1]==0: z.pop()
    return z

def scale(x,p): return [R(x)*a for a in p]
def mul(*args):
    z = [R(1)]
    for p in args:
        q = [R(0)]*(len(z)+len(p)-1)
        for i,a in enumerate(z):
            for j,b in enumerate(p): q[i+j]+=a*b
        z=q
    return z
def exp(p,n): return mul(*([p]*n))
def derivative(p): return [R(i)*p[i] for i in range(1,len(p))]
def primitive(p): return [R(0)]+[R(a)/(i+1) for i,a in enumerate(p)]
def by_sq(p):
    for _ in range(2):
        q=[-p[0]]
        for a in p[1:-1]: q.append(q[-1]-a)
        assert q[-1]==p[-1]
        p=q
    return p

def minimum(p,l,r):
    n=len(p)-1
    if r is None:
        return min(sum(p[k]*comb(k,j)*l**(k-j) for k in range(j,n+1))
                   for j in range(n+1))
    z=[R(0)]*(n+1)
    for k,a in enumerate(p):
        for i in range(k+1):
            for j in range(n-k+1):
                z[i+j]+=a*comb(k,i)*comb(n-k,j)*l**(k-i)*r**i
    return min(z)
def row(name,p,ends,bounds):
    labels=[]
    for l,r,b in zip(ends,ends[1:],bounds):
        m=minimum(p,R(l),None if r is None else R(r))
        assert m>=R(b)>0,(name,l,r,m,b)
        labels.append(str(m))
    print(name, ', '.join(labels))

t=[0,1]
t2=[0,0,1]
p=[1,0,1]
mx=[1,0,-1]
z=R(1,10000)
g=scale(R(1,1000),[0,0,-748,833,1839,-3797,2042])
L0=add([3,-5],scale(2,derivative(g)[1:]))
L1=add(L0,*[scale(-g[k],[0]*(k-1)+[2*k*(2*k+1),-(8*k*k+14*k+3),(2*k+1)*(2*k+5)]) for k in range(2,7)])
row("L0",L0,[0,'.75','.8',1],['.008','.016','.018'])
row("L1",L1,[0,'.5','.75',1],['.007','.007','.089'])
row("-g/t^2-.1",add(scale(-1,g[2:]),[R('-.1')]),[0,'.5'],['.118'])

h=scale(R(1,1000),[1373,-65,-225])
f=scale(R(1,100),[43,11])
P=primitive(add(exp(derivative(h),2),exp(derivative(f),2)))
P[0]=1+sum(f)**2-sum(h)**2-sum(P)
H=add(exp(h,2),scale(-1,exp(f,2)),mul(t,P))
T=scale(-z,mul([1,1],exp([1,-1],2)))
DL=add([4],mul(mx,H),T)
QL=by_sq(add(mul(p,DL,DL),[-32]))
row("DL",DL,[0,1],[4])
row("QL",QL,[0,1],['.49'])
a=R(7,8)*sum(h)**2
DR=add(scale(4,t),mul(mx,[a,0,1-a]),mul(t,T))
Ds=add(DR,scale(-z,t))
Hs=add(exp(p,6),*[scale(g[k],mul(exp(t2,k),exp(p,6-k))) for k in range(2,7)])
QR=by_sq(add(mul(p,DR,DR),scale(-32,t2)))
Qs=add(mul(exp(p,13),Ds,Ds),scale(-32,mul(t2,Hs,Hs)))
row("D*",Ds,[1,3,None],['3.99','.026'])
row("QR",QR,[1,3,None],['8.57','.00068'])
row("Q*",Qs,[1,3,None],['13937','.00068'])
