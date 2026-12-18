# S98g (g.5) fixed coefficient signs and the auxiliary degree-seven sign.
# Standard Python; no optimization, interval grid, quadrature, or floating point.
from fractions import Fraction as F
from math import comb
def add(*args):
    out={}
    for P in args:
        for k,v in P.items(): out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v}
def scale(P,c): return {k:v*c for k,v in P.items()}
def mul(P,Q):
    return add(*[{(i+r,j+s):a*b for (i,j),a in P.items()} for (r,s),b in Q.items()])
def coeff(P,i,j): return P.get((i,j),0)
X={(0,0):1,(8,1):1,(0,1):-1}
U={(0,0):1,(1,1):-4,(0,1):4}
V={(2,0):1,(1,0):-2,(0,0):1}
W={(10,1):-1,(1,1):10,(0,1):-9}
for c,g in [(F(302,1000),15),(F(1,2),F(101,5))]:
    for a,A in enumerate([{(0,0):2},{(0,0):F(7,2),(0,1):-3}]):
        P=add(mul(A,U),mul(add(scale(X,g),{(0,0):1,(0,1):-1}),V),W)
        D=add(mul(X,mul(P,P)),scale(mul(A,A),-1))
        L={(i,j):sum((i+1-k)*coeff(D,k,j) for k in range(i+1)) for i in range(27) for j in range(6)}
        assert mul(L,V)==D
        for side in [0,1]:
            rows=[]
            for k in range(27):
                for m in range(6):
                    w=sum(v*c**j*comb((26-i) if side else i,k)*comb(5-j,m)
                          for (i,j),v in L.items() if v)
                    assert w>=0
                    if w: rows.append(w)
            print('c',c,'A',a,'chart',side,'positive',len(rows),'min positive',min(rows))
Z=[-3338,1324,12007,4690,-11993,-7176,3662,2500]
C=[sum(Z[i]*comb(i,j)*comb(7-i,k-j)*F(83,100)**(i-j)*F(127,100)**j
          for i in range(8) for j in range(min(i,k)+1)) for k in range(8)]
assert min(C)>0
print('degree-seven min',min(C))
