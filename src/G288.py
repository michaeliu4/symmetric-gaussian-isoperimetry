from sympy import Rational as r, symbols, binomial, Poly
s=symbols("s")
def row(xs):return [r(x) for x in xs.split()]
def bern(p,cuts):
    a=Poly(p,s)
    xs=[]
    for u,v in zip(cuts,cuts[1:]):
        A=Poly(a.as_expr().subs(s,u+(v-u)*s),s); d=A.degree()
        z=min(sum(A.nth(j)*binomial(k,j)/binomial(d,j) for j in range(k+1)) for k in range(d+1))
        xs.append(float(z))
        assert z>0
    print(a.degree(),xs)



for v in [".29215 .296 .33492 .932 .388 .950 .474 .2886",".2807 .284 .31766 .9405 .359 .955 .476 .2773"]:
 a0,a1,l,m,nu,T,ex,v0=row(v)
 c=1-a0*(s+l)
 M=(s-m)*(nu*m*m+(s+m)*(s-a0-r('.33')))
 delta=(a1+r('.33')+v0*T)**2/(4*v0)-a0*m**3/(1-a0*l)
 print('like, opp',float(T*delta+delta**2/(4*r('.88'))),float((nu*T*T+(r('1.7')+T)*(r('1.7')-a0-r('.33')))/(4*m)))
 A=r('.46')*r('1.31')*s*(1-r('.42')*s/r('.341'))
 H=(s-r('.948'))**2*(s+r('.948'))
 bern(4*(r('1.8')-s)*(r('.036')*H-s*s*A*r('.1'))-s*s*A*A,row('0 .50 .65 .705 .813'))
 D=M-2*(r('.88')*T*(s-(1-c)*T)+ex*c)
 print('derivatives',[float(Poly(D.subs(s,s+r('1.70')),s).nth(i)) for i in range(4)])
 Q=r('.88')*(s-(1-c)*T)**2+ex*c*c-c*M
 H=(s-T)**2*(s+T)
 J=r('.53')*s*s*(s-r('1.8'))-r('.036')*H
 bern(Q,row('1.70 2.15 2.5 3.25'))
 bern(Q-J/r('7.63'),row('1.70 2 2.175 2.25 2.5 3.25'))
