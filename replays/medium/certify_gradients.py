"""Exact continuous scalar opposition checks in R267/R269 after the geometric estimates."""
import sympy as s
from math import comb
h,x=s.symbols('h x');q=s.Rational

def bern(expr):
 p=s.Poly(s.expand(expr),x,domain=s.QQ);n=p.degree()
 return [sum(p.nth(j)*q(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def split(a):
 l=[a[0]];r=[a[-1]]
 while len(a)>1:a=[(u+v)/2 for u,v in zip(a,a[1:])];l.append(a[0]);r.append(a[-1])
 return l,r[::-1]
def cert(a,d=0):
 if min(a)>0:return min(a),d
 assert d<18
 l,r=split(a);lo,ld=cert(l,d+1);rr,rd=cert(r,d+1);return min(lo,rr),max(ld,rd)
def pos(name,p,low,high):
 num,den=s.fraction(s.cancel(p.subs(h,q(low)+(q(high)-q(low))*x)));assert min(bern(den))>0
 lo,dep=cert(bern(num));print(name,'num margin',float(lo),'depth',dep)
B=q('.22');g=q('.492');e=q('.0223');K=q('1.06');ss=q('1.013');rho=B+h
X=(g*B)**4+2*rho**3*h*e+(rho+q('.0005'))**2*e*q('.112')**2
Y=B*(rho+g*B)*(rho**2+(g*B)**2)
Z=K*K*ss*rho*rho*(1+2*q('.112')*rho*ss)*e*e+(rho+q('.0005'))**2*e*q('.211')*(q('.224')+q('.211')*q('.216'))
O=q('.116')+h;HH=q('.013')+q('.135')*h
A=q('.82')*(1-O)-Y/HH
BB=q('.40')*(1-O)-q('.019')-q('.0024')-q('.05')-q('.227')*q('.216')-Z/HH
C=q('.063')*(1-O)-HH-X/HH-q('.2645')*rho**4-q('.227')*(q('.112')+h)
pos('R267 weak A',A-q('.320'),'0','.05');pos('R267 weak B',BB-q('.195'),'0','.05');pos('R267 weak C',C-q('.00475')+q('.43')*h,'0','.05')
pos('R267 root chord',4*q('.32')*q('.195')*(q('.10')+q('3.42')*h)-(q('.157')+2*h)**2,'0','.05')
pos('R267 final quadratic',q('.00475')-q('.129')*h+2*h*h,'0','.05')
# large h: direct subtraction of R267.3 using its V0 bound and Young.
A=q('.82')-q('2.1')*B*(rho+g*B);BB=q('.40')-q('2.1')*q('.0022')-q('.227')*q('.216')
C=q('.063')-q('2.1')*((g*B)**2+q('.000019')+q('.00982')*h+q('.0669')*h*h)-(q('.222')+h)**2/q('2.1')-q('.227')*(q('.112')+h)
pos('R267 large A',A-q('.603'),'.05','.14');assert BB>q('.345')
pos('R267 large opposition',C+q('.741')*h,'.05','.14')
# R269 projected residual; new constants in same analytic expansion.
e=q('.01549');K=q('1.022');ss=q('1.013');rho=B+h
X=(g*B)**4+2*rho**3*h*e+(rho+q('.00011'))**2*e*q('.112')**2
Y=B*(rho+g*B)*(rho*rho+(g*B)**2)
Z=K*K*ss*rho*rho*(1+2*q('.112')*rho*ss)*e*e+(rho+q('.00011'))**2*e*q('.147')*(q('.224')+q('.147')*q('.068'))
O=q('.1123')+h;L=q('.112')+h;HH=q('.0122')+q('.20')*h
C=q('.052')-HH-X/HH-L*(q('.1571')+q('.018')*q('.105'))-q('.075')*rho*rho*q('.105')-O*(q('.73')*q('.052')+q('.0061'))
A=q('.60')-Y/HH-q('.018')*L-q('.438')*O
BB=q('.22')-Z/HH-L*(q('.111')+q('.018')*q('2.381'))-q('.148')*q('.171')-q('.075')*rho*rho*q('2.381')-q('.00145')-O*(q('.73')*q('.22')+q('.01465')/(q('.0878')+q('.42')*h))
pos('R269 C',C-q('.00461')+q('.34')*h,'0','.06');pos('R269 A',A-q('.192')-q('.17')*h,'0','.06');pos('R269 B',BB-q('.099'),'0','.06')
# The square-root opposition follows directly by squaring its required positive rhs.
rhs=q('.202')+q('1.18')*h-q('.57')*(q('.192')+q('.17')*h)
pos('R269 root chord',4*(q('.192')+q('.17')*h)*q('.099')*(q('.113')+q('3.35')*h)-rhs*rhs,'0','.06')
pos('R269 final quadratic',q('.00461')-q('.138')*h+q('1.18')*h*h,'0','.06')
print('R267/R269 continuous opposition passed on every h interval.')
# R260 (.18) continuous full-gradient opposition.
A=q('.52')-q('2.1')*q('.18')*(q('.2691')+h)-q('.02475')*(q('.091')+h)
BB=q('.20')-q('2.1')*q('.005')-q('.18')*q('.37')*q('1.16')-q('.02889')*(q('.091')+h)-q('.016')
C=q('.051')-q('2.1')*(q('.00797')+q('.01152')*h+q('.096')*h*h)-(q('.183')+h)**2/q('2.1')-q('.18')*q('.9375')*(q('.091')+h)-q('.0684')**2*(q('.091')+h)**2/q('.064')
ww=q('.54');P=(h+q('.0549'))*(1-q('.18')*ww)**2/(q('.18')*q('1.098'))-q('.505')*ww*ww
pos('R260 A',A,'0','.12');pos('R260 B',BB,'0','.12');pos('R260 P',P,'0','.12')
pos('R260 root chord',4*A*BB*P-(q('.111')+q('1.373')*h)**2,'0','.12')
pos('R260 final',C+A*(q('.926')*ww*h+q('.75')*ww*ww*h*h)+h*(q('.111')+q('1.373')*h),'0','.12')
print('R260 .18 full-gradient scalar opposition also passed.')
