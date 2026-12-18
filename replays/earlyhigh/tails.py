from fractions import Fraction as Q
from math import comb,factorial
from feedback import I,pos,records,P
import json
# label, K, m+, p, A*, Delta. t0=2.1^2 in every application.
rows=[['R312initial9',10,'1.60','.341','2.22','.00150'],['R312initial10',11,'1.60','.3229','2.22','.00150'],['R3139',10,'1.46','.341','2.10','.00029'],['R31310',11,'1.47','.3229','2.10','.00012'],['R316initial9',10,'1.64','.341','2.22','.00235'],['R316initial10',11,'1.64','.3229','2.22','.00235'],['R316final9',10,'1.47','.341','2.10','.00033'],['R316final10',11,'1.47','.3229','2.10','.00012'],['R318initial9',10,'1.61','.341','2.32','.0030'],['R318initial10',10,'1.68','.3229','2.32','.0030'],['R318final9',10,'1.50','.341','2.10','.00049'],['R318final10',10,'1.47','.3229','2.10','.00029'],['R320initial9',9,'1.65','.341','2.32','.005'],['R320initial10',10,'1.73','.3229','2.32','.005'],['R320final9',9,'1.485','.341','2.10','.001'],['R320final10',10,'1.430','.3229','2.10','.00017'],['R3229',9,'1.485','.341','2.10','.001'],['R32210',9,'1.430','.3229','2.10','.00045'],['R3249',8,'1.485','.341','2.10','.00252'],['R32410',9,'1.430','.3229','2.10','.00045'],['R3269',8,'1.485','.341','2.10','.00252'],['R32610',8,'1.430','.3229','2.10','.00118']]
for name,K,m,p,A,Delta in rows:
 m,p,A,Delta=map(Q,[m,p,A,Delta]);eps=m/(2*K-10*p*p);lm=Q('.975')/(2*eps);c=K/lm;t=Q('4.41');x=lm*(t-A)
 assert c<A<t and x>0
 expup=1/sum(x**i/factorial(i) for i in range(51))
 cs=[(t/A)**K*expup/(eps*t*(A-c))*sum(Q(comb(K-1,i)*factorial(j+i),1)/(t**i*lm**(j+i+1)) for i in range(K)) for j in [1,2]]
 bound=((t+eps)*cs[0]+cs[1])/(2*Q('2.1'))
 pos(name,Delta-bound);print(name,'c1,c2,Delta',float(cs[0]),float(cs[1]),float(bound),flush=True)
(P/'logs/tails.json').write_text(json.dumps(records,indent=2));assert all(r['pass'] for r in records)
