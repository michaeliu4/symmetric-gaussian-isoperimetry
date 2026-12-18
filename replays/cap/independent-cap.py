"""Independent reconstruction from the displayed Rank R186--189 formulas.
All decisions use exact rationals. No import of the archived replay scripts.
The geometric inputs to these scalar inequalities are separate hypotheses.
"""
from fractions import Fraction as F
import json
from pathlib import Path

def f(x): return F(str(x))
def qmin(vals):
    a,p,m=vals
    c=(p+m)/2-a;b=(p-m)/2
    assert c>0 and 4*a*c>b*b
    return a-b*b/(4*c)

# Trace ceilings: (n+1)B <= 2+b²L, V_A <= (2y-1)(1-B)-b²(1-y)L.
for n,b,lo,hi,v0,v1 in [
(51,'.2591',0,'2.02','.142','.011'),
(51,'.267',0,'1.92','.091',0),
(50,'.2591',0,'2.02','.162','.0125'),
(50,'.267',0,'1.92','.097','.008'),
(49,'.2591',0,'2.02','.1841','.0136'),
(49,'.267',0,'1.92','.1174','.0097')]:
    b=f(b)
    for L in (f(lo),f(hi)):
        Y=(2/b**2+L)/(n+1)
        V=1-n*b*b*Y+(n-1)*b*b*Y*Y
        assert V<f(v0)+f(v1)*L
print('Six trace envelopes: endpoint positivity verified exactly; convexity fills each interval.')

# Inverse bootstrap: S.3 plus concavity. Format: label,P,c0,u,B,A,g,mu,h0,v0,v1,D0,D1,Llo,Lhi,Jceil.
boot=[
('186-15a','.262','2.198','.44','.042','.160','.40','.87',1,'.142','.011','.1025','.4335','.35','2.02','.25945'),
('186-15b','.262','2.198','.41','.040','.151','.45','.40','.80','.142','.011','.1002','.3580','.24','.35','.20353'),
('186-last-a','.278','2.198','.48','.042','.16','.40','.87',1,'.091',0,'.069','.47','.25','1.92','.29608'),
('186-last-b','.278','2.198','.40','.039','.15','.45','.39','.80','.094',0,'.066','.384','.17','.25','.21905'),
('188-15a','.262','2.198','.44','.042','.162','.415',1,'.735','.162','.0125','.117','.429','.40','2.02','.255702'),
('188-lasta','.281','2.198','.44','.0422','.157','.415',1,'.735','.097','.008','.070','.477','.30','1.92','.286797'),
('188-15b','.262','2.198','.405','.040','.154','.465','.410','.735','.162','.0125','.114','.355','.28','.40','.199228'),
('189-15a','.262','2.079','.44','.0428','.165','.410','.80','.735','.1841','.0136','.1285','.389','.40','2.02','.239205'),
('189-lasta','.283','2.079','.44','.0431','.161','.410','.80','.735','.1174','.0097','.082','.437','.40','1.92','.271002'),
('189-15b','.262','2.079','.40','.0407','.157','.460','.416','.735','.1841','.0136','.124','.3461','.30','.40','.200106'),
('189-lastb','.283','2.079','.405','.0407','.154','.460','.440','.735','.1174','.0097','.0794','.387','.24','.40','.227763'),
]
for name,*raw in boot:
    P,c0,u,B,A,g,mu,h0,v0,v1,D0,D1,Llo,Lhi,Jceil=map(f,raw)
    C=c0/(f('12.8')*u);H=P*h0/(f('12.8')*u)
    J=H+B+f('6.4')*u*P*P/(2-f('1.25')*P)+(H+P*mu+C*B)**2/(4*C*(1-B/2))
    assert J<Jceil,(name,float(J),float(Jceil))
    for L in (Llo,Lhi):
        D=D0+D1*L
        assert (1-C)*D>=u*(v0+v1*L)+J*L,name
        lhs=(1-P**4)*(1-P*A)*L-D
        assert lhs>0 and lhs**2>((1-P**4)*P*L)**2*D/g,name
    print(name,'S.3 ceiling and two inverse-comparison signs verified')

# Terminal comparisons: define polynomials literally from R186--189 mathematical text.
R186=[('.618 .039 .219 .923 .961 .373 .936 .25083 .254 .346 .102 .139 .094 .41 .38'),('.578 .039 .143 1.28 1.132 .400 .940 .2591 .262 .359 .101 .137 .095 .41 .38')]
R188=[('.631 .040 .242 .900 .949 .373 .936 .25083 .254 .333 .102 .139 .094 .41 .38'),('.590 .040 .165 1.29 1.136 .385 .950 .2591 .262 .347 .101 .137 .095 .40 .36'),('.557 .040 .099 1.33 1.154 .410 .940 .267 .281 .370 .098 .133 .096 .40 .36')]
R189=[('.643 .0405 .2661 .900 .949 .373 .936 .25083 .254 .321 .102 .168 .094 .43 .43'),('.602 .0405 .1875 1.29 1.136 .390 .949 .2591 .262 .335 .101 .167 .095 .41 .39'),('.566 .0405 .1191 1.28 1.132 .380 .952 .267 .283 .360 .098 .163 .097 .40 .37')]
allrows=[]
for version,rows in [(186,R186),(188,R188),(189,R189)]:
    for idx,row in enumerate(rows):
        Y,B,V,l,lam,mu,m,b,P,delta,fs,beta,rho,tau,t=map(F,row.split())
        def polys(r,u,nu):
            H=l+lam*r
            K=1-(1-B/2)*r*r+B*lam*r-(b*b*l/4 if version!=186 else 0)
            xi=f('.81' if version==186 else '.735')
            def AA(eta,t0,reverse=False):
                w=f(9 if reverse and version==189 else '3.2')
                cw=f('5.562' if reverse and version==189 else ('2.079' if version==189 else '2.198'))
                tw=f('3.2')*t0/w
                Z=cw*K+xi*P*H
                return tw*Z/2+eta*eta*P*P*l/(tw*(2-f('1.25')*P))+eta*P*mu*lam*r
            C=f('6.4')*tau*(1-B*l-AA(F(1),tau))
            if version==186:
                E=V/(1-B)*(C/(f('6.4')*t)+AA(F(1,2),t))
            else:
                E=4*V/(3*(1-B))*(C/(f('6.4')*t)+u*AA(F(1,4),t,True))-u*V*(1-B*l)/(3*(1-b*b/2))
            H0=u*V*H+Y*((B*C+u*P*P*(l+(lam+r)**2/2)*V)/(1+m)+u*P*P*l*V/f('1.98' if version==186 else '1.979'))
            D=delta*(1-P*P)*C-nu*u*V-(1-nu)*E
            if version==186: gap=fs*D+delta*b*(beta-rho*delta)*C-P*(f('.162')*l*V+f('.163')*H0)
            else:gap=fs*D+(delta*b*(beta-rho*delta)+f('.046')*b**3/4)*C-P*(f('.1618')*l*u*V+f('.1325')*H0)
            return C,D,gap
        minima=[]
        for u in ([F(1)] if version==186 else [F(0),F(1)]):
            for nu in [F(0),f('.26' if version==186 else '.275')]:
                vals=[polys(r,u,nu) for r in [F(0),F(1),F(-1)]]
                z=[qmin(v) for v in zip(*vals)]
                minima.append(z)
        result=[min(v[i] for v in minima) for i in range(3)]
        allrows.append({'version':version,'row':idx+1,'minima_exact':list(map(str,result)),'minima_decimal':list(map(float,result))})
        print(version,idx+1,*map(float,result))
Path(__file__).with_name('independent-cap.json').write_text(json.dumps(allrows,indent=2)+'\n')
print('All independently reconstructed terminal quadratics positive on all real r and all corners.')
