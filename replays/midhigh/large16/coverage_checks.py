from fractions import Fraction as Q
from pathlib import Path
from itertools import product
args={int(a[0]):a for a in [x.split() for x in Path('T201c.args').read_text().splitlines() if x.strip()]}
cuts=list(map(Q,['1','1.015','1.06','1.11','1.14']))
caps=list(map(Q,['.000466','.001351','.001121','.000421']))
generated=[]
for side,arm,piece,skew,hinge in product(range(2),range(1,7),range(4),range(2),range(2)):
 x0,x1=map(Q,['.2582','.3'] if not side else ['.3','.38'])
 e0,e1=Q(0),Q('.08');s0,s1=cuts[piece:piece+2];cap=caps[piece]
 if arm==1:e1=min(e1,cap/Q('.16'))
 if arm==2:x1=min(x1,Q('.2582')+cap/Q('.18'))
 if arm==3:x0=max(x0,Q('.38')-cap/Q('.017'))
 if arm==4:e0=max(e0,Q('.08')-cap/Q('.025'))
 if arm==5:s1=min(s1,Q('1.04356'))
 if arm==6:s0=max(s0,Q('1.04355'))
 if skew==0:e1=min(e1,Q('.118')*(Q('1.14')-s0)/Q('.14')+Q('1e-9'))
 else:e0=max(e0,Q('.118')*(Q('1.14')-s1)/Q('.14')-Q('1e-9'))
 if min(x1-x0,e1-e0,s1-s0)<=0:continue
 code=side*10000+arm*1000+piece*100+skew*10+hinge
 generated.append(code);a=args[code]
 upper=Q('.62') if not side else Q('.69');rl=Q('.11') if not side else Q('.105')
 required=[Q('.18') if hinge else Q(0),upper if hinge else Q('.18'),rl,upper,x0,x1,e0,e1,s0,s1]
 for i,(token,req) in enumerate(zip(a[1:11],required)):
  actual=Q(token)+Q('1e-12')*(1 if i%2 else -1)
  assert actual>=req if i%2 else actual<=req,(code,i,actual,req)
assert set(generated)==set(args) and len(generated)==104
print('T201c independently regenerated all104 nonempty chamber/branch boxes; outward decimal inputs contain exact rational restrictions.')
for lo,hi,cap in zip(cuts,cuts[1:],caps):
 meet=Q(1)+Q('.014')*Q('.14')/(Q('.031')+Q('.014'))
 vals=[min(Q('.031')*(z-1),Q('.014')*(Q('1.14')-z)) for z in [lo,hi,min(hi,max(lo,meet))]]
 assert max(vals)<cap
print('All four radial wedge ceilings verified; the two radial-arm cuts overlap the exact crossing.')
assert Q('1.04355')<meet<Q('1.04356')
# Actual simple distinct-slot lower margins, independent of matrix programs.
mu=Q('.04675');sigma=Q('.006');required=sigma+mu/3
checks={
 'R196':Q('.1208')-Q('.004084')-Q('.02451')-Q('.00834')-Q('.03512')*Q('1.079')-required,
 'R198':Q('.2079')-Q('.07630')/Q('1.14')**2-Q('.004084')-Q('.00834')-Q('1.225')*Q('.03512')-required,
 'R199/B201':Q('.2079')-Q('.077761')/Q('1.14')**2-Q('.100')*Q('1.225')-required,
 'B201 distinct high support':Q('.2079')-Q('.077761')/Q('1.14')**2-Q('.099')*Q('1.225')-required,
 'R200 short':Q('.05361')-Q('.002884')-Q('.00834')-Q('.03512')*Q('.444')-required,
 'R200 middle':Q('.0753')-Q('.002884')-Q('.00834')-Q('.03512')*Q('.6735')-required,
 'R200 lift':Q('.0914')-Q('.002884')-Q('.00834')-Q('.03512')*Q('.903')-Q('.004084')-required,
 'T202 pure':Q('.4489')+Q('.1225')*(1-Q('2.4')/8)-Q('.441')-Q('.035'),
 'B200 pure tail':Q('.735')**2-Q('.441')-Q('.035'),
}
for name,val in checks.items():assert val>0,(name,val);print(name,float(val))
for label,nu0,nu1 in [('T206 low',Q(0),Q('.74')),('T206 high',-Q('.366'),Q('1.35'))]:
 A=Q('.1039');bb=-Q('.024')-Q('.099')*nu1;cc=Q('.128')-Q('.077761')-Q('.00331')-Q('.099')*nu0-required
 margin=cc-bb*bb/(4*A);assert margin>0;print(label,'unrestricted quadratic minimum',float(margin))
print('ALL COVERAGE AND DISTINCT-SLOT CHECKS PASSED')

# Exhaustive integer sector labels in the inherited command tables.
def labels(name):
 lines=[v for v in Path(name+'.out').read_text().splitlines() if v.strip()]
 return {int(lines[i].split()[0]) for i in range(0,len(lines),2)}
expect={
 'R196':{1000*i+100*j+10*k+g for i,j,g in product(range(2),range(6),range(2)) for k in range(5 if j<2 else 4)},
 'R197':{100*j+10*k+g for j,g in product(range(6),range(2)) for k in range(5 if j<2 else 4)},
 'R198':{1000*i+100*j+10*k+g for i,j,k,g in product(range(3),range(9),range(4),range(2))},
 'R199':{1000*i+100*j+10*k+g for i,j,g in product(range(2),range(9),range(2)) for k in range(4 if i==0 else 5)},
 'R200':{10000*i+100*j+10*k+g for i,j,k,g in product(range(3),range(14),range(6),range(2))},
 'R201':{100*j+10*k+g for j,k,g in product(range(14),range(7),range(2))},
 'T206':{100*j+10*k+g for j,k,g in product(range(14),[0,1,4,5],range(2))},
}
for name,expected in expect.items():
 assert labels(name)==expected,(name,labels(name)^expected)
 print(name,'all',len(expected),'sector labels present')
for name,base,pow_num,pow_den,center in [
 ('R198 p.18',Q('1.75'),9,50,Q('1.1059789184343471')),
 ('R198 p-.70',Q('1.75'),-7,10,Q('.6758858679716275')),
 ('R198 1.015',Q('1.015'),91,50,Q('1.0274677445588032')),
 ('R198 1.18',Q('1.18'),91,50,Q('1.3515286403384088'))]:
 eps=Q('4e-16');lo=center*(1-eps);hi=center*(1+eps)
 assert lo**pow_den<base**pow_num<hi**pow_den
 print(name,'rational power bracket passed')
assert Q('.372')**31/(1-Q('.372'))<Q('1e-13')
assert Q('.14')**16<Q('3e-14')
print('Power-tail remainder ceilings passed')
