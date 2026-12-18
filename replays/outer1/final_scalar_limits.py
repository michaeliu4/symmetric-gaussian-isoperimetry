from pathlib import Path
exec(Path('anchors.py').read_text().split('for r,sgn')[0])
def yes(a,b,name,gt=False):
 a,b=I(a),I(b);assert a.lo>b.hi if gt else a.hi<b.lo,(name,a,b)
 print(name,a,flush=True)
# All numerical U brackets and perimeter caps entering old support proofs.
for n,m0,m1,B,ul,uh,Pcap in [(3,'.95','1','2.536','1.873',None,'.495'),(3,'.932','.95','2.5552','1.8237','1.967','.508'),(3,'.913','.932','2.5763','1.7719','1.956','.523'),(3,'.896','.913','2.5947','1.7265','1.943',None),(4,'.884',None,'2.4019','2.208',None,'.491'),(4,'.870','.884','2.4099','2.166','2.23','.500'),(4,'.848','.870','2.433','2.091','2.221',None),(4,'.860','.870','2.4192','2.1329','2.221','.508')]:
 yes((n+2)*I(m0)/I(B),ul,'U lower '+str((n,m0)),True)
 if uh:yes(pressure_r(n,m1),uh,'U upper '+str((n,m1)))
 if Pcap:
  r=sqr(n);_,rho=chi(n,r);yes(r*rho/I(ul),Pcap,'P cap '+str((n,m0)))
# Every pressure-gap monotonicity interval, by separated chi CDFs.
for n,lo,hi in [(3,'.95','.975'),(3,'.975','1'),(3,'.932','.95'),(3,'.913','.932'),(3,'.896','.913'),(4,'.884','.895'),(4,'.870','.884'),(4,'.860','.870'),(4,'.848','.870')]:
 fl,_=chi(n,pressure_r(n,lo));fh,_=chi(2,pressure_r(2,hi));yes(fl-fh,0,'positive pressure-gap derivative '+str((n,lo,hi)),True)
# Slab seed and S054 endpoint distinctions.
def hazard1(r):f,rho=chi(1,r);return rho/(1-f)
f1,_=chi(1,'1.15');f3,_=chi(3,2)
yes(hazard1('1.15'),A(3,1),'S053 seed hazard');yes(f3,f1,'S053 critical sphere has smaller mass')
f1,_=chi(1,'1.08');f4,_=chi(4,sqr(5));yes(hazard1('1.08'),5*sqr(5)/7,'S054 seed hazard');yes(f1,'.719','S054 mass lower',True);yes(f4,'.713','S054 critical sphere upper')
yes(A(3,'.913'),5*sqr(5)/7,'S054 active rank4 cutoff')
# Strict pressure cap/hazard floor endpoints and crude poles.
r=I('1.804492794994589507840');yes(r-2/r,'.696','G073 B floor',True)
for n,y,L in [(3,'.236','4.2'),(3,'.2122','4.4'),(3,'.1909','4.6'),(4,'.2365','4.6'),(4,'.1899','5.2')]:yes(sqr((n+1)/I(y)),L,'crude pole '+str((n,y)))
yes(I('.696')/(3-2*I('.696')**2/9),'.24','G072 initial r0',True)
yes(I('1.812')**2/I('7.4')**2,'.06','G072 normal cap')
yes((I('.707')*I('.06')+sqr((I('.707')*I('.06'))**2+4*I('.06')*I('.94')))/2,'.260','G072 T upper')
yes(I('.24')**2/(1+I('.707')*I('.24')),'.049','G072 M lower',True)
yes(2*I('.696')/(3-(I('1.625')-I('.707'))**2/2),'.53','G072 reinforced r0',True)
print('FINAL SCALAR LIMITS PASS',flush=True)
