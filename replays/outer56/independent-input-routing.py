"""Check every contact row against the primary support/covariance tables, using rationals."""
from pathlib import Path
from fractions import Fraction as F
import ast,re
p=Path(__file__).resolve().parent;s=p.parent.parent/'src'
def data(name):
    tree=ast.parse((p/name).read_text())
    return ast.literal_eval(next(x.value for x in tree.body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='ROWS' for t in x.targets)))
def lines(name,length):
    result=[]
    for x in (s/name).read_text().splitlines():
        y=x.split()
        if len(y)==length and re.match(r'^    \d',x):
            try:result.append(list(map(F,y)))
            except ValueError:pass
    return result
r105=lines('R105-CHI5-SHIFTED-COVARIANCE-PRICES-AND-GAUGE-OPTIONS.md',12)
r113=lines('R111-113-CHI6-SUPPORT-AND-COVARIANCE-APERTURE.md',4)+[[F(x) for x in row] for row in [(29,'.3405','.02822','2.110'),(29,'.3500','.03086','2.083'),(29,'.3550','.03215','2.074'),(29,'.3600','.03335','2.069'),(29,'.3650','.03444','2.067')]]
r115=[]
for line in (s/'R114-115-CHI6-SHARP-SUPPORT-AND-HAZARD-PRICES.md').read_text().splitlines():
    vals=line.split()
    if re.match(r'^    \d+ ',line) and len(vals)==10:
        for i,z in enumerate(vals[1:]):
            if z!='-':r115.append((int(vals[0]),F(37+i,100),F(z)))
support5=lines('R103-104-CHI5-NECESSARY-APERTURE.md',17)
support6=lines('R111-113-CHI6-SUPPORT-AND-COVARIANCE-APERTURE.md',17)
names5=['S101-chi5-ranks-7-9-replay.py','G096-chi5-ranks-10-12-replay.py','G095-chi5-ranks-13-14-replay.py','G094-chi5-ranks-15-18-replay.py','G093-chi5-ranks-19-22-replay.py','G092-chi5-high-rank-replay.py']
names6=['S105-chi6-ranks-8-9-replay.py','S106-chi6-ranks-10-12-replay.py','G102-chi6-ranks-13-14-complementary-replay.py','V073-chi6-rank-13-middle-replay.py','G102-chi6-ranks-15-16-replay.py','G102-chi6-ranks-17-18-replay.py','G102-chi6-ranks-19-20-replay.py','G100-chi6-ranks-21-23-replay.py','G099-chi6-ranks-24-29-replay.py','G098-chi6-ranks-30-34-replay.py']
count=0
for phase,names in [(5,names5),(6,names6)]:
    for name in names:
        for row in data(name):
            n=int(row[0]);b0,b1,h=map(lambda x:F(str(x)),row[1:4]);count+=1
            hh=[x[1] for x in (support5 if phase==5 else support6) if x[0]>=b1]
            if phase==5 and n<=9:
                hh += [F(z) for l,r,z in [('.47','.48','1.905'),('.48','.49','1.88'),('.49','.502','1.87')] if F(l)<=b0 and b1<=F(r)]
            if phase==6 and n<=8:
                hh += [F(z) for l,r,z in [('.43','.44','2.004'),('.44','.45','1.96')] if F(l)<=b0 and b1<=F(r)]
            assert hh and max(hh)>=h,('support',name,n,b0,b1,h,max(hh,default=0))
            if len(row)==5:continue
            cap=F(str(row[5]))
            if name.startswith('G093'):
                if row[-1][-5]==0:continue
                candidates=sorted((x[1],x[2]) for x in r105 if x[0]==n and x[9]<=cap and x[2]>=b0 and x[1]<=b1)
                endpoint=b0
                for left,right in candidates:
                    if left<=endpoint:endpoint=max(endpoint,right)
                assert endpoint>=b1,('price',n,b0,b1,cap)
            elif phase==5:
                assert min(x[4] for x in r105 if x[0]==n and x[1]<=b0)<=cap,('C lower',name,n,b0,cap)
            else:
                cc=[x[3] for x in r113 if x[0]==n and x[1]<=b0]
                cc += [z for nn,b,z in r115 if nn==n and b>=b1]
                assert cc and min(cc)<=cap,('C mixed',name,n,b0,b1,cap)
print(count,'contact rows: exact support, lower-pressure C caps, upper-pressure hazard caps and merged A prices all routed correctly.')
