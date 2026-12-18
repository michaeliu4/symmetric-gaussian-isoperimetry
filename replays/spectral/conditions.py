from fractions import Fraction as Q
from pathlib import Path
import json

def qmin(c0,c1,c2,lo,hi):
    x=[lo,hi]
    if c2>0 and lo < -c1/(2*c2) < hi: x.append(-c1/(2*c2))
    return min(c0+c1*t+c2*t*t for t in x)
rows=[('T222-32',32,32,'.588','.588','.25','.282','.0291','.415'),('T222-35',35,35,'.565','.565','.25','.320','.0331','.415'),('T222a',27,27,'.580','.580','.25','.341','.03531','.415'),('T222b',34,34,'.565','.565','.25','.341','.03531','.415')]
rows += [('T222c-'+str(D),D,D,s,s,'.25','.2714','.0279','.415') for D,s in [(21,'.654'),(20,'.660'),(18,'.671'),(16,'.682')]]
rows += [('T222d',15,15,'.690','.690','.27842','.28194','.02902','.415'),('T222e',9,21,'.724','.652','.27842','.3074','.03172','.415'),('T222f',21,24,'.648','.630','.27842','.282','.02902','.415'),('T222g',21,24,'.648','.630','.27842','.3074','.03172','.415'),('T222h',15,15,'.69325','.69325','.28985','.29381','.03028','.417'),('T212',15,47,'1.686','1.50175','.25','.27','.0278','.415')]
rows += [('S99o0-'+str(D),D,D,s,s,'.3176','.341','.03531','.415') for D,s in [(20,'.650'),(19,'.660'),(16,'.678'),(14,'.684')]]
# T212 table uses lambda rather than sigma; correct explicitly.
rows=[tuple(list(r[:3])+['.68575','.50175']+list(r[5:])) if r[0]=='T212' else r for r in rows]
output=[]
for name,lo,hi,sigmax,sigmin,b0,b1,j,Hbase in rows:
    lo,hi=Q(lo),Q(hi);sm,sn,b0,b1,j,Hbase=map(Q,(sigmax,sigmin,b0,b1,j,Hbase))
    amin=Q('.56')-Q('.00065')*hi;amax=Q('.56')-Q('.00065')*lo
    Hmax=Hbase-Q('.0025')*lo;Hmin=Hbase-Q('.0025')*hi
    alpha_max=Q('.154')-Q('.002')*lo;alpha_min=Q('.154')-Q('.002')*hi
    signs={'j_margin':j-b1/(10-b1),'drift_margin':484-(b1*b1+4*(1+sm))*(hi+22),'rho_minus_1':Q('.024')-Q('.0002')*hi,'a_minus_half':amin-Q(1,2),'H':Hmin,'alpha':alpha_min,'one_minus_alpha_minus_a':1-alpha_max-amax,'half_minus_b1H':Q(1,2)-b1*Hmax,'sigma':sn,'m':1-sm,'C':qmin(Q('.068'),-Q('.0024'),Q('.00004'),lo-30,hi-30),'B':qmin(Q('.00048'),-Q('.0000174'),Q('.00000035'),lo-30,hi-30),'eps':qmin(Q('.00033'),-Q('.000014'),Q('.0000004'),lo-30,hi-30)}
    assert min(signs.values())>0,(name,signs)
    output.append({'name':name,'D_range':[int(lo),int(hi)],'signs':{k:str(v) for k,v in signs.items()}})
print(json.dumps(output,indent=2))
