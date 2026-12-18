"""Independently derive V81/V82 retained-divisor caps, using new interval engine."""
from pathlib import Path
exec(Path('independent_mills.py').read_text().split('gaps=[]')[0])
extra=[(18,'.345','2.152'),(19,'.335','2.125'),(19,'.345','2.156'),(19,'.355','2.188'),(20,'.335','2.128'),(20,'.340','2.144'),(20,'.345','2.160')]
extra += [(21,b,c) for b,c in zip(['.325','.33','.335','.34','.345','.35','.36'],['2.101','2.117','2.132','2.148','2.163','2.179','2.211'])]
mins=[]
for n,b,c in extra:
    r,I,Q=moments(n,b)
    assert Q[0]>0 and recip[0]>I[1]
    upper=F(3)-F(n-1,1)/r**2 + F(recip[1]-I[0],Q[0])
    slack=F(c)-upper
    assert slack>0
    mins.append(slack)
    print(n,b,'upper',float(upper),'slack',float(slack))
print('14 independent retained-divisor bounds passed; minimum slack',float(min(mins)))

# Match the preflight's repeated R130 table against the actual fresh replay.
import re
text=Path('V82B-chi8-22-to-25-input-preflight.py').read_text()
table=re.search(r'for row in """(.*?)""".splitlines',text,re.S).group(1)
fresh={tuple(map(int,v[:2])):int(v[3]) for line in Path('pressure-cap-current.out').read_text().splitlines() if len(v:=line.split())==7}
for line in table.splitlines():
    n,b,c=map(int,line.split());assert fresh[n,b]==c,(n,b,c,fresh[n,b])
print('V82B preflight R130 repeated table matches fresh replay:',len(table.splitlines()),'entries')

# Ensure each repeated lower-pressure cap in all preflights comes from the
# exact R123a table whose quartics were freshly replayed.
import ast
src=Path('RANK-R121-123-CHI8-PROSPECTIVE-APERTURE.md').read_text().split('### R123a.',1)[1]
original=set()
for line in src.splitlines():
    parts=line.split()
    if len(parts)==4:
        try: original.add(tuple(F(x) for x in parts))
        except ValueError: pass
count=0
for path in Path('.').glob('*preflight.py'):
    for node in ast.walk(ast.parse(path.read_text())):
        if isinstance(node,ast.Constant) and isinstance(node.value,str):
            for line in node.value.splitlines():
                parts=line.split()
                if len(parts)!=4: continue
                try: row=tuple(F(x) for x in parts)
                except ValueError: continue
                if 14<=row[0]<=47 and 0<row[1]<1 and 0<row[2]<1 and 2<row[3]<3:
                    assert row in original,(str(path),row)
                    count+=1
print('Repeated R123a lower-pressure rows matched:',count)
