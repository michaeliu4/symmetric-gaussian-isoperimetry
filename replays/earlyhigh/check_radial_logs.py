"""Check every reported rational radial result against its consumer's ceilings.
Source scripts perform rational arithmetic before conversion to binary64 for printing.
For bounded entries, require >=10^-10 slack, far exceeding binary64 conversion error.
Thus we do not treat process exit 0 as verification of unasserted run() output.
"""
from pathlib import Path
import ast,re,json
P=Path(__file__).parent
m=ast.parse((P/'angular_exterior.py').read_text());rows=ast.literal_eval(next(n.value for n in m.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='rows' for t in n.targets)))
results=[]
for stem in ['R314','R315','R317','R319','R321','R323','R325','R327']:
 data=(P/'logs'/(stem+'.out')).read_text();res=[s for s in data.splitlines() if s.startswith('results for')];coh=[s for s in data.splitlines() if s.startswith('Bp,Bm,t,h')];defs=[r for r in rows if r[0].split('-')[0]==stem]
 assert len(res)==len(defs)==len(coh),(stem,len(res),len(defs),len(coh))
 for i,(s,c,row) in enumerate(zip(res,coh,defs)):
  vals=list(map(float,s.split('F,G,-g1,F0,f3,ell,d0')[1].split()));F,G,m,n,j,ell,d0=vals
  z=c.index('[');coherent=ast.literal_eval(c[z:]);assert len(coherent)==5
  dcap,Fcap,Gcap,ecap=map(float,[row[2],row[3],row[4],row[5]])
  checks={'F':Fcap-F,'G':Gcap-G,'ell':ecap-ell,'d0':d0-dcap,'coherent':min(coherent[2:])}
  assert all(x>1e-10 for x in checks.values()),(stem,i,checks)
  results.append({'name':stem,'row':i,'slacks':checks})
  print(stem,i,checks)
(P/'logs/radial-consumer-checks.json').write_text(json.dumps(results,indent=2))
