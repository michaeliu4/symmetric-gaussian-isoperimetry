"""Exact rational repair of V238's missing CF^-1 C term, all k11--13 users.
Data are read as AST string literals only; no original replay is executed.
All proof inequalities use Fraction, including the R229 trace allowance.
"""
from fractions import Fraction as Q
from pathlib import Path
import ast, hashlib, json
BASE=Path(__file__).resolve().parents[2]
A229='a0 a1 m nu g ep ev Cang hc ell z be j p c A s u al t rho ga0 th q xi0 tau eta'.split()
A230='a0 a1 m nu g ep ev sg T D dlo ell ga1 ga2 z be j p c A s u al t rho ga0 th q xi0 tau eta'.split()
A23X='tie a0 a1 m nu g ep ev sg T D dlo ell dm cut ga1 ga2 z be j p c A s u al t rho ga0 th q xi0 tau eta'.split()
def rows(path):
 tree=ast.parse(path.read_text())
 for node in tree.body:
  if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='data' for t in node.targets):
   return ast.literal_eval(node.value)
 for node in tree.body:
  if isinstance(node,ast.For) and isinstance(node.iter,ast.List):return ast.literal_eval(node.iter)
 raise AssertionError('No literal data rows')
provenance={};results=[]
for name in ['R229','R230','R232','R233']:
 path=BASE/'src'/f'{name}.py';provenance[name]=hashlib.sha256(path.read_bytes()).hexdigest()
 fields=A229 if name=='R229' else A230 if name=='R230' else A23X
 for idx,row in enumerate(rows(path)):
  vals=list(map(Q,row.split()));assert len(vals)==len(fields),(name,len(vals),len(fields));v=dict(zip(fields,vals))
  if name in ['R229','R230']:
   tie=13;l=Q('.27842');U=Q('.28194')
  else:
   tie=int(v['tie']);l,U=map(Q,('.28985 .29381' if tie==12 else '.30281 .30731').split())
  if name=='R229':om4=Q('19.92');trace=Q('.00004');sg=Q('.682')
  elif name=='R230':om4=Q('23.92');trace=Q(0);v['Cang']=Q('3.26');sg=v['sg']
  elif name=='R232':om4=Q('23.76');trace=Q(0);v['Cang']=Q('3.26');sg=v['sg']
  else:om4=Q('19.72');trace=Q(0);v['Cang']=Q('2.5682')+Q('.27')*v['nu'];sg=v['sg']
  a0,a1,c,A,z,be,al,t,q,j,tau=[v[k] for k in ['a0','a1','c','A','z','be','al','t','q','j','tau']]
  assert 0<a0<a1 and 0<l<U and all(x>0 for x in [c,A,t,q,j,sg,tau])
  C0=2*z*(1+t)+2*al+2*t*be+al*al
  assert C0==2*t*(z+be)+(al+1)**2+2*z-1
  assert C0>2*t*(z+be)>0
  # All rectangle parameters have k>0 even after discarding the trace addition.
  numerator_floor=c/(2*a1*U)-A*tau*tau;assert numerator_floor>0
  K=1+c-v['Cang']/(om4*A);assert K>0
  # Here B u_tr=trace/(om4 A a b), max at (a0,l).
  delta=2*trace/(om4*A*a0*l)
  loss_ceiling=(c+delta)*q/(4*(z+be))
  slack=K-loss_ceiling
  assert slack>Q('1.70')
  # Hence net coefficient 2sigma K/b-2k zeta j > 2sigma*slack/U.
  coefficient_floor=2*sg*slack/U;assert coefficient_floor>Q('7.00')
  # Stronger direct interval majorant retains the negative A B tau^2 term,
  # and the denominator factor j(j+B)/(j(j+B)+2a^2)<=1.
  direct_loss=(c/2+trace/(om4*A*a0*l)-A*a0*l*tau*tau)*t*q/C0
  assert direct_loss<loss_ceiling
  relative=delta/c
  result={'source':name,'row':idx+1,'tie':tie,'K':str(K),'loss_ceiling':str(loss_ceiling),'slack_lower':str(slack),'coefficient_lower':str(coefficient_floor),'trace_relative_ceiling':str(relative),'direct_loss_ceiling':str(direct_loss)}
  results.append(result)
  print(f'{name} row {idx+1} k={tie}: K={float(K):.12f}, normalized loss<{float(loss_ceiling):.12f}, slack>{float(slack):.12f}, coefficient>{float(coefficient_floor):.12f}, trace_relative<{float(relative):.12g}')
print('MIN normalized slack',float(min(Q(r['slack_lower']) for r in results)))
print('MIN actual coefficient',float(min(Q(r['coefficient_lower']) for r in results)))
assert len(results)==15
print('ALL 15 CLOSED PARAMETER RECTANGLES PASS EXACTLY')
(BASE/'replays/V238-middle/results.json').write_text(json.dumps({'source_sha256':provenance,'rows':results},indent=2)+'\n')
