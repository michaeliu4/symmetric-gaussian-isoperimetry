from pathlib import Path
import ast,json
p=Path(__file__).resolve().parent;base=p.parents[2];L=p/'logs';res={}
for n in ['B197','B199-low50']:
 rows=[]
 for line in (L/(n+'.out')).read_text().splitlines():
  if line.startswith('1 '):
   a,b,c=line.split(' ',2);v=ast.literal_eval(c);rows.append((float(b),v[0]))
 assert len(rows)==13 and all(v>0 for _,v in rows)
 res[n]={'radial_intervals':len(rows),'left_min':min(v for s,v in rows if s<1),'right_min':min(v for s,v in rows if s>=1)}
for n in ['B197-dual-corrected','B199-dual-corrected']:
 vals=[]
 for line in (L/(n+'.out')).read_text().splitlines():
  a,b,c,d=map(float,line.split());vals.extend([c,d])
 assert len(vals)==28 and min(vals)>0;res[n]={'signs':len(vals),'minimum':min(vals)}
for n in ['B190-tail','B197-uplift-40']:
 vals=[]
 for line in (L/(n+'.out')).read_text().splitlines():vals.extend(ast.literal_eval(line[line.index('['):]))
 assert all(v[0]>=0 and v[1]>0 for v in vals)
 res[n]={'tensor_boxes':len(vals),'t_ge2_minimum':min(v[1] for v in vals)}
for n in ['B193-shoulder-flint','B194-shoulder-flint']:
 lines=(L/(n+'.out')).read_text().splitlines();width={};sg=[]
 for line in lines:
  if line.startswith('('):key,val=line.rsplit(' ',1);width[ast.literal_eval(key)[:2]]=float(val)
  elif n.startswith('B193') and line[:1].isdigit():sg.append(ast.literal_eval(line[line.index('('):])[0])
  elif line.startswith('lowest'):sg.extend(v[0] for v in ast.literal_eval(line[line.index('['):]))
 assert len(width)==11 and min(sg)>0
 res[n]={'reported_spatial_minimum':min(sg),'low_angle_width_upper':max(width[0,-1]+width[16,1],width[16,-1]+width[4,1]),'four_node_width_upper':max(width[k,1]+width[k,-1] for k in range(1,5))}
carrier=[]
for line in (L/'B197-carrier.out').read_text().splitlines():carrier+=ast.literal_eval(line[line.index('['):])
assert len(carrier)==8 and min(carrier)>0;res['carrier']={'rows':8,'minimum':min(carrier)}
interfaces=json.loads((L/'interfaces.json').read_text());assert all(x['pass'] for x in interfaces);res['interfaces']={'exact_comparisons':len(interfaces),'all_pass':True}
for n in ['B197-uplift-24','B197-uplift-25']:
 assert (p/'original'/(n+'.py')).read_bytes()==(base/'replays/cap/large'/(n+'.py')).read_bytes()
res['inherited_uplift24_25']='Byte-identical scripts; full_cap independently passed both; outputs under replays/cap/large.'
(p/'FINAL-CHECKS.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
