"""Float proposals are untrusted; exact split-tree replay is the certificate.
Usage: python partition_replay.py V207 [start-index] [stop-index]
Every initial box and every midpoint is reconstructed exactly. A proposed
parameter choice must occur in the original run()'s exact allowed-choice list.
Any failed exact leaf is re-proved using the original exact recursive run().
"""
import ast,sys,pathlib,math,json,gzip,time
from functools import lru_cache
from fractions import Fraction
root=pathlib.Path(__file__).resolve().parent
name=sys.argv[1];first=int(sys.argv[2]) if len(sys.argv)>2 else 0;stop=int(sys.argv[3]) if len(sys.argv)>3 else 10000
original=ast.parse((root/(name+'.py')).read_text())
exact=ast.parse((root/(name+'-exact.py')).read_text())
run=next(n for n in original.body if isinstance(n,ast.FunctionDef) and n.name=='run')
prefix=[]
for n in run.body:
 if isinstance(n,ast.For) and isinstance(n.iter,ast.Name) and n.iter.id=='params':break
 prefix.append(n)
else:raise AssertionError('original run() has no parameter loop')
choice=ast.FunctionDef(name='choices',args=run.args,body=prefix+[ast.Return(ast.Name('params',ast.Load()))],decorator_list=[])
ast.fix_missing_locations(choice)
choicecode=compile(ast.Module(body=[choice],type_ignores=[]),'exact-original-choices','exec')
exactns={}
defs=[n for n in exact.body if isinstance(n,(ast.Import,ast.ImportFrom,ast.FunctionDef))]
exec(compile(ast.Module(body=defs,type_ignores=[]),'original-exact-definitions','exec'),exactns)
exec(choicecode,exactns)
# q() in the exact namespace uses the audited Fraction->fmpq factory.
@lru_cache(None)
def fq(x):return float(x)
floatns={'q':fq,'sqrup':math.sqrt,'R':lambda a,b=1:float(a)/float(b)}
check=next(n for n in original.body if isinstance(n,ast.FunctionDef) and n.name=='check')
exec(compile(ast.Module(body=[check],type_ignores=[]),'untrusted-float-check','exec'),floatns)
exec(choicecode,floatns)
# Reuse only the original source's literal base rows and pressure bands.
rowsnode=next(n for n in original.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='rows' for t in n.targets))
exec(compile(ast.Module(body=[rowsnode],type_ignores=[]),'base-rows','exec'),exactns)
outer=next(n for n in original.body if isinstance(n,ast.For) and isinstance(n.iter,ast.Name) and n.iter.id=='rows')
bandnode=next(n for n in outer.body if isinstance(n,ast.For))
bands=eval(compile(ast.Expression(bandnode.iter),'base-bands','eval'),exactns)
threshold=Fraction('0.00001')
proposals=verified=fallbacks=0

def propose(args,depth=0):
 global proposals
 proposals+=1
 a,b,p,t,m,B,U,V,J=args
 for param in floatns['choices'](*args,depth):
  try:A,H=floatns['check'](a,b,p,t,m,B,*param)
  except (ValueError,ZeroDivisionError,OverflowError):continue
  if A>float(threshold) and H>float(threshold):return [list(map(str,param))]
 assert depth<31,('float proposal needs extra depth',args)
 dim=0 if b-a>2*(t-p) else 1
 if dim==0:
  z=(a+b)/2;left=(a,z,p,t);right=(z,b,p,t)
 else:
  z=(p+t)/2;left=(a,b,p,z);right=(a,b,z,t)
 return [dim,propose((*left,m,B,U,V,J),depth+1),propose((*right,m,B,U,V,J),depth+1)]

def verify(tree,args,depth=0):
 global verified,fallbacks
 a,b,p,t,m,B,U,V,J=args;q=exactns['q']
 if len(tree)==1:
  param=tuple(q(v) for v in tree[0]);allowed=exactns['choices'](*args,depth)
  if param in [tuple(v) for v in allowed]:
   A,H=exactns['check'](a,b,p,t,m,B,*param)
   if A>q('0.00001') and H>q('0.00001'):
    verified+=1;return 1,depth,A,H
  fallbacks+=1
  result=exactns['run'](*args,depth)
  verified+=result[0]
  return result
 assert len(tree)==3 and tree[0] in [0,1]
 if tree[0]==0:
  z=(a+b)/2;left=(a,z,p,t);right=(z,b,p,t)
 else:
  z=(p+t)/2;left=(a,b,p,z);right=(a,b,z,t)
 lhs=verify(tree[1],(*left,m,B,U,V,J),depth+1);rhs=verify(tree[2],(*right,m,B,U,V,J),depth+1)
 return lhs[0]+rhs[0],max(lhs[1],rhs[1]),min(lhs[2],rhs[2]),min(lhs[3],rhs[3])

folder=root/(name+'-partitions');folder.mkdir(exist_ok=True)
index=0
for row in exactns['rows']:
 a,b,p,t,U,V,J=row
 for m,B in bands:
  if not first<=index<stop:index+=1;continue
  original_args=[a,b,p,t,m,B,U,V,J]
  exactargs=tuple(exactns['q'](v) for v in original_args)
  path=folder/f'{index:03}.json.gz'
  if path.exists():
   with gzip.open(path,'rt') as f:obj=json.load(f)
   assert obj['source']==name and obj['index']==index
   assert obj['base']==list(map(str,original_args))
   tree=obj['tree']
  else:
   tree=propose(tuple(float(v) for v in original_args))
   with gzip.open(path,'wt') as f:json.dump({'source':name,'index':index,'base':list(map(str,original_args)),'tree':tree},f,separators=(',',':'))
  old=fallbacks;result=verify(tree,exactargs)
  n,dep,A,H=result
  print(p,m,n,dep,float(A),float(H),flush=True)
  with (folder/'verified.jsonl').open('a') as f: f.write(json.dumps({'index':index,'leaves':n,'depth':dep,'minimum_A_exact':str(A),'minimum_H_exact':str(H),'fallbacks':fallbacks-old})+'\n')
  index+=1
print(json.dumps({'source':name,'range':[first,min(stop,index)],'exact_verified_leaves':verified,'fallback_leaves_reproved':fallbacks,'proposal_visits':proposals}),file=sys.stderr,flush=True)
