"""Compile only the non-certifying floating proposal screen. Exact check stays Python/fmpq."""
import ast,itertools,subprocess,sys
from pathlib import Path
names=['V219','V222a','V222b','V225a','V225b']
def emit(n,env={}):
 if isinstance(n,ast.Constant):
  if isinstance(n.value,bool):return str(int(n.value))
  return repr(float(n.value))
 if isinstance(n,ast.Name):return emit(env[n.id],env) if n.id in env else n.id
 if isinstance(n,ast.UnaryOp):return '('+('-' if isinstance(n.op,ast.USub) else '+' if isinstance(n.op,ast.UAdd) else '!')+emit(n.operand,env)+')'
 if isinstance(n,ast.BinOp):
  a,b=emit(n.left,env),emit(n.right,env)
  if isinstance(n.op,ast.Pow):return 'pow('+a+','+b+')'
  return '('+a+{ast.Add:'+',ast.Sub:'-',ast.Mult:'*',ast.Div:'/'}[type(n.op)]+b+')'
 if isinstance(n,ast.BoolOp):return '('+('&&' if isinstance(n.op,ast.And) else '||').join(emit(x,env) for x in n.values)+')'
 if isinstance(n,ast.Compare):
  xs=[n.left]+n.comparators;ops={ast.Lt:'<',ast.LtE:'<=',ast.Gt:'>',ast.GtE:'>=',ast.Eq:'==',ast.NotEq:'!='}
  return '('+'&&'.join('('+emit(xs[i],env)+ops[type(o)]+emit(xs[i+1],env)+')' for i,o in enumerate(n.ops))+')'
 if isinstance(n,ast.IfExp):return '('+emit(n.test,env)+'?'+emit(n.body,env)+':'+emit(n.orelse,env)+')'
 if isinstance(n,ast.Call):
  name=n.func.id
  if name=='q':return emit(n.args[0],env)
  if name in ['sqrup','abs']:return ('sqrt' if name=='sqrup' else 'fabs')+'('+emit(n.args[0],env)+')'
  if name in ['min','max']:
   if len(n.args)==1 and isinstance(n.args[0],ast.GeneratorExp):
    gen=n.args[0]; vals=[]
    def expand(i,e,conds):
     if i==len(gen.generators):
      v=emit(gen.elt,e)
      if conds:v='('+'&&'.join(conds)+'?'+v+':'+('INFINITY' if name=='min' else '-INFINITY')+')'
      vals.append(v);return
     g=gen.generators[i]
     for item in g.iter.elts:
      ee=dict(e)
      if isinstance(g.target,ast.Tuple):ee.update({a.id:b for a,b in zip(g.target.elts,item.elts)})
      else:ee[g.target.id]=item
      expand(i+1,ee,conds+[emit(c,ee) for c in g.ifs])
    expand(0,dict(env),[])
   else:vals=[emit(x,env) for x in n.args]
   out=vals[0]
   for v in vals[1:]:out=('fmin' if name=='min' else 'fmax')+'('+out+','+v+')'
   return out
 raise TypeError(ast.dump(n))
def stmt(n):
 if isinstance(n,ast.Assign):return ''.join(t.id+'='+emit(n.value)+';' for t in n.targets)
 if isinstance(n,ast.AugAssign):return n.target.id+{ast.Add:'+=',ast.Sub:'-=',ast.Mult:'*='}[type(n.op)]+emit(n.value)+';'
 if isinstance(n,ast.If):return 'if('+emit(n.test)+'){'+''.join(stmt(x) for x in n.body)+'}'+('else{'+''.join(stmt(x) for x in n.orelse)+'}' if n.orelse else '')
 if isinstance(n,ast.Return):return 'return (Pair){'+','.join(emit(x) for x in n.value.elts)+'};'
 if isinstance(n,ast.Expr) and isinstance(n.value,ast.Constant):return ''
 raise TypeError(ast.dump(n))
C=['#include <math.h>\ntypedef struct {double a,h;} Pair;']; info={}
for name in names:
 tree=ast.parse(Path(name+'.py').read_text());fn=next(x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name=='check')
 args=[x.arg for x in fn.args.args if x.arg not in ['q','sqrup']];info[name]=len(args)
 assigned={x.id for n in ast.walk(fn) if isinstance(n,(ast.Assign,ast.AugAssign)) for t in (n.targets if isinstance(n,ast.Assign) else [n.target]) for x in ast.walk(t) if isinstance(x,ast.Name)}-set(args)
 C.append('Pair screen_'+name+'('+','.join('double '+x for x in args)+'){double '+','.join(sorted(assigned))+';'+''.join(stmt(x) for x in fn.body)+'}')
Path('proposal_screen.c').write_text('\n'.join(C))
subprocess.run(['cc','-O2','-fPIC','-shared','proposal_screen.c','-lm','-o','proposal_screen_native.so'],check=True)
Path('proposal_screen.py').write_text('import ctypes\nfrom pathlib import Path\nclass Pair(ctypes.Structure):\n _fields_=[("a",ctypes.c_double),("h",ctypes.c_double)]\nlib=ctypes.CDLL(str(Path(__file__).with_name("proposal_screen_native.so").resolve()))\nCOUNTS='+repr(info)+'\ndef get(name):\n f=getattr(lib,"screen_"+name);n=COUNTS[name];f.argtypes=[ctypes.c_double]*n;f.restype=Pair\n def screen(*args):\n  v=f(*(tuple(args)+(0.,)*(n-len(args))));return v.a,v.h\n return screen\n')
print('Compiled proposal-only screen; exact acceptance unchanged',info)
