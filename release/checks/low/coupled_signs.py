"""Independent FLINT arithmetic for archived bivariate terminal expressions.

Only the primary row equations and their literal inputs are reused. No
archived code is executed. Parse a small arithmetic subset, check every
nonconstant denominator before cancellation, then convert monomials to
Bernstein coefficients by two linear maps over Q. Auxiliary one-variable,
moment and geometric inequalities are separate. Requires python-flint.
"""
from pathlib import Path
from fractions import Fraction
from math import comb
from functools import cache
import ast, operator, sys
from flint import fmpq as Q, fmpq_mpoly_ctx as C, fmpq_mat as M
if not __debug__:raise RuntimeError("Assertions required")
folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[3]
ctx=C.get(('X','Y')); x,y=ctx.gens()
def q(v):
    if isinstance(v,Q):return v
    f=Fraction(str(v))
    return Q(f.numerator,f.denominator)
@cache
def change(n):
    return M([[Q(comb(i,j),comb(n,j)) if j<=i else 0 for j in range(n+1)] for i in range(n+1)])
def controls(P):
    m,n=map(int,P.degrees())
    assert m>=0 and n>=0
    z=P.to_dict()
    table=M([[z.get((i,j),0) for j in range(n+1)] for i in range(m+1)])
    return (change(m)*table*change(n).transpose()).entries()
checked=0
def nowhere_zero(P):
    global checked
    assert P
    if P.is_constant(): return
    v=controls(P)
    assert min(v)>0 or max(v)<0
    checked+=1
one=x**0
def poly(v):return v if isinstance(v,type(x)) else one*v
class Pair:
    def __init__(self,n,d=one):
        n=poly(n);d=poly(d)
        assert d
        if d.is_constant():
            self.n,self.d=n/d,one
        else:
            h=n.gcd(d)
            self.n,self.d=n/h,d/h
            if self.d.is_constant():self.n,self.d=self.n/self.d,one
    def __neg__(self):return Pair(-self.n,self.d)
    def __add__(self,b):
        b=pair(b);return Pair(self.n*b.d+self.d*b.n,self.d*b.d)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        b=pair(b);return Pair(self.n*b.n,self.d*b.d)
    __rmul__=__mul__
    def __truediv__(self,b):
        b=pair(b);nowhere_zero(b.n)
        return Pair(self.n*b.d,self.d*b.n)
    def __rtruediv__(self,b):return pair(b)/self
    def __pow__(self,b):
        assert int(b)==b and b>=0
        return Pair(self.n**int(b),self.d**int(b))
def pair(v):return v if isinstance(v,Pair) else Pair(v)
def sign(v):
    v=pair(v)
    u,d=v.n,v.d
    if d.to_dict().get((0,0),0)<0:u,d=-u,-d
    assert min(controls(d))>0
    z=min(controls(u))/d.to_dict()[0,0]
    assert z>0
    return z
ops={ast.Add:operator.add,ast.Sub:operator.sub,ast.Mult:operator.mul,ast.Div:operator.truediv,ast.Pow:operator.pow,ast.Eq:operator.eq,ast.LtE:operator.le,ast.Mod:operator.mod,ast.In:lambda a,b:a in b}
def val(v,env):
    def get(x):return val(x,env)
    if isinstance(v,ast.Name):return env[v.id]
    if isinstance(v,ast.Constant):return q(v.value) if isinstance(v.value,float) else v.value
    if isinstance(v,ast.IfExp):return get(v.body if get(v.test) else v.orelse)
    if isinstance(v,ast.UnaryOp) and isinstance(v.op,ast.USub):return -get(v.operand)
    if isinstance(v,ast.BinOp):
        a,b=get(v.left),get(v.right)
        if isinstance(v.op,ast.Div) and isinstance(a,int) and isinstance(b,int):return Q(a,b)
        return ops[type(v.op)](a,b)
    if isinstance(v,(ast.List,ast.Tuple)):return [get(i) for i in v.elts]
    if isinstance(v,ast.Subscript):return get(v.value)[get(v.slice)]
    if isinstance(v,ast.Slice):return slice(*(get(i) if i else None for i in [v.lower,v.upper,v.step]))
    if isinstance(v,ast.Compare) and len(v.ops)==1:return ops[type(v.ops[0])](get(v.left),get(v.comparators[0]))
    if isinstance(v,ast.Call):
        name=v.func.id
        if name=='map':
            assert v.args[0].id=='rat'
            return list(map(q,get(v.args[1])))
        args=[get(z) for z in v.args]
        if name=='row':return list(map(q,args[0].split() if isinstance(args[0],str) else args[0]))
        if name in ('rat','Qexact','Kxy'):return q(args[0])
        if name=='max':return max(args)
        if name=='D2at':return val(env['fn'],dict(env,d=args[0]))
        if name=='check':return sign(args[0])
    raise ValueError(ast.dump(v))
def assign(n,v,env):
    if isinstance(n,ast.Name):env[n.id]=v
    else:
        for key,value in zip(n.elts,v,strict=True):assign(key,value,env)
def inspect(file,early):
    mod=ast.parse(file.read_text())
    st={}
    for n in mod.body:
        if isinstance(n,ast.Assign) and getattr(n.targets[0],'id','') in ('data','rows'):
            st[n.targets[0].id]=ast.literal_eval(n.value)
    test=next((n for n in mod.body if isinstance(n,ast.FunctionDef) and n.name=='test'),None)
    if test:
        rows=st['rows'];block=test.body[1:]
    else:
        loop=next(n for n in mod.body if isinstance(n,ast.For))
        items=loop.iter
        if isinstance(items,ast.Call):
            if file.name.startswith('G28'):assert items.args[1].value==12
            items=items.args[0]
        rows=val(items,st)
        block=loop.body
    results=[]
    for idx,row in enumerate(rows):
        env=dict(i=idx,it=idx,args=row,row=row,d=12+idx,X=Pair(x),Y=Pair(y))
        signs=[]
        for stmt in block:
            v=lambda a:val(a,env)
            if isinstance(stmt,ast.Assign):
                key=stmt.targets[0]
                if getattr(key,'id',None)=='vals' and isinstance(stmt.value,ast.ListComp):
                    signs.extend(sign(z) for z in v(stmt.value.generators[0].iter)); break
                assign(key,v(stmt.value),env)
                if early and getattr(key,'id',None)=='d':
                    env['a']=env['a0']+(env['a1']-env['a0'])*env['X']
                    env['b']=env['l']+(env['p']-env['l'])*env['Y']
            elif isinstance(stmt,ast.AugAssign) and isinstance(stmt.op,ast.Add):env[stmt.target.id]+=v(stmt.value)
            elif isinstance(stmt,ast.FunctionDef):
                assert stmt.name=='D2at'
                env['fn']=stmt.body[0].value
            elif isinstance(stmt,ast.If) and v(stmt.test):
                n,=stmt.body
                if isinstance(n,ast.Assign):assign(n.targets[0],v(n.value),env)
                else:signs.append(v(n.value))
            elif isinstance(stmt,ast.For) and isinstance(stmt.iter,ast.List):
                for z in v(stmt.iter):
                    signs.append(sign(z[1] if isinstance(z,list) else z))
                break
        assert signs
        results.extend(signs)
    print(file.name,'rows',len(rows),'signs',len(results),'min x 10^9 rounded down',int(min(results)*10**9),flush=True)
    return len(results)
total=0
for folder_name,stems in [
  ('earlyhigh/original','S99n S99o S99p S99q S99s'),
  ('earlylow','S99u S99w-decimal G286-decimal G287-decimal R236-decimal'),
  ('mid13','R229-portable R230-portable'),
  ('midlow','R232-portable R233-portable')]:
    for name in stems.split():
        total+=inspect(folder/'replays'/folder_name/(name+'.py'),folder_name=='earlyhigh/original')
assert total==126+28+54+20+20+54+30+21+62+40
print('PASS',total,'strict terminal signs and',checked,'nonconstant divisors')
