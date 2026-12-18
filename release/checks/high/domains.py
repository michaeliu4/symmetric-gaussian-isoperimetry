"""Exact geometric coverage and endpoint audit. Run at the proof-bundle root.
The scope of this check ends at the initial boxes. It does not replay their subdivisions.
"""
import ast, csv
from fractions import Fraction as F
from pathlib import Path

def q(x):
    return F(str(x))

# k, effective n, p0, D0, B0, B1, switch, central/shifted programs, exceptional programs
bands = [
    (14,15,'.357','.158','1.004','1.095','6/5',['S99r'],['V242-exact']),
    (15,16,'.298','.20','1.003','1.18','6/5',['S98zzzq'],['portable/V219']),
    (15,21,'.270','.284','1.085','1.28','6/5',['S98zzzs'],['portable/V222a','portable/V222b']),
    (15,26,'.249','.326','1.16','1.345','13/10',['S98zzzu','S98zzzw'],['portable/V225a','portable/V225b']),
]
physical16 = [
    ('.32','.041','1','1.05','1'),('.26','.082','1','1.081','1'),
    ('.3019','.12','1.033','1.108','1'),('.28','.156','1.043','1.138','1'),
    ('.304','.188','1.056','1.166','9/8'),('.291','.217','1.068','1.194','7/6'),
    ('.288','.248','1.079','1.187','5/4'),('.279','.237','1.107','1.208','5/4'),
    ('.270','.249','1.125','1.23','6/5'),('.271','.267','1.1396','1.25','6/5'),
    ('.264','.284','1.1537','1.271','6/5')]
for n,row in enumerate(physical16,17):
    bands.append((16,n,*row,['S98zzz'+chr(98+n-17)+'-exact'],
                  ['V188-exact','V189-exact'] if n==17 else ['V%d-exact'%(155+2*n)]))

def ledger():
    b16 = [183,184,186,187,188,191,192,195,198,202,205]
    rows = {14:[235]*3+[232,229,227,226,224,222,221,219,216,215]+[214]*21,
            15:[206]*5+[207]*5+[208]*4+[213]*4+[212,211]+[210]*13,16:b16}
    expected={(k,n):'B'+str(i) for k,data in rows.items() for n,i in enumerate(data,k+1)}
    assert len(expected)==78
    with open("contact-ledger.csv") as fh:
        for line in csv.DictReader(fh):
            k,n = int(line["k"]),int(line["effective_n"])
            if k not in rows or (k==16 and n>27): continue
            assert int(line['tangent_d'])==n-1 and int(line['k+1'])==k+1
            assert line['selected']==expected.pop((k,n)), line
            assert int(line['trace_term_restored'])==int(k==14 and n in (18,19))
    assert not expected
    print("78 distinct (k,n) pairs, expected branches and trace corrections")

def initial_boxes(script,k,n,D,bmin,bmax):
    # Retain only literal field-band loops and their initial calls.
    # Do not run any checker recursion, accept any proposed sign or import a backend.
    tree=ast.parse(script.read_text())
    central=script.name.startswith("S")
    target="rec" if central else "run"
    boxes=[]
    def submit(*args):
        a,b,p,t=map(q,args[:4])
        assert a<b and 0<p<t
        if central:
            m,B=env.get("H0",bmin),env.get("H1",bmax)
            if n in (20,21) and k==16: m=preceding[B]
            if k==16 and n>=20:
                bound=min(1+D,(n-1+m)*q(".25342")**2/m**2)
                assert env["uT"]>=bound, (n,m,B,env["uT"],bound)
        elif len(args)>=8: m,B=map(q,args[4:6])
        else: m,B=bmin,bmax
        boxes.append((a,b,p,t,m,B))
        return 0,0,0,0
    env=dict(rec=submit,run=submit,print=lambda *xs,**kw: None,Q=F,R=F,f=q,q=q)
    preceding={}
    for node in tree.body:
        if isinstance(node,ast.Assign) and isinstance(node.targets[0],ast.Name) and node.targets[0].id in ('cuts','rows'):
            pass
        elif isinstance(node,(ast.For,ast.Assign)) and any(
               isinstance(x,ast.Call) and isinstance(x.func,ast.Name) and x.func.id==target for x in ast.walk(node)):
            if isinstance(node,ast.For) and ast.unparse(node.target)=='(H1, uT)':
                high=[bmin]+[q(ast.literal_eval(x.elts[0].args[0])) for x in node.iter.elts]
                preceding={r:l for l,r in zip(high,high[1:])}
        else: continue
        exec(compile(ast.Module([node],[]),str(script),'exec'),env)
    assert boxes,script
    return boxes

def prove_coverage(band):
    k,n,*inputs,central,exc=band
    p0,D,b0,b1,tail=map(q,inputs)
    root=Path("replays")/f"tie{k}"
    groups={name:initial_boxes(root/(name+".py"),k,n,D,b0,b1) for name in central+exc}
    L0=p0**2-1-D
    assert 1+b1*L0/4>0
    # Check that every distinct L,p rectangle in every program persists
    # over its full B-band, including the joined endpoints.
    rectangles=set()
    for name,boxes in groups.items():
        strips={}
        for a,b,p,t,m,M in boxes: strips.setdefault((a,b,p,t),[]).append((m,M))
        for box,cuts in strips.items():
            reach=b0
            for m,M in sorted(cuts):
                assert m<=reach and m<M,(name,m,M,reach)
                reach=max(reach,M)
            assert reach>=b1
            rectangles.add(box)
    cuts=sorted({L0,tail}|{x for r in rectangles for x in r[:2] if L0<x<tail})
    for l,h in zip(cuts,cuts[1:]):
        # The largest physical p in the entire closed slab is <= sqrt(1+D+h).
        # Keep only rectangles spanning [l,h]. A merged interval must reach it.
        reachable=p0
        for p,t in sorted((p,t) for a,b,p,t in rectangles if a<=l and h<=b):
            if p>reachable:break
            reachable=max(t,reachable)
        assert reachable**2>=1+D+h,(k,n,l,h,p0,reachable,1+D+h)
    xrows=sum(len(groups[i]) for i in exc)
    print(f"k={k}, n starting {n}: {len(cuts)-1} slabs, {len(rectangles)} distinct rectangles, {xrows} exceptional rows")
    return xrows

if __name__ == '__main__':
    ledger()
    counts=[prove_coverage(row) for row in bands]
    assert counts==[21,132,1034,700,6,9,30,80,105,203,252,252,342,370,370],counts
    print(f"Closed coverage established, {sum(counts)} initial exceptional rows.")
