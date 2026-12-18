"""Outer pressure coverage from decodable source arrays and early tables.
Exact interval endpoints. The printed sign logs cross-check record identity,
not a recomputation of the high degree signs.
"""
from knots import root,A,F,pressure,hazard,edge,knot,nmax,quant,density
import ast,re,json
from collections import defaultdict,Counter
from pathlib import Path
repo=root/'replays'
src=root/'src'
out34=repo/'outer34'
out1=repo/'outer1'
out56=repo/'outer56'
out7=repo/'outer7'
out8=repo/'outer'
def one(place,pattern):
    f,=place.glob(pattern)
    return f
def digits(f):
    return F(str(f))
def arb(x):return A(x.numerator)/x.denominator
def data(file):
    s=file.read_text()
    if file.suffix=='.js':return json.loads(s.split('const data=')[1].split(';')[0],parse_float=F)
    for part in ast.parse(s).body:
        if isinstance(part,ast.Assign) and ast.unparse(part.targets[0]) in ('ROWS','rows'):
            return ast.literal_eval(part.value)
        if file.name.startswith(('T093','T094')) and isinstance(part,ast.For) and isinstance(part.iter,(ast.List,ast.Tuple)):
            return ast.literal_eval(part.iter)
    raise ValueError(file)
def summary(k,n,rows,left=None,right=None):
    # A zero in a lower pressure slot means the true higher-rank pressure.
    rows=sorted(rows)
    if left is None:
        m,_,_,p=knot[k]
    else:
        m=A(left);p=density(k,quant(k,m))
    if right is None:bmax=pressure(k,knot[k-1][2]) if k>=2 else A(100)
    else:bmax=pressure(k,quant(k,A(right)))
    lo,hi=rows[0][0],rows[-1][1]
    if not lo: assert n==k+1 and left is None
    else: assert hazard(n,arb(lo))<p/(1-m),(k,n,lo)
    z=lo
    for a,b in rows:
        assert a<=z and a<b,(k,n,z,a,b)
        z=max(z,b)
    assert (n+1)*z*z>=4 or arb(z)>bmax,(k,n,float(z),bmax)
    return len(rows)
def pair(seq):return list(zip(seq,seq[1:]))
def early():
    # The listed windows are at the level of source lemmas. Additional
    # subdivisions by geometry or direction are internal to the lemma.
    for n,cuts in [(3,'0 .896 .913 .932 .95 1'),(4,'0 .848 .860 .870 .884 .895')]:
        values=list(map(F,cuts.split()))
        assert edge(n)<=arb(values[-1]) or (n+1)*values[-1]**2==4
        assert all(a<b for a,b in pair(values))
    m2=knot[2];assert pressure(3,m2[2])>A('.696')
    r2=defaultdict(list)
    r2[3]=pair(list(map(F,'0 .700 .702 .704 .708 .712 .78 .896 .913 .932 .95 1'.split())))
    rows=re.findall(r'^\| [IV]+ \| \[([.0-9]+),([.0-9]+)\]',one(out1,'V057*RANK*.md').read_text(),re.M)
    assert len(rows)==4
    r2[4]=[(F(a),F(b)) for a,b in rows]+pair(list(map(F,'.774 .803 .831 .848 .860 .870 .884 .895'.split())))
    rows=re.findall(r'^\s*[IV]+\s+([567])\s+\[([.0-9]+),([.0-9]+)\]',one(out1,'T090*md').read_text(),re.M)
    assert len(rows)==8
    for n,a,b in rows:r2[int(n)].append((F(a),F(b)))
    r2[5].append((F('.774'),F('.817')))
    rows=re.findall(r'^\s*[IV]+\s+(\d+)\s+([.0-9]+)\s+([.0-9]+)',one(src,'S076-ALL*md').read_text(),re.M)
    assert len(rows)==4
    for n,a,b in rows:r2[int(n)].append((F(a),F(b)))
    for n in range(3,11):summary(2,n,r2[n])
    print('k=1–2 pressure joins and tails PASS')
    # V059 II unrestricted W3 envelope for m<.628, b>=.638.
    for m0,m1,cuts in [(None,'.628','.57659 .615 .638 .697'),('.628',None,'.609 .638 .697')]:
        summary(3,4,pair(list(map(F,cuts.split()))),m0,m1)
    summary(3,5,pair(list(map(F,'.5567 .580 .605 .620 .639'.split()))),None,'.628')
    summary(3,5,pair(list(map(F,'.589 .620 .671'.split()))),'.628','.638')
    for label,len0,n0,left,right in [('093',10,5,'.638',None),('094',14,6,'.630','.638'),('095',18,6,None,'.630')]:
        rows=data(one(out34,'T'+label+'-rational-sign-replay.py'))
        assert len(rows)==len0
        for n in range(n0,8):
            summary(3,n,[(digits(r[0][1]),digits(r[0][2])) for r in rows if r[0][0]==n],left,right)
    rows=re.findall(r'^\|\d+\|(\d+)\|\[([.0-9]+),([.0-9]+)\]',one(out34,'V064*RANK*md').read_text(),re.M)
    assert len(rows)==9
    for n in (8,9):summary(3,n,[(F(a),F(b)) for i,a,b in rows if int(i)==n],None,'.630')
    for f,nn,left,expected in [('S089-B*md',[8,9],'.630',6),('S083-B*md',range(10,15),None,10)]:
        rows=re.findall(r'^\s*\d+\s+(\d+)\s+\[([.0-9]+),([.0-9]+)\]',one(src,f).read_text(),re.M)
        assert len(rows)==expected
        if left is None:
            gg=re.findall(r'^ +[1-6] +(\.\d+) +(\.\d+) +',one(src,'G077-*RANK*.md').read_text(),re.M)
            assert len(gg)==6
            rows+=[('10',a,b) for a,b in gg]
        for n in nn:summary(3,n,[(F(a),F(b)) for i,a,b in rows if int(i)==n],left,None)
    for n,a,b in [(15,'.486','.500'),(16,'.483','.486')]:summary(3,n,[(F(a),F(b))])
    print('k=3 three interior mass cuts, all contact windows and n=10 bridge PASS')
def get_rows():
    rows=[]
    def put(k,f,n,a,b,h=0,c=0):
        rows.append((k,n,digits(a),digits(b),digits(h),digits(c),f.name.split('-')[0]))
    for a,b in re.findall(r'^\|[1-5]\|\[([.0-9]+),([.0-9]+)\]',one(out34,'V066-*RANK*.md').read_text(),re.M):
        put(4,Path('V066'),5,a,b)
    f=one(out34,'S097-chi4*original.py')
    for _,n,a,b,h,*_ in data(f):put(4,f,n,a,b,h)
    for name in ['G085','G087','G088','G089','G090','V067','V069']:
        suff='.original.py' if name in ('G090','V067','V069') else '.py'
        f=one(out34,name+'-rational-sign-replay'+suff)
        for n,a,b,h,*_ in data(f):put(4,f,n,a,b,h)
    for k,folder in [(5,out56/'originals'),(6,out56/'originals'),(7,out7),(8,out8)]:
        regular=0
        files=sorted(folder.glob('[GSV]*-chi'+str(k)+'*-replay.py'))
        if k in [7,8]:
            files+=sorted(folder.glob('V07[578]-chi'+str(k)+'*-independent.js'))
            logfolder=out7 if k==7 else repo/'chi8'
            log=(logfolder/('fast96.py.current.out' if k==7 else 'fast.log')).read_text()
        for f in files:
            if f.name.startswith("G101"):continue
            if f.name.startswith(('S094','S097','V070','V072','V074','V075','V076','V077','V078')):
                for item in data(f):
                    if f.name.startswith('S'):n,item=item
                    else:n={'V070':6,'V072':7,'V074':8,'V075':9,'V076':10,'V077':9,'V078':10}[f.name[:4]]
                    a,h,b,w,*others=item[0]
                    cap=0
                    if k==8:
                        cap=('2.170' if digits(b)<=F('.37') else '2.204') if n==9 else others[0][0]
                        assert digits(w)<=F('.29')*max(0,digits(a)-F('.36252'))
                    put(k,f,n,a,b,h,cap)
                continue
            if k<=6:log=(out56/(f.name+'.current.out')).read_text()
            for idx,row in enumerate(data(f)):
                n,a,b,h=row[:4]; regular+=1
                put(k,f,n,a,b,h,row[5] if k==8 else 0)
                if k>=7:
                    marker=logfolder/(('fast-' if k==7 else '')+f.stem+'-'+str(idx)+'.ok')
                    assert json.loads(marker.read_text())==row[:4]
                records=[line for line in log.splitlines() if line.startswith(' '.join(map(str,row[:4]))+' ')]
                assert len(records)==1 and records[0].endswith('[]'),(f,idx,records)
                vals=ast.literal_eval(re.search(r'\[[^\]]+\]',records[0])[0])
                assert len(vals)==3 and min(vals[1:])>0
        assert regular=={5:120,6:136,7:98,8:201}[k],regular
    for k in range(4,9):
        r=[row for row in rows if row[0]==k]
        assert sorted(set(row[1] for row in r))==list(range(k+1,nmax[k]+1))
        for n in range(k+1,nmax[k]+1):
            summary(k,n,[(lo,hi) for _,i,lo,hi,*_ in r if i==n])
        print('k=%d entire pressure union PASS, %d rows'%(k,len(r)),dict(sorted(Counter(row[-1] for row in r).items())))
    return rows
if __name__=='__main__':
    early()
    get_rows()
