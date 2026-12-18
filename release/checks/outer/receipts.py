"""Cross-check outer run records. Complement joins.py's check of 555 rows.
This reads records only. Full radial calculations remain in replays/.
"""
from joins import out1,out34,out56,out7,out8,data,one
import re,json,ast,hashlib
def read(path):return path.read_text().splitlines()
def calc():
    assert len(json.loads((out1/'r061-current.out').read_text()))==21
    assert len([s for s in read(out1/'g073-optimized-current.out') if s.startswith('G073 row ')])==5
    assert read(out1/'continuation-radial-current.out')[-1]=='NECESSARY RADIAL CONTINUATIONS PASS'
    assert sum('zeros 128' in s for s in read(out34/'V061-independent.py.out'))==2
    print('Selected early records PASS, including G073, old disk continuations and V061')
    assert read(one(out34,'V066*1.py.out'))==['anchor and seed check PASS']
    rows=[s.split() for s in read(one(out34,'V066*2.py.out'))]
    assert len(rows)==5 and all(s[1]=='PASS' for s in rows)
    assert sum(int(s[2]) for s in rows)==47600 and sum(int(s[4]) for s in rows)==128
    records=read(one(out34,'S097*py.out'))
    assert [int(s.split()[0]) for s in records]==[r[0] for r in data(one(out34,'S097*original.py'))]
    count=len(records)+len(rows)
    for name in ['G085','G087','G088','G089','G090','V067','V069']:
        suff='.original.py' if name in ('G090','V067','V069') else '.py'
        rows=data(one(out34,name+'-rational-sign-replay'+suff))
        records=[s for s in read(one(out34,name+'*py.out')) if re.match('^\\d+ ',s)]
        assert len(rows)==len(records)
        for row in rows:
            line,=[s for s in records if s.startswith(' '.join(map(str,row[:4]))+' ')]
            assert line.endswith('[]')
            if name!='G085':
                assert min(ast.literal_eval(line[line.index('['):line.index(']')+1])[1:])>0
        count+=len(rows)
    assert count==96
    print('k=4 all 96 row receipts PASS')
    logs={out56:['V070','V072'],out7:['V074','V076','S094'],out8:['S097']}
    count=0
    for base,names in logs.items():
        for name in names:
            file=one(base/('originals' if base==out56 else ''),name+'-chi*-replay.py')
            if name=='V072':log=read(base/'V072-original-repeat.log')
            elif name=='S097':
                sta=json.loads((base/'s097-final-status.json').read_text())
                for src,h in sta['artifacts_sha256'].items():assert hashlib.sha256((base/src).read_bytes()).hexdigest()==h
                log=sum([read(base/p) for p in sta['logs']],[])
            else:log=read(base/(('gmp-' if base==out7 else '')+file.name+'.current.out'))
            actual=[];total=0
            for s in log:
                if s.startswith('[') and '] 0 [] False ' in s:
                    actual.append(ast.literal_eval(s.split(' 0 [] False ')[0]))
                    total+=int(s.split()[-1])
            assert actual==[r[1][0] if name.startswith('S') else r[0] for r in data(file)],name
            if name=='S097':assert total==424560
            count+=len(actual)
            print(name,len(actual),'strips',total,'initial j tests')
    for file,log,wanted in [
      (one(out7,'V075*independent.js'),one(out7,'V075*.js.current.out'),[(0,2),(3,8),(9,14)]),
      (one(out8,'V077*independent.js'),out8/'v077-current.out',[(0,4),(5,20)]),
      (one(out8,'V078*independent.js'),out8/'v078-current.out',[(0,6),(7,16)])]:
        tests=[json.loads(s) for s in read(log) if 'true' in s]
        for i in range(len(data(file))):
            assert [(s[1],s[2]) for s in tests if s[0]==i]==wanted
        assert all(s[3] and s[-2:]==[[],0] for s in tests)
        count+=len(data(file))
    assert count==38
    print('k=5–8 all 38 additional strips PASS')
if __name__=='__main__':calc()
