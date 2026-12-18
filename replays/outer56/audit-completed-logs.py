"""Reconcile exit records with every required output row; diagnostic decimals only."""
from pathlib import Path
import json,ast,re,hashlib
p=Path(__file__).resolve().parent
done={}
for filename in ['runs.jsonl','support-runs.jsonl','recovery-runs.jsonl']:
    for line in (p/filename).read_text().splitlines():
        x=json.loads(line);done[x['file']]=x['exit']
records=[];total=0
for name in json.loads((p/'queue.json').read_text())[5:-2]:
    assert done[name]==0,(name,done[name])
    src=p/'originals'/name
    if not src.exists():src=p/name
    tree=ast.parse(src.read_text())
    rows=ast.literal_eval(next(x.value for x in tree.body if isinstance(x,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='ROWS' for t in x.targets)))
    output=p/(name+'.current.out');lines=output.read_text().splitlines()
    main=[x for x in lines if re.match(r'^\d+ [\d.]+ [\d.]+ [\d.]+ \[',x)]
    assert len(main)==len(rows),(name,len(main),len(rows))
    margins=[]
    for line,row in zip(main,rows):
        a,b=line.split('[',1);n,b0,b1,h=a.split()
        assert [float(x) for x in [n,b0,b1,h]]==[float(x) for x in row[:4]]
        diag,end=b.split(']',1);vec=ast.literal_eval('['+diag+']')
        depth,failed=end.strip().split(' ',1)
        assert failed=='[]' and vec[1]>0 and vec[2]>0
        margins.append(vec[2])
    prices=[x for x in lines if x.startswith('price ')]
    if 'def check(' in src.read_text():assert len(prices)==len(rows)
    for line in prices:
        vals=line.split();assert float(vals[1])>0 and float(vals[-1])>=0
    records.append({'file':name,'rows':len(rows),'price_rows':len(prices),'minimum_displayed_angular_margin':min(margins),'output_sha256':hashlib.sha256(output.read_bytes()).hexdigest()})
    total+=len(rows)
assert total==256
name='V070-chi5-rank-6-replay.py';assert done[name]==0
lines=(p/(name+'.current.out')).read_text().splitlines();assert len(lines)==6
counts=[]
for i,line in enumerate(lines):
    suffix=line.split(']',1)[1].strip().split()
    assert suffix[:3]==['0','[]','False'],line
    depth,radial,count=map(int,suffix[3:]);assert depth<=7 and radial<=1
    assert count==(39776 if i==0 else 36160)
    counts.append(count)
record={'non_knot_rows':total,'non_knot_programs':records,'V070_strips':6,'V070_blocks':sum(counts)}
repeat=p/'V072-original-repeat.exit'
if repeat.exists():
    code=int(repeat.read_text());record['V072_original_exit']=code
    if code==0:
        lines=[x for x in (p/'V072-original-repeat.log').read_text().splitlines() if x.startswith('[')]
        assert len(lines)==3
        counts=[]
        for i,line in enumerate(lines):
            suffix=line.split(']',1)[1].strip().split()
            assert suffix[:3]==['0','[]','False'],line
            depth,radial,count=map(int,suffix[3:]);assert depth<=[3,5,4][i] and radial==0
            assert count==[28896,24768,24768][i]
            counts.append(count)
        record.update(V072_strips=3,V072_blocks=sum(counts),total_contact_rows=265)
    else:record['remaining']='V072 original replay returned nonzero'
else:record.update(total_contact_rows=262,remaining='V072 original replay pending')
(p/'completed-log-audit.json').write_text(json.dumps(record,indent=2)+'\n')
print('All 256 non-knot output rows and 6 V070 strips reconciled to exit-zero logs.')
print('V070 normalized radial-index/support blocks',sum([39776]+[36160]*5))
print('Total contact rows/strips verified',record['total_contact_rows'])
print(record.get('remaining','All 265 complete.'))
