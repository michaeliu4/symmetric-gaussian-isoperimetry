from pathlib import Path
import json,ast,hashlib,re
p=Path(__file__).resolve().parent
done={}
for filename in ['runs.jsonl','support-runs.jsonl','recovery-runs.jsonl']:
    if (p/filename).exists():
        for line in (p/filename).read_text().splitlines():
            x=json.loads(line);done[x['file']]=x
queue=json.loads((p/'queue.json').read_text())
total=passed=0;records=[]
for name in queue:
    code=(p/name).read_text();original=p/'originals'/name
    tree=ast.parse(original.read_text() if original.exists() else code);rr=None
    for node in tree.body:
        if isinstance(node,ast.Assign) and any(isinstance(x,ast.Name) and x.id in ('ROWS','rows') for x in node.targets):
            try:rr=ast.literal_eval(node.value)
            except (ValueError,TypeError):pass
    nrows=len(rr) if isinstance(rr,list) else 0
    status=done[name]['exit'] if name in done else 'pending'
    if nrows:
        total+=nrows
        if status==0:passed+=nrows
    output=(p/(name+'.current.out')).read_text() if (p/(name+'.current.out')).exists() else ''
    angular_lines=[x for x in output.splitlines() if re.match(r'^\d+ [\d.]+ [\d.]+ [\d.]+ \[',x)]
    if status==0 and name.startswith(('G092','G093','G094','G095','G096','G098','G099','G100','G102','S101','S105','S106','V073')):
        assert len(angular_lines)==nrows,(name,len(angular_lines),nrows)
    records.append({'file':name,'exit':status,'rows':nrows,'completed_row_lines':len(angular_lines),'sha256':hashlib.sha256(code.encode()).hexdigest()})
summary={'passed_rows':passed,'total_rows':total,'records':records}
(p/'progress.json').write_text(json.dumps(summary,indent=2)+'\n')
lines=[f'Completed finite contact rows: {passed}/{total} (256 non-knot rows plus 9 knot strips).','','| Program | Rows | Exit |','|---|---:|---|']
lines += [f"| {r['file']} | {r['rows'] or '-'} | {r['exit']} |" for r in records]
(p/'progress.md').write_text('\n'.join(lines)+'\n')
print(lines[0]);print('Completed programs',len(done),'of',len(queue)+8)
