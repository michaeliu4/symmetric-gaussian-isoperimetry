"""Map the active local proofs and their distinguishing calculations to actual bundle names."""
import csv
from pathlib import Path
def files(root,items,ext='.py'):
    result=[]
    for name in items.split():
        path=Path(root)/(name+ext)
        if not path.exists():
            matches=list(Path(root).glob(name+'-*'+ext))
            if ext=='.md' and not matches:
                matches=[p for p in Path('replays').glob('tie*/'+name+'*'+ext)
                         if p.name==name+ext or p.name.startswith(name+'-')]
            assert len(matches)==1,(root,name,matches)
            path=matches[0]
        result.append(str(path))
    return ' '.join(result)
def notes(names):return files('src',names,'.md')
def checks(root,names):
    return ' '.join(files('replays/'+root,x[:-3],'.js') if x.endswith('.js') else files('replays/'+root,x) for x in names.split())
def row(k,ns,b,lemmas,programs,extra=''):
    writer.writerow([k,ns,notes("B"+str(b)),notes(lemmas),checks('tie'+str(k),programs),extra])
with open(Path(__file__).with_name("sources.csv"),"w") as fd:
    writer=csv.writer(fd)
    writer.writerow(['k','n','assembly','local proofs','local checks','further checks'])
    row(14,'15-17',235,'V241 V242 S99r G273 S98zzzp S98zzzq','S99r V242-exact independent_checks')
    for n,b,lemmas,programs in [
        (18,232,'G277 G277-radial T234 R226 T231 V238 V239','G277-radial G277-compat T234-compat'),
        (19,229,'G276 G276-radial V239 T231 V238','G276-radial G276 V239-compat'),
        (20,227,'G275 T232','G275 T232 independent_checks'),
        (21,226,'G274 T230','G274 T230 independent_checks'),
        (22,224,'G272 R224 G273','R224 G273 independent_checks'),
        (23,222,'G272 V236','V236 independent_checks'),
        (24,221,'G271 R223','R223 independent_checks'),
        (25,219,'G268 G269','G269-independent-endpoints.js independent_checks'),
        (26,216,'S99f S99g R220 G265','independent_checks'),
        (27,215,'S99e V230','independent_checks'),
        ('28-48',214,'S99c S99d V229 R306','S99d-independent-endpoints.js independent_checks')]:
        row(14,n,b,'R221 '+lemmas if b>=219 else lemmas,programs,
            'reports/V238-fourteen.md' if n in (18,19) else (checks('midhigh','exterior_foundations') if b<=215 else ''))
    row(15,'16-20',206,'V217 V218 S98zzzp S98zzzq V219','S98zzzq portable/V219 interface_constants')
    row(15,'21-25',207,'R296 R297 V220-REVISED V221 S98zzzr S98zzzs V222a V222b','S98zzzs portable/V222a portable/V222b interface_constants')
    row(15,'26-29',208,'R298 R299 V223 V224 S98zzzt S98zzzu S98zzzv S98zzzw V225a V225b','S98zzzu S98zzzw portable/V225a portable/V225b interface_constants')
    for ns,b,lemmas,programs in [
        ('30-33',213,'R215 S99b V228','R215.js S99b-independent-endpoints.js'),
        ('34',212,'S99a V227',''),
        ('35',211,'S98zzzz V226b',''),
        ('36-48',210,'S98zzzy','S98zzzy-independent-endpoints.js')]:
        row(15,ns,b,'R302 R303 S98zzzx V226 V226a '+lemmas,'independent_cubic independent_high '+programs)
    for n,(b,lemmas) in enumerate([
       (183,'S98zzza R273-RECIPROCAL-LIFT-SPECTRAL-TANGENT V188 V189'),(184,'R275-DISCOUNTED-LIFT-N18-48 V190 V191'),
       (186,'B185 R275-DISCOUNTED-LIFT-N18-48 V192 V193'),(187,'R278-CURVATURE-AVERAGED-RECIPROCAL-LIFT V194 V195'),
       (188,'R279 R280 R281 V196 V197'),(191,'R279 R280 R281 R282 V198 V199'),
       (192,'R283 R284 V200 V201'),(195,'R283 R285 V202 V203'),
       (198,'R283 R285 R286 V202 V204 V205'),(202,'R287 R288 R289 V206 V207'),
       (205,'R287 R288 R289 V208 V209')],17):
        section='S98zzz'+chr(98+n-17)
        exceptions='V188-exact V189-exact' if n==17 else f'V{155+2*n}-exact'
        if n>=26:exceptions+=' partition_replay'
        row(16,n,b,section+' '+lemmas,section+'-exact '+exceptions,
            'reports/16-odd.md replays/low/16/R282-correction.md' if n==22 else '')
