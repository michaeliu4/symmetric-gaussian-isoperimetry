"""Join effective dimension, tie, signed endpoint checks, and selected certificate.
Geometric contact prerequisites are additional obligations, not certified by this script.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import csv
if not __debug__: raise RuntimeError("Run without -O")
here=Path(__file__).resolve().parent
caps={}
for k,q,nmax in [(9,'.33492',34),(10,'.31766',38),(11,'.30281',42),(12,'.28985',46)]:
 bound=4/F(q)**2-1
 assert nmax<bound<nmax+1
 caps[k]=nmax
def dispatch(k,n):
 j=n-k
 if k<=10:
  if n==10:return 'direct-ten','R143-shifted','Unified section 12: fixed-knot R143 with shifted angular mean; both contact cases; direct-ten.py'
  if j<=6:return 'earlylow','B'+str([247,247,247,246,243,241][j-1]),'S99z' if j<=3 else ['R236','R331','R329'][j-4]
  if n>=24:return 'earlyhigh','B223','R314'
  b=[236,234,233,231,230,228,225,225][j-7]
  return 'earlyhigh','B'+str(b),{236:'R327',234:'R325',233:'R323 amended',231:'R321',230:'R319',228:'R317',225:'R315'}[b]
 if k<=12:
  if n<=24:return 'midlow',('B242' if j<=3 else 'B245' if j==4 else 'B244'),('V245' if j<=3 else 'V245a and R233' if j==4 else 'R232')
  if n==25:return 'midhigh','B220','S99j and R311a'
  return 'midhigh','B218','S99i '+('I' if n>=37 else 'II' if k==12 else 'III')+' and R311'
 if k==13:
  if n<=25:return 'mid13',('B238' if n<17 else 'B239' if n==17 else 'B240'),('V243' if n<17 else 'R229' if n==17 else 'R230')
  return 'midhigh','B217','S99f/h and R308 '+('I' if n>=34 else 'II' if n>=27 else 'III')
 if k==14:
  if n<=17:return 'tie14','B235','V242'
  if n<=27:return 'tie14','B'+str([232,229,227,226,224,222,221,219,216,215][n-18]),['T234','V239','T232','T230','R224','V236','R223','G269','S99g','S99e'][n-18]
  return 'tie14','B214','S99d '+('upper' if n>=34 else 'lower')
 if k==15:
  return next(('tie15',f'B{b}',route) for limit,b,route in [(20,206,'V219'),(25,207,'V222a/b'),(29,208,'V225a/b'),(33,213,'V228 third'),(34,212,'V227'),(35,211,'V226b'),(48,210,'V226a')] if n<=limit)
 assert k==16
 if n<=27:return 'tie16','B'+str([183,184,186,187,188,191,192,195,198,202,205][n-17]),'S98zzz'+chr(98+n-17)+' and '+('V188,V189' if n==17 else 'V'+str(189+2*(n-17)))
 return 'regression16','regression16','Section 14, gap.py and iterate.py, both contact types'
# At a positive contact after the pressure and dimension reductions,
# the discrete possibilities are 9 <= k <= 16 and k+1 <= n <= 48.
index=[(k,k+1,n) for k in range(9,17) for n in range(k+1,49)]
assert len(index)==len(set(index))==284
status={row['route']:row['audit'] for row in csv.DictReader((here/'route-status.csv').open())}
entries=[]
for k,k1,n in index:
 report,archive,terminal=dispatch(k,n)
 assert (here/'reports'/f'{report}.md').is_file()
 direct=n>caps.get(k,48)
 selected='cap' if direct else archive
 trace=(k in [9,10] and 4<=n-k<=6) or (k in [11,12] and k+4<=n<=24) or (k==13 and 17<=n<=25) or (k==14 and 18<=n<=19)
 add=[]
 if trace:add.append('V238-'+('early' if k<=10 else 'middle' if k<=13 else 'fourteen'))
 if k==15:add+=['15-aperture','15-bootstrap']
 if k==16 and n<=27:add+=['16-aperture','16-odd']
 if direct:report='cap'
 if k==15 and n==30:assert report=='tie15'
 if k==16 and 18<=n<=20:terminal+=' (frame V'+str(188+2*(n-17))+')'
 assert all((here/'reports'/f'{name}.md').exists() for name in add)
 entries.append([k,k+1,n,n-1,archive,terminal,selected,'reports/'+report+'.md',status[selected],int(trace),';'.join(add)])
assert Counter(x[6] for x in entries)['cap']==32
assert all(x[2]>=x[1] for x in entries)
assert sum(x[9] for x in entries)==36
assert {x[6] for x in entries}==set(status)
assert all(x[8]=='local-pass' for x in entries)
with (here/'contact-ledger.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['k','k+1','effective_n','tangent_d','archive','certificate_or_input','selected','report','local_status_given_common_inputs','trace_term_restored','additional_reports_without_suffix']);w.writerows(entries)
print(len(entries),Counter(x[8] for x in entries),Counter(x[7] for x in entries))
