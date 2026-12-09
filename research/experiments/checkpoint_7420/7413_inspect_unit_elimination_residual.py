from pathlib import Path
import json,time
start=time.monotonic();exec(Path('work/7405_GJ_new_cubic_unit_row_relations.py').read_text());residual=[]
for i in range(n,nr):
 terms=[];g=None
 for j,w in enumerate(words):
  if M[i,j]!=0:
   c=codec(M[i,j]);N=pol(c['N']);g=N if g is None else g.gcd(N);terms.append(dict(word=w,coefficient=c))
 residual.append(dict(row=i,support=len(terms),unknown_numerator_gcd=str(g)if g is not None else None,terms=terms,operator=[codec(U[i,j])for j in range(nr)]))
report=dict(status='EXACT_UNIT_ELIMINATION_RESIDUAL_DIAGNOSTIC_FULL_ACTUAL_STILL_PENDING',input_QQ_anchor_rows=nr,unit_pivots=n,residual=residual,seconds=time.monotonic()-start,scope='Remaining exact coefficient rows after known-unit elimination; no added global identity. Common unknown factors may only be divided exactly under coefficient-domain logic, never declared units.');Path('work/7413_unit_elimination_residual.json').write_text(json.dumps(report,indent=2)+'\n');print('RESIDUAL',[(r['support'],r['unknown_numerator_gcd'])for r in residual],flush=True)
