from pathlib import Path
import json,time
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);start=time.monotonic();frames={}
for p in ['work/7330_actual_eight_full_source_frame.bin.gz','work/7336_actual_two_counterexample_full_source_frame.bin.gz','work/7339_actual_counterexample1267_full_source_frame.bin.gz']:frames.update(decode(p))
old=json.load(open('work/7344_degree2_raw.json'));words=sorted(map(int,old['known_unit_row_weights']));records=[]
for w in words:
 es=[col[w][1]for col in frames.values()if w in col];minimum=[min(e[i]for e in es)for i in range(15)];g=None
 for col in frames.values():
  if w not in col:continue
  N=col[w][2];g=N if g is None else g.gcd(N)
  if len(g.to_dict())==1 and(0,0)in g.to_dict():break
 records.append(dict(word=w,anchor_minimum_known_factor_powers=minimum,unknown_polynomial_anchor_gcd=str(g),anchor_unknown_gcd_nonconstant=not(len(g.to_dict())==1 and(0,0)in g.to_dict())))
r=dict(status='EXACT_ELEVEN_ANCHOR_ROW_CONTENT_DIAGNOSTIC_ONLY',rows=records,nonconstant_anchor_gcd_rows=sum(x['anchor_unknown_gcd_nonconstant']for x in records),seconds=time.monotonic()-start,scope='Anchor common factors are not presumed to divide every full source or target. All proposed transformations still require full actual column proofs.');Path('work/7377_anchor_row_content_diagnostics.json').write_text(json.dumps(r,indent=2)+'\n');print('ANCHOR_CONTENT',r['nonconstant_anchor_gcd_rows'],r['seconds'],flush=True)
