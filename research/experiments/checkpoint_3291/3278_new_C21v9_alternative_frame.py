from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');pz=pc.constant(0);po=pc.constant(1);source=json.loads(Path('work/3276_exact_C21v9_coordinates.json').read_text());ts=[json.loads(Path('work/3200_target_'+str(j)+'_flat_identity.json').read_text())for j in range(5)];helper=Path('work/3200_backwards_generic_target_lift.py').read_text();exec(compile(helper[helper.index('def exact('):helper.index('A=RF(po);')],'RF','exec'));xi,eta=pc.gens();allowed=[xi,eta,xi**2-4*eta,eta-xi+1,9*eta-2*xi**2-xi+1]
def strip(p):
 for f in allowed:
  while p.total_degree()>0:
   q,r=divmod(p,f)
   if r:break
   p=q
 return p/p.leading_coefficient()
def rf(r):return RF(fmpq_mpoly(r['numerator'],pc),fmpq_mpoly(r['denominator'],pc))
a=[rf(r)for r in source['rational_coordinates']];records=[]
for k in [48]:
 for j,t in enumerate(ts):
  c=[rf(r)for r in t['rational_weights']];q=c[k].div(a[k]);b=[q if i==k else c[i].add(q.mul(a[i]),True)for i in range(49)];D=po
  for r in b:D=exact(D,D.gcd(r.d))*r.d;D=D/D.leading_coefficient()
  N=[exact(D,r.d)*r.n for r in b];H=strip(D)
  # exact scalar conversion identities, independent of compact monomial fits
  for i in range(49):assert not ((RF(pz)if i==k else b[i]).add(q.mul(a[i])).add(c[i],True)).n
  record={'replacement_old_local_index':k,'new_source_descriptor':source['source_descriptor'],'target':j,'common_denominator_D':str(D),'nonunit_multiplier_H':str(H),'cleared_weights':[str(n)for n in N],'rational_weights':[r.record()for r in b],'scalar_conversion_all_49_checked':True};Path('work/3278_frameC21v9_'+str(k)+'_target_'+str(j)+'.json').write_text(json.dumps(record,indent=2)+'\n');records.append({'k':k,'j':j,'D_degree':int(D.total_degree()),'H_degree':int(H.total_degree()),'H_terms':len(H)});print('ALTERNATIVE_FRAME',records[-1],time.monotonic()-start,flush=True)
Path('work/3278_frameC21v9_summary.json').write_text(json.dumps({'records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
