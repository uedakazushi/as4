from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');pz=pc.constant(0);po=pc.constant(1);ss=[json.loads(Path(p).read_text())for p in ['work/3237_exact_source62_coordinates.json','work/3231_exact_source83_coordinates.json']];ts=[json.loads(Path('work/3200_target_'+str(j)+'_flat_identity.json').read_text())for j in range(5)];helper=Path('work/3200_backwards_generic_target_lift.py').read_text();exec(compile(helper[helper.index('def exact('):helper.index('A=RF(po);')],'RF','exec'));xi,eta=pc.gens();allowed=[xi,eta,xi**2-4*eta,eta-xi+1,9*eta-2*xi**2-xi+1]
def strip(p):
 for f in allowed:
  while p.total_degree()>0:
   q,r=divmod(p,f)
   if r:break
   p=q
 return p/p.leading_coefficient()
def rf(r):return RF(fmpq_mpoly(r['numerator'],pc),fmpq_mpoly(r['denominator'],pc))
a,b=[[rf(r)for r in s['rational_coordinates']]for s in ss];k,l=40,48;det=a[k].mul(b[l]).add(a[l].mul(b[k]),True);assert det.n;print('FRAME_DETERMINANT','n_degree',det.n.total_degree(),'d_degree',det.d.total_degree(),flush=True);records=[]
for j,t in enumerate(ts):
 c=[rf(r)for r in t['rational_weights']];qa=c[k].mul(b[l]).add(c[l].mul(b[k]),True).div(det);qb=a[k].mul(c[l]).add(a[l].mul(c[k]),True).div(det);weights=[qa if i==k else qb if i==l else c[i].add(qa.mul(a[i]),True).add(qb.mul(b[i]),True)for i in range(49)];D=po
 for r in weights:D=exact(D,D.gcd(r.d))*r.d;D=D/D.leading_coefficient()
 N=[exact(D,r.d)*r.n for r in weights];H=strip(D)
 for i in range(49):assert not ((RF(pz)if i in [k,l]else weights[i]).add(qa.mul(a[i])).add(qb.mul(b[i])).add(c[i],True)).n
 record={'replacement_old_local_indices':[k,l],'new_source_pool_indices':[62,83],'target':j,'common_denominator_D':str(D),'nonunit_multiplier_H':str(H),'cleared_weights':[str(n)for n in N],'rational_weights':[r.record()for r in weights],'scalar_conversion_all_49_checked':True};Path('work/3239_two_source_frame_target_'+str(j)+'.json').write_text(json.dumps(record,indent=2)+'\n');records.append({'j':j,'D_degree':int(D.total_degree()),'H_degree':int(H.total_degree()),'H_terms':len(H)});print('TWO_SOURCE_FRAME',records[-1],time.monotonic()-start,flush=True)
Path('work/3239_two_source_frame_summary.json').write_text(json.dumps({'records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
