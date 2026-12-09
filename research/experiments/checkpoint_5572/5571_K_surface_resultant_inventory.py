from pathlib import Path
import json,time,sys,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
st=time.monotonic();lit=json.load(open('work/5570_K_surface_second_localization.json'));ctx=fmpq_mpoly_ctx.get(('u','k'));u,k=ctx.gens();pure=[fmpq_mpoly(s,ctx)for s in lit['allowed_factors_with_closed_vertical_parents']if fmpq_mpoly(s,ctx).degrees()[0]<=0]
def uni(pp):
 assert pp.degrees()[0]<=0
 return fmpq_poly([pp.to_dict().get((0,j),0)for j in range(max(0,int(pp.degrees()[1]))+1)])
def mp(pp):return ctx.from_dict({(0,j):co for j,co in enumerate(pp.coeffs())if co})
allowed=[uni(p)for p in pure];records=[];qpool={};budget=int(sys.argv[1])if len(sys.argv)>1 else 48
for fi,c in enumerate(lit['coverage']):
 f=fmpq_mpoly(c['f'],ctx)
 for gi,gs in enumerate(c['g_factors']):
  if len(records)>=budget:break
  g=fmpq_mpoly(gs,ctx);r=f.resultant(g,0);assert r;rr=uni(r);co,fs=rr.factor();back=fmpq_poly([co]);factors=[]
  for q,e in fs:
   back*=q**e
   if q.degree()<=0:continue
   q=q/q.leading_coefficient();excluded=any(not divmod(a,q)[1]for a in allowed);qm=mp(q);ff=f%qm;gg=g%qm;assert ff and gg
   while not divmod(ff,u)[1]:ff=ff//u
   while not divmod(gg,u)[1]:gg=gg//u
   no_finite_root=ff.degrees()[0]<=0 or gg.degrees()[0]<=0
   key=tuple(map(str,q.coeffs()));qid=hashlib.sha256('|'.join(key).encode()).hexdigest()[:20]
   if not excluded and not no_finite_root:qpool[qid]={'q':list(key),'degree':q.degree()}
   factors.append({'q_id':qid,'degree':q.degree(),'multiplicity':int(e),'excluded_k_parameter':excluded,'no_finite_u_root_by_degree_drop':no_finite_root,'q':list(key)if excluded or no_finite_root else None})
  assert back==rr
  rec={'f_index':fi,'g_index':gi,'alternate_model':c['alternate_model'],'resultant_degree':rr.degree(),'factors':factors};records.append(rec)
  Path('work/5571_K_surface_resultant_inventory.json').write_text(json.dumps({'status':'EXACT_RESULTANT_PREFIX_NOT_YET_CLOSED_FIBER_SATURATION','expected_pairs':lit['pair_count'],'completed_pairs':len(records),'records':records,'q_pool':qpool,'seconds':time.monotonic()-st},indent=2)+'\n');print('EXACT_SURFACE_RESULTANT',len(records),fi,gi,'degree',rr.degree(),'pending_q',len(qpool),'max_q_degree',max([q['degree']for q in qpool.values()]+[0]),time.monotonic()-st,flush=True)
 if len(records)>=budget:break
