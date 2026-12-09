from pathlib import Path
import json,gzip,pickle,sys,time,hashlib
sys.path.insert(0,'work')
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from importlib import import_module
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');pz=pc.constant(0);po=pc.constant(1);ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');codec=import_module('2977_native_polynomial_binary');native=[];records=[]
with gzip.open('work/3140_small594_native_projection.binary.gz','rb')as st:
 header=pickle.load(st)
 for i in range(header['source_count']+header['target_count']):packed,x,e,loc=pickle.load(st);p=codec.unpack_polynomial(packed,ctx);native.append(p);records.append({'polynomial':str(p),'xi_shift':x,'eta_shift':e,'localized_parameter_shifts':list(loc)})
 assert pickle.load(st)['complete']
with gzip.open('work/3269_project_one_new_C21_block.binary.gz','rb')as st:
 blockmeta=pickle.load(st)
 for j in range(12):
  packed,x,e,loc=pickle.load(st)
  if j==9:
   p=codec.unpack_polynomial(packed,ctx);native.append(p);records.append({'polynomial':str(p),'xi_shift':x,'eta_shift':e,'localized_parameter_shifts':list(loc)})
 assert pickle.load(st)['complete']
with gzip.open('work/3195_portable_generic_prefix_and_projection_witness.json.gz','rt')as st:pw=json.load(st)
meta=json.loads(Path('work/3194_two_parameter_coefficient_completion.json').read_text());selected=meta['initial_selected_source_indices'];assert selected==pw['initial_selected_source_indices'];nodes=meta['DAG'];mons=[tuple(n['pivot'])for n in nodes];assert len(mons)==len(set(mons))==49;where={m:i for i,m in enumerate(mons)}
for i in selected:assert str(native[i])==pw['expected_projected_sources'][str(i)]['polynomial']
helper=Path('work/3200_backwards_generic_target_lift.py').read_text();exec(compile(helper[helper.index('def exact('):helper.index('A=RF(po);')],'parameter_RF_arithmetic','exec'))
def coefficients(p,only_pivots=False):
 dd={}
 for m,c in p.to_dict().items():
  if only_pivots and m[:12]not in where:continue
  dd.setdefault(m[:12],{})[m[-2:]]=c
 return {m:pc.from_dict(v)for m,v in dd.items()}
initial=[]
for i,C in zip(selected,meta['initial_source_contents']):
 d=coefficients(native[i],True);content=fmpq_mpoly(C,pc);initial.append([exact(d.get(m,pz),content)for m in mons])
active=set(range(49));pivotrows=[]
for step,n in enumerate(nodes):
 i=n['source'];assert i in active;br=initial[i];pivot=fmpq_mpoly(n['pivot_polynomial'],pc);assert br[step]==pivot and all(not p for p in br[:step]);active.remove(i);pivotrows.append(br[:])
 for r in n['source_updates']:
  j=r['row'];c=fmpq_mpoly(r['pivot_coefficient'],pc);content=fmpq_mpoly(r['removed_content'],pc);assert initial[j][step]==c
  initial[j]=[pz if k<=step else exact(pivot*initial[j][k]-c*br[k],content)for k in range(49)]
print('EXACT_49_COLUMN_TRIANGULAR_PIVOT_ROWS_RECONSTRUCTED',time.monotonic()-start,flush=True)
newindex=97;rhsd=coefficients(native[newindex],True);rhs=[RF(rhsd.get(m,pz))for m in mons];alphas=[]
for step,br in enumerate(pivotrows):
 a=rhs[step].div(RF(br[step]));alphas.append(a);rhs[step]=RF(pz)
 if a.n:
  for k in range(step+1,49):
   if br[k]:rhs[k]=rhs[k].add(a.mul(RF(br[k])),True)
 if step%10==0:print('C21V9_TRIANGULAR_RF_SOLVED',step,time.monotonic()-start,flush=True)
B=[RF(pz)for i in range(49)]
for step in range(48,-1,-1):
 n=nodes[step];i=n['source'];assert not B[i].n;acc=alphas[step];pivot=fmpq_mpoly(n['pivot_polynomial'],pc)
 for r in n['source_updates']:
  j=r['row'];old=B[j]
  if not old.n:continue
  c=fmpq_mpoly(r['pivot_coefficient'],pc);content=fmpq_mpoly(r['removed_content'],pc);B[j]=old.mul(RF(pivot,content));acc=acc.add(old.mul(RF(c,content)),True)
 B[i]=acc
weights=[b.div(RF(fmpq_mpoly(C,pc)))for b,C in zip(B,meta['initial_source_contents'])];D=po
for r in weights:D=exact(D,D.gcd(r.d))*r.d;D=D/D.leading_coefficient()
cleared=[exact(D,r.d)*r.n for r in weights];newrow=coefficients(native[newindex]);answer={m:-D*c for m,c in newrow.items()}
for i,c in zip(selected,cleared):
 if not c:continue
 for m,p in coefficients(native[i]).items():answer[m]=answer.get(m,pz)+c*p
assert all(not p for p in answer.values())
report={'status':'FULL_NATIVE_QQ_NEW_NECESSARY_C21V9_COORDINATES_PASS','discovery_record_index':newindex,'source_descriptor':{'kind':'proven_C49_times_variable','C49_index':21,'variable':9},'new_projected_record':records[newindex],'old_source_pool_indices':selected,'common_denominator_D':str(D),'rational_coordinates':[r.record()for r in weights],'cleared_coordinates':[str(p)for p in cleared],'full_compact_coefficients_checked':len(answer),'only_pivot_columns_used_for_solve':49,'full_coefficient_identity_verified':True,'seconds':time.monotonic()-start};Path('work/3276_exact_C21v9_coordinates.json').write_text(json.dumps(report,indent=2,default=int)+'\n');print(report['status'],'Ddegree',D.total_degree(),time.monotonic()-start,flush=True)
