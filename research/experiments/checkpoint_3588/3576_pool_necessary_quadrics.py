from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat,fmpq
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),ordering='lex');g=ctx.gens();K=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics.json'));J=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));known=[K['records'][j]['quadric']for j in K['independent_record_indices']]+J['new_quadrics'];quads=known[:];records=[]
for w in range(6):
 path=Path('work/3573_raw_D1_allQ_T4_weight'+str(w)+'_QQ_replay.json')
 if not path.exists():continue
 D=json.loads(path.read_text());assert D['identity_count']==len(D['records'])
 for rec in D['records']:quads.append(rec['quadric']);records.append({'weight':w,**rec})
mons=list(itertools.combinations_with_replacement(range(12),2));rows=[];ids=[];vecs=[]
for i,s in enumerate(quads):
 q=fmpq_mpoly(s,ctx);dic=q.compose(*g[:12],ctx.constant(2),ctx.constant(3),ctx.constant(7)).to_dict();row=[dic.get(tuple(int(k==a)+int(k==b)for k in range(12))+(0,0,0),fmpq(0))for a,b in mons];vecs.append(row)
 if fmpq_mat(rows+[row]).rank()>len(rows):rows.append(row);ids.append(i)
rawrank=fmpq_mat(vecs[6:]).rank()if records else 0
R={'status':'ACTUAL_QQ_NECESSARY_QUADRIC_POOL','known_quadrics':known,'records':records,'point':[2,3,7],'combined_point_rank':len(ids),'raw_witness_quadric_point_rank':rawrank,'selected_indices':ids,'selected_quadrics':[quads[i]for i in ids],'new_selected_indices':[i-6 for i in ids if i>=6],'seconds':time.monotonic()-st};Path('work/3576_necessary_quadric_pool.json').write_text(json.dumps(R,indent=2)+'\n');print({k:v for k,v in R.items()if k not in ['known_quadrics','records','selected_quadrics']},flush=True)
