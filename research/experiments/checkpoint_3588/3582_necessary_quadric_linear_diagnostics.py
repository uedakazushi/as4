from pathlib import Path
import json,itertools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
st=time.monotonic();D=json.load(open('work/3576_necessary_quadric_pool.json'));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),ordering='lex');g=ctx.gens();z=ctx.constant(0);quads=[fmpq_mpoly(s,ctx)for s in D['selected_quadrics']]
for w in range(6):
 p=Path('work/3580_raw_D1_allQ_T6_weight'+str(w)+'_QQ_replay.json')
 if p.exists():quads.extend(fmpq_mpoly(r['quadric'],ctx)for r in json.loads(p.read_text())['records'])
fam=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));L=[sum((fmpq_mpoly(s,ctx)*g[j]for j,s in enumerate(row)if s!='0'),z)for row in fam['linear_rows']];qmons=list(itertools.combinations_with_replacement(range(12),2))
def vec(q):
 d=q.compose(*g[:12],ctx.constant(2),ctx.constant(3),ctx.constant(7)).to_dict();return [d.get(tuple(int(k==a)+int(k==b)for k in range(12))+(0,0,0),fmpq(0))for a,b in qmons]
rows=[vec(q)for q in quads];r=fmpq_mat(rows).rank();joins=[]
for l in L:joins.append(fmpq_mat(rows+[vec(l*g[11])]).rank())
qrank=[]
for i,q in enumerate(quads):
 vv=vec(q);M=fmpq_mat(12,12)
 for c,(a,b)in zip(vv,qmons):M[a,b]=c if a==b else c/2;M[b,a]=M[a,b]
 qrank.append(M.rank())
R={'status':'EXACT_QQ_POINT_DIAGNOSTIC_ONLY','point':[2,3,7],'pooled_quadric_rank':r,'individual_L_v11_join_ranks':joins,'quadric_matrix_ranks':qrank,'seconds':time.monotonic()-st};Path('work/3582_linear_diagnostics_report.json').write_text(json.dumps(R,indent=2)+'\n');print(R,flush=True)
