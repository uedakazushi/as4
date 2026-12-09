from pathlib import Path
import json,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,fmpq_mat
st=time.monotonic()
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_generic_family_isomorphism.py').read_text();s=s.split('# The projective reflection denominator')[0];s=s.replace("ROOT=Path(__file__).resolve().parents[1]","ROOT=Path.cwd()")
exec(compile(s,'permanent633prefix','exec'))
pc=ctx;tc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'),ordering='lex');g=tc.gens();vv=g[:12];xx,yy,tt=g[12:];zz=tc.constant(0)
Tv=[sum((fmpq_mpoly(str(c),tc)*vv[k]for k,c in enumerate(row)if c),zz)for row in T]
K=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics.json'));orig=[fmpq_mpoly(K['records'][i]['quadric'],tc)for i in K['independent_record_indices']];ref=[q.compose(*Tv,yy,xx,tt)for q in orig]
assert all(q.compose(*Tv,yy,xx,tt)==r for q,r in zip(ref,orig))
mons=[(i,j)for i in range(12)for j in range(i,12)]
def vec(q):
 dic={}
 for m,c in q.to_dict().items():
  vm=m[:12];ev=int(c) if False else c*2**m[12]*3**m[13]*7**m[14];dic[vm]=dic.get(vm,fmpq(0))+ev
 return [dic.get(tuple(int(a==i)+int(a==j)for a in range(12)),fmpq(0))for i,j in mons]
rank=fmpq_mat([vec(q)for q in orig+ref]).rank();print('EXACT_REFLECTED_QUADRIC_RANK',rank,flush=True)
report={'status':'EXACT_QQ_REFLECTION_CLOSURE_DISCOVERY','rank_at_2_3_7':rank,'original':[str(q)for q in orig],'reflected':[str(q)for q in ref],'reflection_T':[[str(c)for c in row]for row in T],'terms':[len(q)for q in orig+ref],'degrees':[max(sum(m[12:])for m in q.monoms())for q in orig+ref],'seconds':time.monotonic()-st}
Path('work/3555_reflected_quadric_report.json').write_text(json.dumps(report,indent=2,default=int)+'\n');print({k:v for k,v in report.items()if k not in ['original','reflected','reflection_T']},flush=True)
