from pathlib import Path
import pickle,json,itertools,time
from flint import nmod_mpoly_ctx,nmod_mpoly,nmod_mat,fmpq_mpoly_ctx,fmpq_mpoly,ctx as fc
st=time.monotonic();p=1009;point=(2,3,7);D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));par=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));ctx=nmod_mpoly_ctx.get(tuple('v'+str(i)for i in range(12)),p,ordering='lex');v=ctx.gens();zero=ctx.constant(0);src=nmod_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'),p,ordering='lex');Q=[nmod_mpoly(q,src).compose(*v,*(ctx.constant(a)for a in point))for q in D['known_six_quadrics']+[a['quadric']for a in D['records']]+[D['reflected_quadric']]];cache=pickle.load(open('work/3592_exact_QQ_raw_Pf_cache.pickle','rb'))
def ev(dic):
 out={}
 for vk,vals in dic.items():
  c=sum(num*pow(den,-1,p)*pow(point[0],pk&255,p)*pow(point[1],(pk>>8)&255,p)*pow(point[2],(pk>>16)&255,p)for pk,num,den in vals)%p
  if c:out[tuple((vk>>(4*j))&15 for j in range(12))]=c
 return ctx.from_dict(out)
Pf=[ev(q)for q in cache['pfs']];P=ev(cache['P']);L=[sum((nmod_mpoly(c,src).compose(*v,*(ctx.constant(a)for a in point))*v[j]for j,c in enumerate(row)),zero)for row in par['linear_rows']];qmons=list(itertools.combinations_with_replacement(range(12),2));new=[q*v[a]*v[b]for q in Q for a,b in qmons];targets=[P*l for l in L];allcols=Pf+new+targets;mons=sorted(set(m for q in allcols for m in q.monoms()));where={m:i for i,m in enumerate(mons)};A=nmod_mat(len(mons),len(allcols),p)
for j,q in enumerate(allcols):
 for m,c in q.to_dict().items():A[where[m],j]=int(c)
fc.threads=3;r0=nmod_mat([[int(A[i,j])for j in range(len(Pf)+len(new))]for i in range(A.nrows())],p).rank();r1=A.rank();R={'status':'GF_POINT_ONLY_NOT_GENERIC_NECESSITY','prime':p,'point':point,'rows':len(mons),'sources_rawPf':len(Pf),'sources_knownQ_times_V2':len(new),'rank_sources':r0,'rank_augmented_three_PL':r1,'all_PL_member':r0==r1,'seconds':time.monotonic()-st};Path('work/3637_bootstrap_linear_numeric_report.json').write_text(json.dumps(R,indent=2)+'\n');print(R,flush=True)
