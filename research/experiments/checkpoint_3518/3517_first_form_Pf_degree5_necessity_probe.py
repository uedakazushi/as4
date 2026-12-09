from pathlib import Path
source=Path('work/3513_first_form_original_Pf_linear_necessity_probe.py').read_text();exec(compile(source[:source.index('targets=[P*vj')],'original_firstI_all495Pf','exec'))
from flint import ctx as flint_context
flint_context.threads=3
sources=[q*vj for q in pfs for vj in v];Ls=[sum((ev(c)*v[k]for k,c in enumerate(row)),zero)for row in D['linear_rows']];targets=[P*L*v[11]for L in Ls];monoms=sorted(set(m for q in sources+targets for m in q.monoms()));where={m:i for i,m in enumerate(monoms)};A=nmod_mat(len(monoms),len(sources),p);B=nmod_mat(len(monoms),len(sources)+3,p)
for j,q in enumerate(sources):
 for m,c in q.to_dict().items():A[where[m],j]=int(c);B[where[m],j]=int(c)
for j,q in enumerate(targets):
 for m,c in q.to_dict().items():B[where[m],len(sources)+j]=int(c)
print('M5_MATRICES_READY','shape',A.nrows(),A.ncols(),'seconds',time.monotonic()-st,flush=True);r0=A.rank();print('M5_SOURCE_RANK',r0,'seconds',time.monotonic()-st,flush=True);r1=B.rank();report={'status':'GF_PF_LINEAR_TIMES_V11_DEGREE5_NECESSITY_PROBE_NOT_QQ_PROOF','prime':p,'parameter_point':at,'shape':[A.nrows(),A.ncols()],'source_rank':r0,'rank_with_three_P_L_v11_targets':r1,'all_three_targets_in_image':r0==r1,'seconds':time.monotonic()-st};Path('work/3517_degree5_linear_probe.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
