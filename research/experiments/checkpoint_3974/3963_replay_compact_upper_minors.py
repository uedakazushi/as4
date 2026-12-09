from pathlib import Path
import json,itertools,time
from flint import nmod_mat
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_global_split_linear_kernel.py').read_text();s=s[:s.index('# v4 is')];exec(compile(s,'fresh_globalunit_conditional_GF_source','exec'));st=time.monotonic();R=json.loads(Path('work/3944_compact_global_cost.json').read_text());sel=R['selected_Pf_indices'];src=[q*u[i]*u[j]for q in Q for i in range(9)for j in range(i,9)]+[Pf[j]for j in sel];ds=[a.to_dict()for a in src];mons=[]
for tup in itertools.combinations_with_replacement(range(9),4):
 ee=[0]*9
 for j in tup:ee[j]+=1
 mons.append(tuple(ee))
rr=R['M4_minor_rows'];cc=R['M4_minor_source_columns'];det=int(nmod_mat([[int(ds[j].get(mons[i],0))for j in cc]for i in rr],p).det());assert det==R['M4_minor_determinant']==550;bv=list(u);bv[8]=zero;bQ=[q.compose(*bv)for q in Q];bP=[Pf[j].compose(*bv)for j in sel];bsrc=[q*u[i]*u[j]for q in bQ for i in range(8)for j in range(i,8)]+bP;bd=[a.to_dict()for a in bsrc];bm=[]
for tup in itertools.combinations_with_replacement(range(8),4):
 ee=[0]*9
 for j in tup:ee[j]+=1
 bm.append(tuple(ee))
bc=R['v11_boundary_minor_source_columns'];bdet=int(nmod_mat([[int(bd[j].get(m,0))for j in bc]for m in bm],p).det());assert bdet==R['v11_boundary_minor_determinant']==311;print('FRESH_COMPACT_POSITIVE_MINORS_471_550_BOUNDARY330_311_PASS',time.monotonic()-st,flush=True)
