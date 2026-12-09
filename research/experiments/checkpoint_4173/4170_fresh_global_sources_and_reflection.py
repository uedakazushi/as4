from pathlib import Path
import json,gzip,itertools,time
from flint import fmpq_mpoly
stt=time.monotonic();path=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics.py');source=path.read_text().split('P=pf')[0];ns={'__file__':str(path.resolve())};exec(compile(source,'fresh_global_N','exec'),ns);ctx=ns['ctx'];v=ns['v'];x,y,t=ns['x'],ns['y'],ns['t'];Z=ns['zero'];pf=ns['pf'];D=ns['model'];Qd=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));Q=[fmpq_mpoly(ss,ctx)for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];cache=json.loads(gzip.decompress(Path('work/3892_global_augmented_M4_data.json.gz').read_bytes()));pairs=list(itertools.combinations_with_replacement(range(12),2));pfsets=list(itertools.combinations(range(12),8))
for key,ss in enumerate(cache['source']):
 if key<1170:
  qi,mi=divmod(key,78);i,j=pairs[mi];q=Q[qi]*v[i]*v[j]
 else:q=pf(pfsets[key-1170])
 assert q==fmpq_mpoly(ss,ctx),('FRESH_GLOBAL_SOURCE_MISMATCH',key)
 if key%300==0:print('FRESH_GLOBAL_QQ_SOURCE_MATCH',key,time.monotonic()-stt,flush=True)
P=pf(tuple(range(6)));L=[sum((fmpq_mpoly(ss,ctx)*v[j]for j,ss in enumerate(row)),Z)for row in D['linear_rows']]
for j,ss in enumerate(cache['targets']):assert P*L[j]==fmpq_mpoly(ss,ctx)
J=json.load(open(Qd['parent_six_input']));T=[[fmpq_mpoly(ss,ctx)for ss in row]for row in J['reflection_T']];sub=[sum((c*q for c,q in zip(row,v)),Z)for row in T];PJ=P.compose(*sub,y,x,t);assert PJ==P
M=3*L[1]+x*L[0];assert M.compose(*sub,y,x,t)==-M;assert L[2].compose(*sub,y,x,t)==L[0]/2
report={'status':'PASS_FRESH_GLOBAL_N_Q15_ALL1665_M4_SOURCES_THREE_TARGETS_AND_REFLECTION','source_columns':1665,'target_columns':3,'reflection_principal_Pf_invariant':True,'reflection_L2':'L2(y,x,t,Jv)=L0(x,y,t,v)/2','anti_reflection_middle':'M=3L1+xL0; M(y,x,t,Jv)=-M(x,y,t,v)','middle_simplified':str(M),'seconds':time.monotonic()-stt};Path('work/4170_fresh_global_sources_and_reflection.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
