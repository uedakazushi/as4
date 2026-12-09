from pathlib import Path
import json,itertools,functools,time,gzip,hashlib
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();family='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json';quad='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json';D=json.loads(Path(family).read_text());Qd=json.loads(Path(quad).read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));g=ctx.gens();v=g[:12];x,y,t=g[12:];zero=ctx.constant(0);one=ctx.constant(1);delta=x*y-t*t+one;free=[0,1,3,4,5,6,8,9,11];co=[[fmpq_mpoly(c,ctx)for c in row]for row in D['linear_rows']];sub=[v[j]if j in free else zero for j in range(12)];rest=sum((co[0][j]*v[j]for j in free if j!=0),zero);sub[7]=-(delta*v[0]+rest)/4;sub[0]=v[0]-2*sub[7];sub[2]=-fmpq(3,2)*sum((co[1][j]*sub[j]for j in range(12)if j!=2),zero);sub[10]=-sum((co[2][j]*sub[j]for j in range(12)if j!=10),zero);assert sub[0]+2*sub[7]==v[0]and all(not sum((c*vv for c,vv in zip(row,sub)),zero)for row in co)
C=[[zero]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 z=sum((fmpq_mpoly(c,ctx)*sub[k]for k,c in enumerate(row)if c!='0'),zero);C[i][j]=z;C[j][i]=-z
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
Q=[fmpq_mpoly(ss,ctx).compose(*sub,x,y,t)for ss in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]];sel=json.loads(Path('work/3944_compact_global_cost.json').read_text())['selected_Pf_indices'];ixs=list(itertools.combinations(range(12),8));Pf=[pf(ixs[j])for j in sel];P=pf(tuple(range(6)));old=json.loads(gzip.decompress(Path('work/3930_conditional_global_data.json.gz').read_bytes()));assert not old['congruence_delta_scaled_rows']
for j,q in enumerate(Q):assert q==(fmpq_mpoly(old['source'][45*j],ctx)//v[0]**2)*delta**old['Q_delta_factors_removed'][j]
for j,z in zip(sel,Pf):assert z==fmpq_mpoly(old['source'][675+j],ctx)*delta**old['Pf_delta_factors_removed'][j]
assert P==fmpq_mpoly(old['P'],ctx);rep={'scope':'Fresh literal QQ[x,y,t] original compact49 sources after allclosed unit3L kernel substitution. No cached source trusted: exact comparison retained as control.','family_input':family,'family_input_sha256':hashlib.sha256(Path(family).read_bytes()).hexdigest(),'quadric_input':quad,'quadric_input_sha256':hashlib.sha256(Path(quad).read_bytes()).hexdigest(),'free_indices':free,'substitution':list(map(str,sub)),'selected_Pf_indices':sel,'source':list(map(str,Q+Pf+[P])),'seconds':time.monotonic()-st};Path('work/3962_fresh_compact_sources.json.gz').write_bytes(gzip.compress(json.dumps(rep).encode(),mtime=0));print('FRESH_49_QQ_POLYNOMIAL_SOURCE_IDENTITIES_PASS',time.monotonic()-st,flush=True)
