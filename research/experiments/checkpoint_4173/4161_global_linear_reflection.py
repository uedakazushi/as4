from pathlib import Path
import json,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();C=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=C.gens();Z=C.constant(0);O=C.constant(1);D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));q=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));J=json.load(open(q['parent_six_input']));L=[[fmpq_mpoly(ss,C)for ss in row]for row in D['linear_rows']];T=[[fmpq_mpoly(ss,C)for ss in row]for row in J['reflection_T']];G=[[Z]*3 for _ in range(12)];G[0][0]=-O/2;G[2][0]=x/2;G[7][0]=O/4;G[2][1]=3*O/2;G[10][2]=O
for swapped in [False,True]:
 R=[[sum(((L[i][j].compose(y,x,t)if swapped else L[i][j])*T[j][k]for j in range(12)),Z)for k in range(12)]for i in range(3)];A=[[sum((R[i][k]*G[k][j]for k in range(12)),Z)for j in range(3)]for i in range(3)];reconstructed=[[sum((A[i][j]*L[j][k]for j in range(3)),Z)for k in range(12)]for i in range(3)];ok=R==reconstructed;print('GLOBAL_REFLECTION_L_MODULE',swapped,ok,[[str(v)for v in row]for row in A],flush=True)
 if swapped and ok:Path('work/4161_global_linear_reflection.json').write_text(json.dumps({'status':'EXACT_QQ_X_Y_T_LINEAR_MODULE_REFLECTION','matrix':[[str(v)for v in row]for row in A],'seconds':time.monotonic()-st},indent=2)+'\n')
