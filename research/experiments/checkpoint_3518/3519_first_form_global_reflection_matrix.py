from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
import sys
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));ctx=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');x,y,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);N=[[fmpq_mpoly(c,ctx)for c in row]for row in D['global_kernel_numerator']];B=[[zero for _ in range(12)]for _ in range(12)]
for source,target,scale in [(0,3,1),(1,1,1),(2,4,-1),(3,0,1),(4,2,-1),(5,5,1),(6,11,-1),(7,10,-1),(8,8,-1),(9,9,-1),(10,7,-1),(11,6,-1)]:B[target][source]=ctx.constant(scale)
B[4][5]=x;B[2][5]=y
transformed=[]
for col in range(12):
 C=[[zero for j in range(12)]for i in range(12)]
 for row,(i,j)in enumerate(PAIRS):C[i][j]=N[row][col];C[j][i]=-C[i][j]
 CC=[[sum((B[i][k]*C[k][l]*B[j][l]for k in range(12)for l in range(12)if B[i][k]and B[j][l]and C[k][l]),zero)for j in range(12)]for i in range(12)];transformed.append([CC[i][j]for i,j in PAIRS])
T=[[transformed[col][row]for col in range(12)]for row in D['compact_free_rows']];NT=[[q.compose(y,x,t)for q in row]for row in N]
assert all(sum((NT[row][j]*T[j][col]for j in range(12)),zero)==transformed[col][row]for row in range(66)for col in range(12))
assert all(sum((T[i][k].compose(y,x,t)*T[k][j]for k in range(12)),zero)==(one if i==j else zero)for i in range(12)for j in range(12))
report={'status':'PASS_EXACT_GLOBAL_REFLECTION_FRAME_KERNEL_CONGRUENCE_AND_INVOLUTION','frame_matrix':[[str(q)for q in row]for row in B],'compact_matrix':[[str(q)for q in row]for row in T],'kernel_congruence_QQ_identities':792,'involution_QQ_identities':144,'seconds':time.monotonic()-st};Path('work/3519_global_reflection_matrix.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
for j in [4,5,11]:print('RAW_ACTION_ROW',j,[(k,str(c))for k,c in enumerate(T[j])if c],flush=True)
