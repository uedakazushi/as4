from pathlib import Path
import json,itertools,functools,time
from flint import fmpq,fmpq_mat,fmpq_mpoly,fmpq_mpoly_ctx
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'))
import sys;sys.path.insert(0,'code');from scalar_quarter_fixed_projection_kernel import PAIRS
bc=fmpq_mpoly_ctx.get(('af','kk'),ordering='lex');af,kk=bc.gens();z=bc.constant(0);one=bc.constant(1);mods=[af**2-bc.constant(fmpq(7,178**2))*(-71+24*kk),kk**2+5]
def red(q):
 for m in mods:q=q%m
 return q
bf=3*(-17+7*kk)/178;V=[-6*af,(29+9*kk)/89,-12*af,(91-27*kk)/89,(-20+3*kk)/89,-2*af,-bf,af,bf,-2*af,-6*af,one]
pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');N0=[[fmpq_mpoly(c,pc).to_dict().get((0,0,0),fmpq(0))for c in row]for row in D['global_kernel_numerator']];C=[[z for _ in range(12)]for _ in range(12)];der=[[[fmpq(0)for _ in range(12)]for _ in range(12)]for _ in range(11)]
for row,(i,j)in enumerate(PAIRS):
 C[i][j]=red(sum((co*V[k]for k,co in enumerate(N0[row])),z));C[j][i]=-C[i][j]
 for k in range(11):der[k][i][j]=N0[row][k];der[k][j][i]=-N0[row][k]
@functools.cache
def pf(ix):
 if not ix:return one
 return red(sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z))
# Derivative by the Pfaffian cofactor formula, all 8-set polynomials.
sets=[tuple(range(6))+tail for tail in itertools.combinations(range(6,12),2)];J=[]
for ix in sets:
 assert not pf(ix)
 row=[]
 for k in range(11):
  q=z
  for a in range(8):
   for b in range(a+1,8):q+=(-1 if (a+b+1)%2 else 1)*der[k][ix[a]][ix[b]]*pf(ix[:a]+ix[a+1:b]+ix[b+1:])
  row.append(red(q))
 J.append(row)
# Find and verify an eleven-row minor by exact elimination in this etale algebra.
mons=list(itertools.product(range(2),range(2)));where={m:i for i,m in enumerate(mons)}
def unit_norm(q):
 M=fmpq_mat(4,4)
 for j,(a,b)in enumerate(mons):
  for m,c in red(q*af**a*kk**b).to_dict().items():M[where[m],j]=c
 return M.det()
def inv(q):
 M=fmpq_mat(4,4)
 for j,(a,b)in enumerate(mons):
  for m,c in red(q*af**a*kk**b).to_dict().items():M[where[m],j]=c
 b=fmpq_mat(4,1);b[where[(0,0)],0]=1;ans=M.solve(b);return sum((ans[i,0]*af**a*kk**b for i,(a,b)in enumerate(mons)),z)
A=[row[:]for row in J];chosen=list(range(15));det=one;piv=[]
for col in range(11):
 pick=next((i for i in range(col,15)if unit_norm(A[i][col])),None)
 if pick is None:break
 if pick!=col:A[col],A[pick]=A[pick],A[col];chosen[col],chosen[pick]=chosen[pick],chosen[col];det=-det
 pivot=A[col][col];det=red(det*pivot);pinv=inv(pivot);piv.append(chosen[col]);
 for i in range(col+1,15):
  if not A[i][col]:continue
  fac=red(A[i][col]*pinv)
  for j in range(col,11):A[i][j]=red(A[i][j]-fac*A[col][j])
print('ORIGINAL_CANDIDATE_JACOBIAN_SEED_RANK',len(piv),'seconds',time.monotonic()-st,flush=True)
report={'status':'EXACT_QQ_SEED_ORIGINAL_PF_JACOBIAN','rank':len(piv),'selected_pf_rows':piv,'selected_8sets':[sets[i]for i in piv],'minor_determinant':str(det),'minor_norm':str(unit_norm(det)),'seconds':time.monotonic()-st};Path('work/3566_original_Jacobian_seed_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
