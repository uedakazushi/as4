from pathlib import Path
import json,itertools
from flint import fmpq_poly,fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
ctx=fmpq_mpoly_ctx.get(('k','tau'));A=[]
for row in json.load(open('work/6348_conditional_additional_L_input.json'))['forms']:
 out=[]
 for text in row['linear_coefficients']:
  dd={}
  for e,c in fmpq_mpoly(text,ctx).to_dict().items():dd[int(e[1])]=dd.get(int(e[1]),fmpq(0))+c*2**int(e[0])
  out.append(fmpq_poly([dd.get(i,0)for i in range(max(dd,default=-1)+1)]))
 A.append(out)
g=fmpq_poly([])
for cols in itertools.combinations(range(9),3):
 d=fmpq_poly([])
 for perm in itertools.permutations(range(3)):
  v=fmpq_poly([(-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3))])
  for i in range(3):v*=A[i][cols[perm[i]]]
  d+=v
 g=g.gcd(d)
g/=g.leading_coefficient();expected=fmpq_poly([-fmpq(6,7),1])**2;assert g==expected
M=fmpq_mat([[p(fmpq(6,7))for p in row]for row in A]);assert M.rank()==1 and M[0,7]==24
assert all(M[1,j]==fmpq(7,3)*M[0,j]and M[2,j]==fmpq(20,3)*M[0,j]for j in range(9))
report={'status':'PASS_ACTUAL_ADDITIONAL_A3_MATRIX_RANK3_EXCEPT_TAU6OVER7_WHERE_RANK1_WITH_EXPLICIT_PROPORTIONALITIES','all_three_by_three_minor_gcd_coefficients':list(map(str,g.coeffs())),'rank_drop_tau':'6/7','rank_at_drop':1,'A1_equals_A0_times':'7/3','A2_equals_A0_times':'20/3','A0_w7_coefficient':24,'scope':'This corrects the incorrect inference from a simplified generic RREF denominator to a closed fullsixkernel. Additionalrownecessity itself remains valid; closedASexclusion at this coefficient needs a separate argument.'};Path('work/6469_additional_A_rank_drop.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
