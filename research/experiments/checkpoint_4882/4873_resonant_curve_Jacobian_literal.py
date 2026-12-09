"""Find and verify literal QQ polynomial ideal containments for singular points."""
from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mat
st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('x','y'));x,y=ctx.gens();G=8*x**3-x*x*y*y-70*x*y+8*y**3+343;gens=[G,24*x*x-2*x*y*y-70*y,24*y*y-2*x*x*y-70*x];targets=[x-y*y/7,y**3-343]
for degree in range(4,11):
 mons=[(a,b)for a in range(degree+1)for b in range(degree+1-a)];columns=[];labels=[]
 for j,g in enumerate(gens):
  d=max(sum(e)for e in g.to_dict())
  for a in range(degree-d+1):
   for b in range(degree-d+1-a):columns.append((g*x**a*y**b).to_dict());labels.append((j,a,b))
 n=len(columns);R,rank=fmpq_mat([[col.get(e,0)for col in columns]+[q.to_dict().get(e,0)for q in targets]for e in mons]).rref();solutions=[[0]*n for k in targets];bad=False
 for i in range(rank):
  pivot=next(j for j in range(n+2)if R[i,j])
  if pivot>=n:bad=True;break
  for k in range(2):solutions[k][pivot]=R[i,n+k]
 if bad:continue
 records=[]
 for target,solution in zip(targets,solutions):
  multipliers=[ctx.constant(0)for g in gens]
  for (j,a,b),c in zip(labels,solution):multipliers[j]+=c*x**a*y**b
  assert sum((a*g for a,g in zip(multipliers,gens)),ctx.constant(0))==target
  records.append({'target':str(target),'multipliers_against_G_Gx_Gy':[str(q)for q in multipliers]})
 break
else:raise AssertionError('NO_BOUNDED_JACOBIAN_MEMBERSHIP_FOUND')
reverse=[]
for g in gens:
 rest=g.compose(y*y/7,y);a=(g-rest)//targets[0];b=rest//targets[1];assert a*targets[0]+b*targets[1]==g;reverse.append({'source':str(g),'multipliers_against_x_minus_y2_over7_and_y3_minus343':[str(a),str(b)]})
result={'status':'PASS_LITERAL_BOTH_CONTAINMENTS_JACOBIAN_IDEAL_EXACTLY_THREE_REDUCED_POINTS','degree_bound_used':degree,'original_generators':[str(q)for q in gens],'singular_point_generators':[str(q)for q in targets],'forward_memberships':records,'reverse_memberships':reverse,'seconds':time.monotonic()-st};Path('work/4873_resonant_curve_Jacobian_ideal_literal.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],degree,result['seconds'],flush=True)
