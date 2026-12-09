from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();r=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'));pairs=list(itertools.combinations(range(12),2));weights=[2,1,0,0,2,1,2,2,1,1,0,0];free=r['compact_free_rows'];vw=[(weights[pairs[j][0]]+weights[pairs[j][1]])%3 for j in free];count=0
for j,row in enumerate(r['global_kernel_numerator']):
 target=(weights[pairs[j][0]]+weights[pairs[j][1]])%3
 for k,s in enumerate(row):
  for ex,c in fmpq_mpoly(s,pc).to_dict().items():
   if ex[2]:continue
   assert (2*ex[0]+ex[1]+vw[k])%3==target,('MU3_KERNEL_COVARIANCE_FAILURE',j,k,ex);count+=1
lw=[]
for i,row in enumerate(r['linear_rows']):
 ww=set()
 for k,s in enumerate(row):
  for ex,c in fmpq_mpoly(s,pc).to_dict().items():
   if not ex[2]:ww.add(int(2*ex[0]+ex[1]+vw[k])%3)
 assert len(ww)==1;lw.append(next(iter(ww)))
assert lw==[0,2,1] and sum(weights[:6])%3==0
report={'status':'PASS_UNIVERSAL_TZERO_MU3_ORIGINAL_KERNEL_P_AND_THREE_LINEAR_COVARIANCE','generator_change':'diag(1,r^2,r^2,r), r^3=1','parameters':'x maps r^2*x,y maps r*y,t=0','frame_weights_mod3':weights,'original_kernel_v_weights_mod3':vw,'linear_weights_mod3':lw,'all_nonzero_tzero_kernel_coefficients_checked':count,'P_weight_mod3':sum(weights[:6])%3,'exact_covariance':'N(r^2x,ry,0)diag(r^vw) = diag(r^(wi+wj))N(x,y,0); L_i(r^2x,ry,0)diag(r^vw)=r^lwi L_i(x,y,0)','diagonal_reduction':'If x^3=y^3 andxy!=0, choose r=x/y (r^3=1), then r^2*x=r*y. OriginalPunit/rank condition andthreeL vanishing are preserved.','seconds':time.monotonic()-st};Path('work/4804_tzero_mu3_covariance.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],vw,lw,report['seconds'],flush=True)
