from pathlib import Path
import json,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly
ip=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_zero_plane_generic_complete.json'));D=json.load(open(ip['family_input']));ctx=fmpq_mpoly_ctx.get(('x','y','t'));a=[0,1,1,2,0,2,2,0,1,1,2,0];frame=[1,2,0,0,1,2,1,1,2,2,0,0];shifts=set();counts=0
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 for k,p in enumerate(row):
  for ex,c in fmpq_mpoly(p,ctx).to_dict().items():
   if ex[2]:continue
   shifts.add((ex[0]+2*ex[1]+a[k]-frame[i]-frame[j])%3);counts+=1
print('C_SHIFTS',shifts,'terms',counts)
L=[]
for row in D['linear_rows']:
 weights={int((ex[0]+2*ex[1]+a[k])%3)for k,p in enumerate(row)for ex,c in fmpq_mpoly(p,ctx).to_dict().items()if not ex[2]};L.append(sorted(weights))
print('L_WEIGHTS',L)
assert len(shifts)==1 and L==[[0],[1],[2]]
report={'status':'PASS_LITERAL_ALL_TZERO_MU3_COVARIANCE_WEIGHTS','parameter_weights':[1,2,0],'V_weights':a,'Gaussian_frame_weights':frame,'C_common_shift':int(next(iter(shifts))),'original_C_coefficient_terms_checked':counts,'linear_weights':[0,1,2]};Path('work/4568_diagonal_mu3_covariance.json').write_text(json.dumps(report,indent=2)+'\n')
