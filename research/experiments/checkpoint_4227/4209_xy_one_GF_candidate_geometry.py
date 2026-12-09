"""Prepare finite-field diagnostic ideals; no characteristic-zero conclusion."""
from pathlib import Path
import json
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_global_split_linear_kernel.py').read_text();s=s[:s.index('# v4 is')];s=s.replace("point=inp['point']","point=[2,505,0]");exec(compile(s,'fresh_xy_one_GF_geometry','exec'))
P=pf(tuple(range(6)));source=Q+Pf
for name,chart in [('v11_one','u8-1'),('v11_zero','u8')]:
 lines=['ring r='+str(p)+',(z,'+','.join('u'+str(j)for j in range(9))+'),dp;','short=0;','option(redSB);','ideal I='+','.join('('+str(q)+')'for q in source)+','+chart+',z*('+str(P)+')-1;','ideal G=std(I);','print("XY_ONE_'+name+'_DIM="+string(dim(G)));','print("XY_ONE_'+name+'_VDIM="+string(vdim(G)));','print("XY_ONE_'+name+'_GENERATORS="+string(size(G)));','print(G);','print("XY_ONE_GF_GEOMETRY_DONE");','quit;'];Path('work/4209_xy_one_'+name+'.sing').write_text('\n'.join(lines)+'\n')
Path('work/4209_xy_one_GF_candidate_geometry.json').write_text(json.dumps({'status':'PREPARED_GF_DIAGNOSTIC_ONLY','prime':p,'point':point,'sources':'15 necessary quadrics plus all 495 original border Pfaffians, after exact threeL split','charts':['v11=1 with zP=1','v11=0 affine cone with zP=1'],'limitation':'No GB computation performed by this preparation script; no AS, characteristic-zero, generic dimension, or exhaustion assertion.'},indent=2)+'\n')
print('PREPARED_GF_XY_ONE_CANDIDATE_IDEALS',p,point)
