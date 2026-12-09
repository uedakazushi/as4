"""Exclude the curvilinear-three containing-d flag at[0:1:0],zero residual."""
import json
from pathlib import Path
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'curv3_flag_b_eps0');v=D['symbols']
script='ring r=0,('+','.join(map(str,v))+',h),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in D['generators'])+',h*('+str(D['pfaffian']).replace('**','^')+')-1;\nideal G=slimgb(J);if(reduce(poly(1),G)!=1){ERROR("Nonunit control");}ideal T=v4,v0^2;ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("CURV3_FLAG_B0_EXACT_PASS");quit;\n'
report=replay(script,'global_growth_targets',subdir='finite_three_curv_flag_b0_elimination',marker='CURV3_FLAG_B0_EXACT_PASS');C=D['matrix'].subs({v[0]:0,v[4]:0});assert all(co==0 for co in C[6,:]);image=D['frame']*C;assert all(image[j,k]==0 for j in(0,1,4)for k in range(12))
certificate={'status':'PASS','scope':'All scalar +/-iI,c0 candidates for U=<ac-b²,bc,c²,ad,cd,d²> excluded.','exact_replay':report,'necessary_conditions':['v4=0','v0²=0,hencev0=0 at every field point'],'quotient_obstruction':'Kab entire rowzero;atc=d0all relations project tokb²;exponential quotient k<a,b>/(b²).','limitations':['Other curvilinear flags andglobal classification remain open;independent audit pending.']}
(ROOT/'certificates/scalar_quarter_finite_three_curv_flag_b0_excluded_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS:curvilinear flagb0 all candidates excluded by exact radical necessity andexponential quotient')
