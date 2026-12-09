"""Exclude both remaining square-zero length-three flags;complements were excluded."""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
ROOT=Path(__file__).resolve().parents[1];reports=[]
for name,indices in(('fat3_flag_b_eps0',(4,)),('fat3_flag_b_eps1',(5,8))):
    D=build_model(True,name);v=D['symbols'];targets=[v[j]for j in indices]
    script='ring r=0,('+','.join(map(str,v))+',h),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in D['generators'])+',h*('+str(D['pfaffian']).replace('**','^')+')-1;\nideal G=slimgb(J);if(reduce(poly(1),G)!=1){ERROR("Nonunit control");}ideal T='+','.join(map(str,targets))+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("FAT3_FLAGS_EXACT_PASS");quit;\n'
    report=replay(script,name,subdir='finite_three_squarezero_flags_elimination',marker='FAT3_FLAGS_EXACT_PASS');report['necessary_zero_coordinates']=list(indices);report['full_kernel_dimension']=15
    C=D['matrix'].subs({v[j]:0 for j in indices});assert all(co==0 for co in C[6,:]);image=D['frame']*C;assert all(image[j,k]==0 for j in(0,1,4)for k in range(12));reports.append(report)
certificate={'status':'PASS','scope':'All scalar +/-iI,c0 candidates with finite square-zero length-three base excluded:two complements by prior theorem,two containing-d flags by new exact growth obstruction.','new_exact_replays':reports,'uniform_growth_quotient':'A surjects to k<a,b>/(b²);2^m distinct words oflength2m using blocks aa,ba.','dependencies':['scalar_quarter_finite_three_complement_kernels_certificate.json','scalar_quarter_finite_three_projection_geometry_certificate.json'],'limitations':['Other finite-three base types,independent audit,andglobal classification remain open.']}
(ROOT/'certificates/scalar_quarter_finite_three_squarezero_complete_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS:all finite square-zero length-three projections excluded,including both remaining flags')
