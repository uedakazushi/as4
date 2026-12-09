import sys
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_cas import replay
script='ring r=1009,(u,h,z),dp;module M=u*gen(1)+z*gen(2),z*gen(1), (h*u*(u+z)*(u+2*z)-z^4)*gen(1),(h*u*(u+z)*(u+2*z)-z^4)*gen(2);module G=std(M);matrix A=matrix(reduce(M,G));for(int j=1;j<=ncols(A);j++){for(int k=1;k<=nrows(A);k++){if(A[k,j]!=0){ERROR("Source");}}}vector v=reduce(z^8*gen(1),G);if(v!=0){ERROR("Target");}print("HOM_MODULE_CONTROL_PASS");quit;'
print(replay(script,'hom_module_control','scalar_quarter_Kronecker_samples_discovery','HOM_MODULE_CONTROL_PASS',timeout=10),flush=True)
