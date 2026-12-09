import sys
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_cas import replay
script='''ring r=0,(t),(c,dp);
matrix A[2][2];A[1,1]=t*(t-1);A[2,2]=t+1;
module M=A;module G=std(M);module T=[1,0],[0,1];
poly f=t*(t-1)*(t+1);module R=reduce(f*T,G);
for(int j=1;j<=ncols(R);j++){if(R[j]!=0){ERROR("Module membership");}}
print("UNIVARIATE_MODULE_CONTROL_PASS");quit;
'''
print(replay(script,'univariate_module_control','scalar_quarter_Kronecker_samples_discovery','UNIVARIATE_MODULE_CONTROL_PASS',timeout=30))
