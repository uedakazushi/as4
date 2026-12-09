import sys
sys.path.insert(0,'code')
from scalar_quarter_nonreduced_211_cas import replay
src='ring r=0,(s),dp;\nshort=0;\nmodule M=(s+1)*gen(1)+gen(2),gen(1)+(s-1)*gen(2);\nmodule T=gen(1);\nmodule A=modulo(T,M);\nmatrix AA=matrix(A);\nprint(AA);\npoly D=AA[1,1];\nmodule DT=D*T;\nmatrix L=lift(M,DT);\nmatrix MM[2][2]=M;\nmatrix TT[2][1]; TT[1,1]=D;\nmatrix CHECK=MM*L-TT;\nfor(int i=1;i<=nrows(CHECK);i++){if(CHECK[i,1]!=0){ERROR("BadLift");}}\nprint(D);print(L);print("UNIVARIATE_MODULE_ANNIHILATOR_LIFT_PASS");quit;\n'
result=replay(src,'2561_test_univariate_module_lift','scalar_quarter_Kronecker_samples_discovery','UNIVARIATE_MODULE_ANNIHILATOR_LIFT_PASS',timeout=10,return_stdout=True);print(result['stdout'])
