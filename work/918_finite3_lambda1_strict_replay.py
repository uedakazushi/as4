import sys
from pathlib import Path
import sympy as s
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
D=build_model();v=D['symbols'];h=s.Symbol('h');source=Path('work/904_finite3_simple3_lambda1_0.sing').read_text().split('ideal G=')[0];targets=[v[5]-2*v[13],v[6],v[10],2*v[0]+v[12],2*v[1]+v[14]]+[v[11]*v[j]for j in(12,14,3,4,9)]
def fmt(pol):
 terms=[]
 for mon,co in s.Poly(pol,*v,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*v,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
source+='ideal G=slimgb(J);if(reduce(poly(1),G)!=1){ERROR("Nonunit control");}ideal T='+','.join(fmt(pp)for pp in targets)+';ideal RED=reduce(T,G);for(int j=1;j<=size(RED);j++){if(RED[j]!=0){ERROR("Target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=size(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("FINITE3_LAMBDA1_EXACT_PASS");quit;\n'
print(replay(source,'global_targets',subdir='finite_three_simple_lambda1_elimination',marker='FINITE3_LAMBDA1_EXACT_PASS'),flush=True)
