import json
from pathlib import Path
import sympy as s
t=s.Symbol('t',real=True);rec=json.load(open('work/2133_unbalanced_double_main_compact.json'));N=s.Matrix([[s.sympify(co,locals={'t':t})for co in row]for row in rec['kernel']]);free=[1,2,3,4,5,6,8,9,10,11];B=s.zeros(12,10)
for j,k in enumerate(free):B[k,j]=1
B[2,4]=-2;B[0,1]=-s.Rational(3,2)*t;B[0,5]=-s.Rational(10,3);B[0,8]=2;B[7,1]=(6*t*t+1)/4;B[7,4]=-1;B[7,5]=t/3;B[7,6]=s.Rational(1,2);B[7,8]=-2*t
A=s.zeros(2,12);A[0,0]=1;A[0,2]=s.Rational(3,2)*t;A[0,5]=3*t;A[0,6]=s.Rational(10,3);A[0,10]=-2;A[1,2]=6*t*t+1;A[1,5]=12*t*t-2;A[1,6]=s.Rational(4,3)*t;A[1,7]=-4;A[1,8]=2;A[1,10]=-8*t
assert (A*B).applyfunc(s.expand)==s.zeros(2,10) and B[free,:].det()==1;NN=(N*B).applyfunc(s.expand);degree=max(s.Poly(co,t).degree()for co in NN if co);print('GLOBAL_TWO_LINEAR_KERNEL_COMPLETE_CANDIDATE_COVER',NN.shape,'MAX_DEG',degree,flush=True);Path('work/2191_curve_global_reduced_kernel.json').write_text(json.dumps({'kernel':NN.tolist(),'basis_to_original':B.tolist(),'domain':'Allrank6candidatesfornonzerot,bytwooriginalQQP*Lidentities;nootherparameterexcluded','degrees':int(degree),'new_coordinate_characters':[1,-1,1,1,-1,-1,-1,1,-1,-1]},indent=2,default=str)+'\n')
