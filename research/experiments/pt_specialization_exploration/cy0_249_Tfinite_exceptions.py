import sys,json,sympy as s
sys.path.insert(0,'code')
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_adjacent_shared_boundary_reduction import normals
from verify_cy_zero_commutators_four_simple_zero_fifth_open_complete import constant_filtration
la,x,g,U,Km,A,B,C,J,D,R=setup();RR=R.subs(normals(la,x,g,1),simultaneous=True).applyfunc(s.cancel)
roots=[-2-2*s.I,(-1+s.I+s.sqrt((8+14*s.I)/5))/2,(-1+s.I-s.sqrt((8+14*s.I)/5))/2]
report=[]
for n,root in enumerate(roots):
 K=s.QQ_I if n==0 else s.QQ.algebraic_field(s.I,root)
 print('ROOT_START',n,root,'FIELD',K,flush=True)
 r=RR.subs(la,root).applyfunc(s.cancel)
 result=constant_filtration(r,K,{})
 print('ROOT_PASS',n,'DIMS',result['dimensions'],flush=True)
 report.append({'root':str(root),'result':result})
 json.dump(report,open('work/249_Tfinite_exceptions.json','w'),indent=2)
