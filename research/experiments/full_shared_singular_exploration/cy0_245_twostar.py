import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
lam,x,g,U,Km,A,B,C,J,D,R=setup();u,v,w,a,b,c=s.symbols('u v w a b c');ini={x[i]:1 for i in range(6)};ini.update({x[9]:-x[6]**2,x[13]:-x[6]*x[10],x[14]:-x[10]**2});units=[x[i] for i in [6,7,10,12,16,17,18,19]]
base,es,tr=elimination(D,ini,lam,retain=[x[6],x[7],x[8],x[10],x[11],x[12]],extra_units=units);print('TRACE',[e['variable'] for e in tr],flush=True)
for e in sorted(es,key=s.count_ops):print('EQ',s.count_ops(e),e if s.count_ops(e)<200 else'large',flush=True)
pickle.dump((lam,x,g,U,Km,A,B,C,J,D,R,ini,base,es,tr,units),open('work/cy0_245_twostar.pkl','wb'))
