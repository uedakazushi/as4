import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
lam,x,g,U,Km,A,B,C,J,D,R=setup();tag=sys.argv[1];Y,Z,W=s.symbols('Y Z W');u,v=x[6],x[10];ini={x[i]:1 for i in range(6)};units=[x[i] for i in [6,7,10,12,16,17,18,19]]
if tag=='zero':ini.update({x[9]:-u*u,x[13]:-u*v,x[14]:Z-v*v})
else:ini.update({x[9]:Y-u*u,x[13]:W-u*v,x[14]:W*W/Y-v*v});units+=[Y,W-u*v]
vertices=[[0,3,4],[1,3,5],[2,4,5]];dets=[B[I,I].det() for I in vertices];equations=s.Matrix([*D,*dets]);base,es,tr=elimination(equations,ini,lam,extra_units=units);print('TRACE',[a['variable'] for a in tr],flush=True);print('VARS',sorted(set().union(*(e.free_symbols for e in es))-{lam},key=str),flush=True)
for e in sorted(es,key=s.count_ops):print('EQ',s.count_ops(e),e if s.count_ops(e)<250 else'large',flush=True)
pickle.dump((lam,x,g,U,Km,A,B,C,J,D,R,ini,base,es,tr,units,Y,Z,W),open('work/cy0_245_rankone_'+tag+'.pkl','wb'))
