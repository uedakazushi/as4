import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
lam,x,g,U,Km,A,B,C,J,D,R=setup();ini={x[i]:1 for i in range(6)};units=[x[i] for i in [6,7,10,12,13,16,17,18,19]];base,es,tr=elimination(D,ini,lam,extra_units=units);print('TRACE',[a['variable'] for a in tr],flush=True);print('VARS',sorted(set().union(*(e.free_symbols for e in es))-{lam},key=str),flush=True)
for e in sorted(es,key=s.count_ops):print('EQ',s.count_ops(e),e if s.count_ops(e)<300 else'large',flush=True)
verts=[[0,1,2],[0,3,4],[1,3,5],[2,4,5]];dets=[s.factor(s.cancel(B[I,I].det().subs(base,simultaneous=True))) for I in verts];print('VERTEX_DETS',dets,flush=True);pickle.dump((lam,x,g,U,Km,A,B,C,J,D,R,ini,base,es,tr,units,dets),open('work/cy0_245_rankone.pkl','wb'))
