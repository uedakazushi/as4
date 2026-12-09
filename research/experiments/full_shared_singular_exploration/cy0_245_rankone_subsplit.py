import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
parent,tag=sys.argv[1:];data=pickle.load(open('work/cy0_245_rankone_'+parent+'.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R,ini,base,es,tr,units,Y,Z,W=data
pivot=Z if parent=='zero' else W
added={} if tag=='nonzero' else {pivot:0}
if tag=='nonzero':units=units+[pivot]
small,rest,tr2=elimination(s.Matrix(es),added,lam,extra_units=units)
print('TRACE',[a['variable'] for a in tr2],flush=True)
resolved={k:s.cancel(v.subs(small,simultaneous=True)) for k,v in base.items()};resolved.update(small)
print('VARS',sorted(set().union(*(e.free_symbols for e in rest))-{lam},key=str),flush=True)
for e in sorted(rest,key=s.count_ops):print('EQ',s.count_ops(e),e if s.count_ops(e)<250 else'large',flush=True)
pickle.dump((data,resolved,rest,tr2,units),open('work/cy0_245_rankone_'+parent+'_'+tag+'.pkl','wb'))
