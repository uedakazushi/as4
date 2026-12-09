import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
(data,base,es,tr,units)=pickle.load(open('work/cy0_245_rankone_nonzero_nonzero.pkl','rb'));lam,x,g,U,Km,A,B,C,J,D,R,ini,b0,e0,t0,un,Y,Z,W=data;tag=sys.argv[1];u,v=x[6],x[10]
sub={x[12]:-v if tag[0]=='0' else (2*lam+1)*v-W*((lam+1)**2*v+lam**2*u)/(Y*lam),x[11]:-lam*u/(lam+1)-v/lam if tag[1]=='0' else (lam+2)*v+lam**2*u/(lam+1)-2*W*(lam+1)*u/Y}
small,rest,tr2=elimination(s.Matrix(es),sub,lam,extra_units=units);vv={k:s.cancel(v.subs(small,simultaneous=True)) for k,v in base.items()};vv.update(small);print('TRACE',[e['variable'] for e in tr2],flush=True);print('ZERO_UNITS',[str(u) for u in units if s.cancel(u.subs(vv,simultaneous=True))==0],flush=True)
print('VARS',sorted(set().union(*(e.free_symbols for e in rest))-{lam},key=str),flush=True)
for e in sorted(rest,key=s.count_ops):print('EQ',s.count_ops(e),e if s.count_ops(e)<220 else'large',flush=True)
pickle.dump((data,vv,rest,tr2,units),open('work/cy0_245_rankone_four_'+tag+'.pkl','wb'))
