import sys,pickle
sys.path.insert(0,'code');import sympy as s
D=pickle.load(open('work/cy0_245_four_factor_nonzero.pkl','rb'));dd,pivot,cores,F,P,Q,new,rest,tr,units=D;data,vv,es,sub,nums,small,rest0,tr2,(y,z,t,q)=dd;lam=data[0];fi=s.factor(F.subs(new,simultaneous=True));fs=[f for f,k in s.factor_list(fi.as_numer_denom()[0])[1]];allowed=[lam,lam+1,y]+fs;from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
clean=[]
for e in rest:clean.append(s.expand(s.prod(f**k for f,k in s.factor_list(s.together(e).as_numer_denom()[0])[1] if not isunit(f,allowed))))
H=min([e for e in clean if not e.has(y)],key=s.count_ops);L=min([e for e in clean if s.degree(e,y)==1],key=s.count_ops);G=s.groebner([H],t,domain=s.QQ.frac_field(lam));print('H',s.factor(H),'LCOEFF',s.factor(s.diff(L,y)),flush=True)
for e in clean:
 r=s.factor(s.resultant(L,e,y));r=s.factor(G.reduce(r)[1]);print('REMAINDER',s.count_ops(r),r,flush=True)
pickle.dump((D,clean,H,L),open('work/cy0_245_four_nonzero_resultants.pkl','wb'))
