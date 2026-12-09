import sys,pickle
sys.path.insert(0,'code');import sympy as s
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit
D=pickle.load(open('work/cy0_245_four_ratio_10.pkl','rb'));data,vv,es,sub,nums,small,rest,tr2,(y,z,t,q)=D;lam=data[0];allowed=[lam,lam+1,y,z,t,z-t];pivot=min([n for n in nums if s.degree(n,q)==1 and isunit(s.Poly(n,q).TC(),allowed)],key=s.count_ops);print('PIVOT',s.factor(pivot),flush=True);cores=[]
for n in nums:
 rr=s.factor(s.resultant(pivot,n,q));core=s.prod(f**k for f,k in s.factor_list(rr)[1] if not isunit(f,allowed));
 if core!=1 and core not in cores:cores.append(core)
 elif core==1 and rr:print('UNIT_CONTRADICTION',rr,flush=True)
for e in sorted(cores,key=s.count_ops):print('EQ',s.count_ops(e),s.factor(e),flush=True)
pickle.dump((D,pivot,cores),open('work/cy0_245_four_resultants.pkl','wb'))
