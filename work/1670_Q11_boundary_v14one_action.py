import sys,json,sympy as s
from pathlib import Path
from itertools import combinations,product
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from exact_multivariate_hilbert import hilbert
D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[3],Y[1]*Y[2]-Y[0]**2]);v=D['symbols'];N=D['kernel'];q0,q5,q8,q10,q11=s.symbols('q0 q5 q8 q10 q11');coords=[q0,0,0,-q5-2*q8,2,q5,-1,-1,q8,0,q10,q11,0,0,1,0,-1];su=dict(zip(v,coords));assert all(s.expand(p.subs(su,simultaneous=True))==0 for p in D['bordered_constraints']);assert s.factor(D['SS_Pfaffian'].subs(su,simultaneous=True))==4;C=s.zeros(12)
for z,(a,b)in zip(N*s.Matrix(coords),combinations(range(12),2)):C[a,b]=z;C[b,a]=-z
Z=D['frame'];rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);t=s.Symbol('t');actions={}
for name,changes in [('beta',{(1,0):t,(0,2):-t}),('cb',{(1,2):t}),('db',{(1,3):t}),('cd',{(3,2):t})]:
 P=s.eye(4)
 for ij,co in changes.items():P[ij]=co
 T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.expand);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);CN=(T*C*T.T).applyfunc(s.expand);full=s.Matrix([CN[a,b]for a,b in combinations(range(12),2)]);new=full[D['free_rows'],:];assert(N*new-full).applyfunc(s.expand)==s.zeros(66,1)
 pars={j:new[j]for j in(0,5,8,10,11)};expected=s.Matrix([co.subs({p:pars[j]for j,p in zip((0,5,8,10,11),(q0,q5,q8,q10,q11))},simultaneous=True)if hasattr(co,'subs')else co for co in coords]);assert(new-expected).applyfunc(s.expand)==s.zeros(17,1);actions[name]={str(j):s.sstr(s.factor(co))for j,co in pars.items()};print(name,actions[name],flush=True)
for index in(None,0,5,8,10,11):
 CN=C.subs({p:int(index==j)for j,p in zip((0,5,8,10,11),(q0,q5,q8,q10,q11))});R=(Z*CN[:,:6]).applyfunc(s.expand);K=s.QQ_I;rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,5);print('POINT',index,'DIMS',dims,flush=True)
Path('work/1670_Q11_boundary_v14one_action_report.json').write_text(json.dumps({'coordinates':list(map(str,coords)),'actions':actions},indent=2)+'\n')
