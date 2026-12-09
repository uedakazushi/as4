import sys,json,sympy as s
from pathlib import Path
from itertools import combinations,product
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from exact_multivariate_hilbert import hilbert
D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[3],Y[1]*Y[2]-Y[0]**2]);v=D['symbols'];N=D['kernel'];q0,q6,q7,q8,q11,q14=s.symbols('q0 q6 q7 q8 q11 q14');sub={0:q0,1:0,2:-3*q6/2,3:-2*q7*q14-2*q8+q6*q6/8,4:-2*q7,5:-q6*q7,6:q6,7:q7,8:q8,9:1,10:-q6*q6/4-2*q8,11:q11,12:0,13:-2,14:q14,15:2,16:0};cc=N*s.Matrix([sub[j]for j in range(17)]);C=s.zeros(12)
for z,(a,b)in zip(cc,combinations(range(12),2)):C[a,b]=z;C[b,a]=-z
PSS=s.factor(D['SS_Pfaffian'].subs({v[j]:co for j,co in sub.items()},simultaneous=True));assert s.expand(PSS-(4*q0-4*q7*q7*q14+s.Rational(3,2)*q7*q6*q6))==0, PSS
rem=[s.factor(p.subs({v[j]:co for j,co in sub.items()},simultaneous=True))for p in D['bordered_constraints']];print('SIX_PARAMETER_REMAINDERS',list(dict.fromkeys(rem)),flush=True)
Z=D['frame'];pivotrows=Z.T.rref()[1];ZI=Z[list(pivotrows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,pivotrows.index(b)]if b in pivotrows else 0);t=s.Symbol('t');actions={}
for name,changes in [('beta',{(1,0):t,(0,2):-t}),('cb',{(1,2):t}),('db',{(1,3):t}),('cd',{(3,2):t})]:
 P=s.eye(4)
 for ij,co in changes.items():P[ij]=co
 T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.expand);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);CN=(T*C*T.T).applyfunc(s.expand);full=s.Matrix([CN[a,b]for a,b in combinations(range(12),2)]);new=full[D['free_rows'],:];assert(N*new-full).applyfunc(s.expand)==s.zeros(66,1)
 assert new[9]==1;newpars={j:new[j]for j in(0,6,7,8,11,14)};expected=s.Matrix([co.subs({p:newpars[j]for j,p in zip((0,6,7,8,11,14),(q0,q6,q7,q8,q11,q14))},simultaneous=True)if hasattr(co,'subs')else co for co in sub.values()]);assert(new-expected).applyfunc(s.expand)==s.zeros(17,1)
 actions[name]={str(j):s.sstr(s.factor(co))for j,co in newpars.items()};print('ACTION',name,actions[name],flush=True)
for eps in(0,1):
 CN=C.subs({q0:1,q6:0,q7:0,q8:0,q11:0,q14:eps});assert CN.rank()==6 and CN[:6,:6].det()==16;R=(Z*CN[:,:6]).applyfunc(s.expand);K=s.QQ_I;rels=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(rels,K,6);print('EPSILON',eps,'DIMS',dims,flush=True)
Path('work/1658_line_Q11_open_branch_action_report.json').write_text(json.dumps({'PSS':str(PSS),'sufficient_six_parameter_branch':{str(j):str(co)for j,co in sub.items()},'additive_actions':actions},indent=2)+'\n')
