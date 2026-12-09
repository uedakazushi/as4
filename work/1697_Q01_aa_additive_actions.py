import sys,json,sympy as s
from itertools import combinations
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
D=reconstruct([Y[0]**2,Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[2]]);v=D['symbols'];root,t=s.symbols('root t');vals={j:vv for j,vv in enumerate(v)};vals.update({7:1,14:0,13:0,19:0,18:0,17:root,10:root*v[6]});C=s.zeros(12)
for co,(a,b)in zip(D['kernel']*s.Matrix([vals[j]for j in range(20)]),combinations(range(12),2)):C[a,b]=co;C[b,a]=-co
Z=D['frame'];rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);reports={}
for name,ij in [('beta',(0,1)),('ca',(0,2)),('cb',(1,2)),('da',(0,3)),('db',(1,3)),('dc',(2,3))]:
 P=s.eye(4);P[ij]=t;T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.expand);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.expand)==s.zeros(16,12);CN=(T*C*T.T).applyfunc(s.expand);full=s.Matrix([CN[a,b]for a,b in combinations(range(12),2)]);new=full[D['free_rows'],:];assert(D['kernel']*new-full).applyfunc(s.expand)==s.zeros(66,1);assert new[7]==1 and new[14]==0
 reports[name]={str(j):s.sstr(s.factor(s.rem(new[j],root*root+4*root+2,root)))for j in(4,6,11,12,15,16,17,18)};print(name,reports[name],flush=True)
Path('work/1697_Q01_aa_additive_actions_report.json').write_text(json.dumps(reports,indent=2)+'\n')
