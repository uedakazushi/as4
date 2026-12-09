import sys,sympy as s,json
from itertools import combinations
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[2],Y[1]*Y[3]]);vals={3:1,4:-1,6:-s.Rational(1,2),7:1,9:1,14:1,16:-1};C0=s.zeros(12)
for co,(a,b)in zip(D['kernel']*s.Matrix([vals.get(j,0)for j in range(20)]),combinations(range(12),2)):C0[a,b]=co;C0[b,a]=-co
Z=D['frame'];rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);A,C=s.symbols('A C',nonzero=True);d,u,v=s.symbols('d u v');P=s.Matrix([[A,0,0,0],[0,C,u,v],[0,0,C,d],[0,0,0,C]]);T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.expand);CN=(T*C0*T.T).applyfunc(s.expand);full=s.Matrix([CN[a,b]for a,b in combinations(range(12),2)]);new=full[D['free_rows'],:]/(A*C**3)
print('q8',s.factor(new[8]),'q9',s.factor(new[9]),'q0',s.factor(new[0]),flush=True);PN=CN.subs({u:d,v:d/2+d*d/(2*C)});assert(PN-A*C**3*C0).applyfunc(s.expand)==s.zeros(12);print('FULL_AUT_COVARIANCE_PASS',flush=True)
Path('work/1689_Q10_uzero_full_aut_report.json').write_text(json.dumps({'q8':str(s.factor(new[8])),'q9':str(s.factor(new[9])),'q0':str(s.factor(new[0])),'aut':'a->A a,b->C b,c->C c+d b,dgen->C dgen+d c+(d/2+d²/(2C))b','group':'Gm² x Ga'},indent=2)+'\n')
