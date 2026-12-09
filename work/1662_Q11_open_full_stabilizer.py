import sys,sympy as s,json
from itertools import combinations
from pathlib import Path
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
D=reconstruct([Y[0]*Y[1],Y[1]**2,Y[0]*Y[2],Y[0]*Y[3],Y[1]*Y[3],Y[1]*Y[2]-Y[0]**2]);N=D['kernel'];Z=D['frame'];A,B,F=s.symbols('A B F',nonzero=True);beta,v,w,E,lam=s.symbols('beta v w E lam');P=s.Matrix([[A,0,-beta*A/B,0],[beta,B,v,w],[0,0,A*A/B,0],[0,0,E,F]]);rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();L=s.Matrix(12,16,lambda a,b:ZI[a,rows.index(b)]if b in rows else 0);T=(L*s.kronecker_product(P,P)*Z).applyfunc(s.cancel);assert(s.kronecker_product(P,P)*Z-Z*T).applyfunc(s.cancel)==s.zeros(16,12)
co=N*s.Matrix([{0:1,9:1,13:-2,14:lam,15:2}.get(j,0)for j in range(17)]);C=s.zeros(12)
for c,(a,b)in zip(co,combinations(range(12),2)):C[a,b]=c;C[b,a]=-c
CN=(T*C*T.T).applyfunc(s.cancel);full=s.Matrix([CN[a,b]for a,b in combinations(range(12),2)]);new=full[D['free_rows'],:];assert(N*new-full).applyfunc(s.cancel)==s.zeros(66,1);print('TOPSCALE',s.factor(new[9]),flush=True);scale=A**3*F;assert s.cancel(new[9]-scale)==0
print('FIRST6',s.factor(new[6]),flush=True);print('SEVENafterbeta0',s.factor(new[7].subs(beta,0)),flush=True);print('EIGHTafterbeta/w0',s.factor(new[8].subs({beta:0,w:0})),flush=True)
ns=new.subs({beta:0,w:0,v:0,F:B**3/A**2});print('NORMAL',[(j,s.factor(ns[j]/(A*B**3)))for j in range(17)if ns[j]!=0],flush=True)
expected=s.Matrix([{0:1,9:1,13:-2,14:lam*B**4/A**4,15:2}.get(j,0)for j in range(17)]);assert(ns/(A*B**3)-expected).applyfunc(s.cancel)==s.zeros(17,1)
Path('work/1662_Q11_open_full_stabilizer_report.json').write_text(json.dumps({'P':str(P),'topscale':str(scale),'first6':str(s.factor(new[6])),'seven_after_beta0':str(s.factor(new[7].subs(beta,0))),'eight_after_beta_w0':str(s.factor(new[8].subs({beta:0,w:0}))),'normalized_parameter':'lam*(B/A)^4','necessary_normalization':'beta=w=v=0,F=B^3/A^2;E arbitrary'},indent=2)+'\n')
