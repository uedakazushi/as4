import sys,json,sympy as s
from pathlib import Path
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import Y
from verify_scalar_large_commutators import cyclic
x=s.Symbol('x');a,b,c,d=Y;out=[]
for rec in json.load(open('work/281_cycle_regular_probe.json')):
 ep=rec['epsilon'];R=s.Matrix(rec['R']);z=ep*s.I;G=s.Matrix([x*z*c,d,z*a,x*b]).jacobian(Y).T;P=s.kronecker_product(s.eye(4),G);RR=(P*R).applyfunc(s.expand);SR=s.Matrix([[RR[4*i+j,k]+RR[4*j+i,k]if i!=j else RR[4*i+i,k]for k in range(6)]for i in range(4)for j in range(i,4)]);sr=SR.rank();print('ep',ep,'symmetric rank',sr,'commutator',6-sr,flush=True)
 Q=RR.T.rref()[0]
 for row in Q.tolist():print(' + '.join(str(v)+'*'+'abcd'[k//4]+'abcd'[k%4]for k,v in enumerate(row)if v),flush=True)
 out.append({'epsilon':ep,'G':G.tolist(),'R_twist':RR.tolist(),'symmetric_rank':sr,'rref':Q.tolist()})
Path('work/281_cycle_untwist.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
