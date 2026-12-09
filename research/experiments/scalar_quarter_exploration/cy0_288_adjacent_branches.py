import json,sys,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
j=next(r for r in json.load(open('work/286_adapted_small_supports.json'))if r['case']=='adjacent');C=s.Matrix(j['C']);u=s.symbols('u:10');p,q,r,h=s.symbols('p q r h');a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c-a*b,a*d,b*c,b*d,c*d]),*K);D=s.diag(*([1]*5+[s.I]*6));branches=[('P',[0,-p,p,2*p,0,0,-q,q,0,0],[{p:1,q:v}for v in[0,1,2,-1]]),('Q',[0,-p,p,0,-q,q,r,r,h,0],[{p:1,q:1,r:1,h:v}for v in[0,1,2,-1]])];out=[]
for name,vals,samples in branches:
 sub=dict(zip(u,vals));B=(D*C.subs(sub,simultaneous=True)*D).applyfunc(s.expand);H=[s.factor(s.sympify(f).subs(sub,simultaneous=True))for f in j['H']];print(name,'H',H,flush=True);records=[]
 for sample in samples:
  BB=B.subs(sample);piv=list(DomainMatrix.from_Matrix(BB.applyfunc(s.expand)).convert_to(s.QQ_I).rref()[1]);R=Z*BB[:,piv];M=s.kronecker_product(s.eye(4),R).row_join(s.kronecker_product(R,s.eye(4)));rank=len(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(s.QQ_I).rref()[1]);print(name,sample,'rankB',len(piv),'A3',64-rank,flush=True);records.append({'parameters':{str(k):str(v)for k,v in sample.items()},'rankB':len(piv),'A3':64-rank})
 out.append({'case':name,'coefficient_vector':list(map(str,vals)),'B':B.tolist(),'H':list(map(str,H)),'samples':records});Path('work/288_adjacent_branches.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
