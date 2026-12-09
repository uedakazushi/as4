import sys,json,itertools
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import tensor_quad
out=[]
for rec in json.load(open('work/270_line1_charts.json')):
 qs=list(map(s.sympify,rec['quadrics']));ZZ=list(map(tensor_quad,qs))+K;pairs=list(itertools.combinations(range(10),2));basis=s.Matrix.hstack(*[s.kronecker_product(ZZ[i],ZZ[j])-s.kronecker_product(ZZ[j],ZZ[i])for i,j in pairs]);M=s.Matrix.hstack(*[cyclic(basis[:,j],s.I)for j in range(45)]);piv=M.rref()[1];rows=M[:,piv].T.rref()[1];minor=s.factor(M.extract(rows,piv).det());print(rec['case'],'rank',len(piv),'minor',minor,flush=True)
 out.append({'case':rec['case'],'rank':len(piv),'minor':str(minor),'rows':rows,'cols':piv});Path('work/270_line1_minors.json').write_text(json.dumps(out,indent=2)+'\n')
