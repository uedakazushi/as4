import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
z=s.symbols('z0 z1 z2 z3 z5 z7 z9');records={j:[0]*7 for j in range(6)}
for line in open('work/294_numeric_ann_nf.txt'):
 a,b,c=line.rstrip().split('|');records[int(a)-1][int(b)-1]=s.Poly(s.sympify(c.replace('^','**')),*z,domain=s.QQ)
out=[]
for j,polys in records.items():
 mons=sorted({m for p in polys for m in p.monoms()});M=s.Matrix([[p.coeff_monomial(m)for p in polys]for m in mons]);N=DomainMatrix.from_Matrix(M).convert_to(s.QQ).nullspace().to_Matrix();N=DomainMatrix.from_Matrix(N).convert_to(s.QQ).rref()[0].to_Matrix();forms=[s.factor((N*s.Matrix(z))[k])for k in range(N.rows)];print(j,'ann',len(forms),forms,flush=True);out.append({'cubic':j,'matrix':N.tolist(),'forms':list(map(str,forms))})
Path('work/294_numeric_annihilators.json').write_text(json.dumps(out,indent=2,default=str)+'\n')
