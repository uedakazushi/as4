import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
j=json.load(open('work/285_parameter_module.json'));x,y=s.symbols('x y');n=len(j['monomials']);pp=[{int(i):s.sympify(c) for i,c in col.items()} for col in j['pf_coefficients']]
data={}
for k,col in enumerate(pp):
 for i,c in col.items():
  v=c.subs({x:2,y:7})
  if v:data.setdefault(i,{})[k]=s.QQ.from_sympy(v)
M=DomainMatrix(data,(n,165),s.QQ);rows=list(M.transpose().rref()[1]);print('selected',len(rows),'rows',flush=True)
lines=['< "work/285_parameter_module_data.sing";',f'intvec rows={",".join(str(i+1) for i in rows)};',f'matrix AA[{len(rows)}][165];',f'matrix TT[{len(rows)}][5];','int ii;int jj;',f'for(ii=1;ii<={len(rows)};ii++){{for(jj=1;jj<=165;jj++){{AA[ii,jj]=A[rows[ii],jj];}}for(jj=1;jj<=5;jj++){{TT[ii,jj]=T[rows[ii],jj];}}}}','module MR=AA;module NR=TT;','print("START_REDUCED_MODULO");','module N1=NR[1];','module AR=modulo(N1,MR);','print("REDUCED_ANN");','print(AR);','write("work/285_parameter_module_reduced_ann1.txt",AR);','quit;']
Path('work/285_parameter_module_reduced.sing').write_text('\n'.join(lines)+'\n');Path('work/285_parameter_module_rows.json').write_text(json.dumps(rows)+'\n')
