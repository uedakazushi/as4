import json,sys,sympy as s,time
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
q,t=s.symbols('q s');rec=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());K=s.QQ_I;rows=[];start=time.monotonic()
for name,point in [('known_regular',{q:(1-s.I)/2,t:3}),('generic_sample',{q:2,t:3}),('Tzero',{q:s.Rational(1,2),t:s.Rational(5,3)})]:
 R=s.Matrix([[s.cancel(s.sympify(co,locals={'q':q,'s':t}).subs(point))for co in row]for row in rec['R']]);RR,piv=DM.from_Matrix(R.T).convert_to(K).rref();RB=RR.to_Matrix();I3=s.zeros(64,48)
 for k in range(6):
  for g in range(4):
   for word in range(16):I3[16*g+word,4*k+g]=R[word,k];I3[4*word+g,24+4*k+g]=R[word,k]
 N=DM.from_Matrix(I3.T).convert_to(K).nullspace().rref()[0].to_Matrix();assert N.cols==64;item={'point':name,'H_A3':N.rows,'scalar_normal_spaces':[]}
 for zeta in[1,-1,s.I,-s.I]:
  B=s.Matrix.vstack(*[s.Matrix(N.rows,16,lambda row,word:N[row,4*word+g]-zeta*N[row,16*g+word])for g in range(4)]);ns=DM.from_Matrix(B.applyfunc(s.expand)).convert_to(K).nullspace().to_Matrix();out=[]
  for row in ns.tolist():
   v=s.Matrix(1,16,row)
   for idx,col in enumerate(piv):v-=v[col]*RB[idx,:]
   v=v.applyfunc(s.expand)
   if v!=s.zeros(1,16):out.append(list(v))
  basis=[]
  if out:
   EE,pp=DM.from_Matrix(s.Matrix(out)).convert_to(K).rref();basis=EE.to_Matrix().tolist()[:len(pp)]
  item['scalar_normal_spaces'].append({'zeta':str(zeta),'dimension':len(basis),'basis':[[str(c)for c in row]for row in basis]});print('SCALAR_NORMAL_QUADRICS',name,zeta,'DIM',len(basis),'SECONDS',time.monotonic()-start,flush=True)
 rows.append(item)
Path('work/1449_lambda3_scalar_normal_quadratics_report.json').write_text(json.dumps({'scope':'ExactQQIquadraticnormalspacesq*x=zeta*x*qatthegivenpoints;noKoszulproof','points':rows},indent=2)+'\n')
