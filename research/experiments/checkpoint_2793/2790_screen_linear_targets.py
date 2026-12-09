import json,sympy as s
from pathlib import Path
from flint import fmpq_mat,fmpq
v=s.symbols('v0:12');p=json.loads(Path('work/2711_closed_fiber_quadratic_proposals.json').read_text());q=[s.Poly(s.sympify(t.replace('^','**'),locals={str(x):x for x in v}),*v,domain=s.QQ)for t in p['quadrics']];mon=[v[i]*v[j]for i in range(12)for j in range(i,12)];A=fmpq_mat([[str(qq.coeff_monomial(m))for m in mon]for qq in q]);E,rank=A.rref();assert rank==67;piv=[next(j for j in range(78)if E[i,j])for i in range(rank)];lin=[8*v[0]+9*v[10]+14*v[11],4*v[1]+5*v[10]+6*v[11],4*v[2]-v[10]+8*v[11],2*v[3]-v[10]+v[11],8*v[4]+v[10]-2*v[11],v[5]-v[10],2*v[6]-2*v[10]+5*v[11],4*v[7]-7*v[10]+10*v[11],4*v[8]-3*v[10]-2*v[11],2*v[9]-2*v[10]+3*v[11]];records=[]
for k,ll in enumerate(lin):
 qq=s.Poly(v[11]*ll,*v,domain=s.QQ);row=[fmpq(str(qq.coeff_monomial(m)))for m in mon]
 for i,j in enumerate(piv):
  co=row[j]
  if co:row=[a-co*E[i,h]for h,a in enumerate(row)]
 member=not any(row);records.append({'index':k,'in_unverified_quadric_span':member});print(k,member,flush=True)
Path('work/2790_linear_target_span_screen.json').write_text(json.dumps(records,indent=2)+'\n')
