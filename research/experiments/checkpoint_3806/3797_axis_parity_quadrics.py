from pathlib import Path
import json,sympy as S,time
from sympy.polys.matrices import DomainMatrix as DM
st=time.monotonic();D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());x,y,t=S.symbols('x y t');V=S.symbols('v0:12');odd=[V[j]for j in[0,2,5,7,9,10]];even=[v for v in V if v not in odd];qs=D['known_six_quadrics']+[r['quadric']for r in D['records']]+[D['reflected_quadric']];print('QCOUNT',len(qs),flush=True)
qs=[S.Poly(S.sympify(q).subs({y:0,t:0}),*V,domain=S.QQ.frac_field(x)).as_expr()for q in qs];mons=sorted({m for q in qs for m,c in S.Poly(q,*V).terms()});K=S.QQ.frac_field(x);M=DM([[K.from_sympy(S.Poly(q,*V).coeff_monomial(m))for m in mons]for q in qs],(len(qs),len(mons)),K);E,piv=M.rref();basis=[S.expand(sum(K.to_sympy(c)*S.prod(v**e for v,e in zip(V,m))for m,c in zip(mons,row)))for row in E.to_list()if any(row)];out=[]
for q in basis:
 P=S.Poly(q,*odd);degs=sorted({sum(m)for m,c in P.terms()});out.append({'odd_degrees':degs,'factor':str(S.factor(q))})
print('AXIS_Q_PARITY_ROWSPACE',len(piv),flush=True)
for r in out:print(r,flush=True)
Path('work/3797_axis_parity_quadrics.json').write_text(json.dumps({'status':'EXACT_PARITY_ROWSPACE_DIAGNOSIS_NO_NEW_NECESSITY','rank':len(piv),'basis':out,'seconds':time.monotonic()-st},indent=2)+'\n')
