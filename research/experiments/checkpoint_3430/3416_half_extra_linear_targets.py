from pathlib import Path
import sympy as s,json
from sympy.polys.modulargcd import _integer_rational_reconstruction
vv=s.symbols('v0:9');ell=s.Symbol('ell');prime=32003;lines=Path('work/3380_half_32003_s_one.txt').read_text().splitlines();rows=[]
for line in lines:
 if not line.startswith('GB '):continue
 expr=s.sympify(line[3:].replace('^','**'),locals={str(v):v for v in vv})
 if not expr.free_symbols<=set(vv):continue
 p=s.Poly(expr,*vv)
 if p.total_degree()!=1 or p.as_expr()==vv[7]-1:continue
 terms=[]
 for mon,co in p.terms():
  cc=_integer_rational_reconstruction(int(co)%prime,prime,s.ZZ);assert cc is not None
  value=s.QQ.to_sympy(cc);terms.append(value*(s.prod(v**e for v,e in zip(vv,mon))if sum(mon)else vv[7]))
 rows.append(s.expand(sum(terms)))
assert len(rows)==5
meta=json.loads(Path('work/3380_formIII_half_plus_plane_CAS.json').read_text());free=meta['free_original_coordinates'];par=json.loads(Path('work/3323_formIII_double_parity_sparse.json').read_text());prim=json.loads(Path('work/3326_formIII_primitive_sparse_kernel.json').read_text());Einv=s.Matrix([[s.sympify(c)for c in row]for row in par['compact_E_inverse']]);contents=[s.sympify(c)for c in prim['column_contents']];Map=(Einv*s.diag(*[1/c for c in contents])).subs(ell,s.Rational(1,2));forms=[];orig=[]
for i,rr in enumerate(rows):
 row=s.zeros(1,12)
 for j,k in enumerate(free):row[k]=s.diff(rr,vv[j])
 coeff=(row*Map).applyfunc(s.cancel);expr=sum(coeff[j]*s.Symbol('v'+str(j))for j in range(12));den=s.ilcm(*[s.denom(c)for c in coeff]);expr=s.Poly(s.expand(expr*den),*s.symbols('v0:12')).primitive()[1].as_expr();forms.append(str(expr));orig.append(['new_half_linear',i])
out={'status':'GF_GB_LIFTED_PROPOSALS_NOT_QQ_NECESSITY_YET','free_coordinates':free,'half_free_forms':list(map(str,rows)),'primitive_forms':forms,'origins':orig};Path('work/3416_half_extra_linear_targets.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
script=Path('work/3414_half_fixed_M5_exact.py').read_text();script=script.replace("keys=raw['source_keys'];target_ids=[i for i,(sg,j)in enumerate(raw['forms_origin'])if sg==1]", "extra=json.loads(Path('work/3416_half_extra_linear_targets.json').read_text());forms=[fmpq_mpoly(p,ctx)for p in extra['primitive_forms']];raw['forms_origin']=extra['origins'];keys=raw['source_keys'];target_ids=list(range(len(forms)))");script=script.replace('3414_half_fixed_M5_exact.json.gz','3417_half_extra_linear_exact.json.gz');Path('work/3417_half_extra_linear_exact.py').write_text(script)
