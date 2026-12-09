from pathlib import Path
prefix=Path('work/3450_formI_x1_t0_candidate_probe.py').read_text().split('prime=32003')[0];exec(compile(prefix,'fresh_first_form_kernel','exec'))
import functools
from flint import fmpq,fmpq_poly
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();z=s.Symbol('v10');variables=s.symbols('v0:12');hh=s.Symbol('hh');lines=Path('work/3457_formI_QQ_one.txt').read_text().splitlines();lex=[s.sympify(l[4:].replace('^','**'))for l in lines if l.startswith('LEX ')];assert len(lex)==13;minimal=next(q for q in lex if q.free_symbols=={z}and s.degree(q,z)>1);poly=s.Poly(minimal,z,domain=s.QQ);poly=poly.monic();f=fmpq_poly([fmpq(str(poly.nth(i)))for i in range(poly.degree()+1)]);assert f.degree()==12 and f.gcd(f.derivative()).degree()==0
def native(expr):
 p=s.Poly(expr,z,domain=s.QQ);return fmpq_poly([fmpq(str(p.nth(i)))for i in range(p.degree()+1)])
values=[];coordinate_expr=[]
for var in variables:
 if var==z:expr=z
 else:
  row=next(q for q in lex if q.has(var)and q.free_symbols<={var,z});assert s.degree(row,var)==1;expr=s.cancel(-row.subs(var,0)/s.diff(row,var));assert expr.free_symbols<={z}
 values.append(native(expr)%f);coordinate_expr.append(str(expr))
C=[[fmpq_poly([])for j in range(12)]for i in range(12)]
for row,(i,j)in enumerate(PAIRS):
 cc=sum((values[k]*fmpq(str(N[row,k]))for k in range(12)),fmpq_poly([]))%f;C[i][j]=cc;C[j][i]=-cc
@functools.lru_cache(None)
def pf(ix):
 if not ix:return fmpq_poly([1])
 return sum((C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])*(-1 if j%2==0 else 1)for j in range(1,len(ix))),fmpq_poly([]))%f
for ix in __import__('itertools').combinations(range(12),8):assert not pf(ix)
Pmod=pf(tuple(range(6)));assert Pmod.gcd(f).degree()==0;cc,factors=f.factor();report={'status':'PASS_ALL12_EXACT_FIRST_FORM_X1_ORIGINAL_CYCLIC_RANK6_CONSTRUCTIONS_NOT_AS','minimal_polynomial':list(map(str,f)),'minimal_polynomial_degree':12,'separable':True,'rational_factor_degrees':[(q.degree(),e)for q,e in factors],'all495_original_Pfaffians_zero_in_etale_quotient':True,'original_P_unit_by_polynomial_gcd':True,'compact_coordinates_in_primitive_variable':coordinate_expr,'minimal_polynomial_even':all(not f[j]for j in range(1,13,2)),'AS_regularity_proved':False,'QQ_cover_membership_literals_not_yet_replayed':True,'seconds':time.monotonic()-st};Path('work/3458_first_form_exact_candidate_RUR.json').write_text(json.dumps(report,indent=2,default=int)+'\n');print('FRESH_RUR_CONSTRUCTION_PASS',report['rational_factor_degrees'],'even',report['minimal_polynomial_even'],time.monotonic()-st,flush=True)
