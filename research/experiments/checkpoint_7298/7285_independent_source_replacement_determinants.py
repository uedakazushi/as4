from pathlib import Path
import sympy as S,json
k,t=S.symbols('k tau');f=[S.sympify(x,locals={'k':k,'tau':t})for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']]
def unit(a):
 n,d=S.fraction(S.cancel(a))
 if n==0:return False
 for p in [n,d]:
  P=S.Poly(p,k,t,domain='QQ')
  for F in f:
   D=S.Poly(F,k,t,domain='QQ')
   while P.total_degree()>0 and P.rem(D).is_zero:P=P.exquo(D)
  if P.total_degree()!=0:return False
 return True
records=[]
for name in ['unit_product','nonunit_other']:
 prefix='work/7282_'+name;w=json.load(open(prefix+'_auto_unitizer_0_row_witness.json'))['witness'];weights={a['source_key']:S.Rational(a['q'])*S.sympify(a['unknown_numerator'],locals={'k':k,'tau':t})*S.prod(F**e for F,e in zip(f,a['powers']))for a in w['weights']};keys=[10,11];pc=int(Path(prefix+'_operators.txt').read_text().split()[1]);j=keys.index(pc);M=S.eye(2);M[:,j]=S.Matrix([weights.get(key,0)for key in keys]);assert S.cancel(M.det()-weights[pc])==0 and unit(M.det());assert(S.simplify(M*M.inv()-S.eye(2)))==S.zeros(2)
 for a in M.inv():
  assert unit(1/S.fraction(S.cancel(a))[1])
 records.append(dict(fixture=name,determinant=str(S.factor(M.det())),determinant_independently_known_R15_unit=True,explicit_inverse_matrix_has_only_declared_unit_denominators=True))
a=k+t;pt0={k:5,t:-5};pt1={k:5,t:-4};assert all(F.subs(p)!=0 for F in f for p in [pt0,pt1]);assert a.subs(pt0)==0 and(1-a).subs(pt1)==0;assert not unit(a)and not unit(1-a)
C=S.Matrix([[1,1],[k+7,t+9]]);U=S.Matrix([[a,0],[1-a,1]]);new=C*U;assert new[0,0]==1;assert C.subs(pt0).rank()==2 and new.subs(pt0).rank()==1
r=dict(status='PASS_INDEPENDENT_SYMPY_UNIMODULAR_SOURCE_REPLACEMENT_MATRICES_AND_ACTUAL_UNIT_ROW_NONUNIT_DETERMINANT_SPECIAL_FIBER_SPAN_LOSS',positive_controls=records,counterexample={'original_columns':str(C),'replacement':str(U),'point':{'k':5,'tau':-5},'all15_units_nonzero':True,'pivot_row_value':1,'original_span_rank':2,'replacement_span_rank':1},scope='General exact coefficient-ring/source-span controls, no new ASclassification claim.');Path('work/7285_independent_source_replacement_determinants.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
