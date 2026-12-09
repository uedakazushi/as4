from pathlib import Path
import sympy as S,json
from fractions import Fraction
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);F=[S.sympify(x,locals={'k':k,'tau':t})for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']];D=json.load(open('work/7320_seven_low_degree_modular_row_proposals.json'));original=[{w:S.sympify(c,locals={'k':k,'tau':t})for w,c in zip(r['exact_source_anchor_proposal']['rows'],r['exact_source_anchor_proposal']['coefficients'])}for r in D['records']];words=sorted(set().union(*(set(x)for x in original)));drops=[73729,4114,536936449];M=S.Matrix([[row.get(w,0)for w in words]for row in original]);U=S.eye(3);pivots=[]
for i,drop in enumerate(drops):
 col=words.index(drop);pivot=S.cancel(M[i,col]);pivots.append(str(pivot));assert pivot!=0
 for j in range(len(words)):M[i,j]=S.cancel(M[i,j]/pivot)
 for j in range(3):U[i,j]=S.cancel(U[i,j]/pivot)
 for r in range(3):
  if r==i:continue
  a=M[r,col]
  for j in range(len(words)):M[r,j]=S.cancel(M[r,j]-a*M[i,j])
  for j in range(3):U[r,j]=S.cancel(U[r,j]-a*U[i,j])
assert all(S.cancel(M[i,words.index(d)]-(1 if i==j else 0))==0 for i in range(3)for j,d in enumerate(drops))
def codec(a):
 n,d=S.fraction(S.cancel(a));pn=S.Poly(n,k,t,domain='QQ');pd=S.Poly(d,k,t,domain='QQ');e=[0]*15
 for i,f in enumerate(F):
  pf=S.Poly(f,k,t,domain='QQ')
  while pd.total_degree()>0 and pd.rem(pf).is_zero:pd=pd.exquo(pf);e[i]-=1
  while not pn.is_zero and pn.total_degree()>0 and pn.rem(pf).is_zero:pn=pn.exquo(pf);e[i]+=1
 assert pd.total_degree()==0,'unknown denominator '+str(a)
 den,integer=pn.clear_denoms();content,prim=integer.primitive();q=S.cancel(content/den/pd.as_expr());N=prim.as_expr()
 if N!=0 and S.Poly(N,k,t).LC()<0:N=-N;q=-q
 assert S.cancel(q*N*S.prod(f**x for f,x in zip(F,e))-a)==0
 return dict(q=str(q),N=str(N),powers=e)
UC=[[codec(U[i,j])for j in range(3)]for i in range(3)];out=[];checks=0;negative=False
for i in range(3):
 row=[]
 for j,w in enumerate(words):
  c=codec(M[i,j]);rhs=[]
  if M[i,j]!=0:rhs.append((Fraction(c['q']),c['powers'],pol(c['N'])))
  for s in range(3):
   if original[s].get(w,0)!=0 and U[i,s]!=0:
    a=UC[i][s];rhs.append((-Fraction(a['q']),a['powers'],pol(a['N'])*pol(str(original[s][w]))))
  if rhs:
   assert not zz(rhs),(i,w);checks+=1
   if not negative and M[i,j]!=0:
    bad=list(rhs);q,e,N=bad[0];bad[0]=(q,e,N+1);assert zz(bad);negative=True
  if M[i,j]!=0:row.append(dict(word=w,coefficient=c))
 out.append(dict(drop=drops[i],terms=row))
assert negative;lines=['3']
for r in out:
 lines.append(f'{len(r["terms"])} {r["drop"]}')
 for x in r['terms']:
  c=x['coefficient'];lines.append(str(x['word'])+' '+c['q']+' '+c['N'].replace(' ','').replace('**','^')+' '+' '.join(map(str,c['powers'])))
Path('work/7324_three_independent_literal_unit_row_relations.txt').write_text('\n'.join(lines)+'\n');report=dict(status='PASS_THREE_RELATION_KNOWN_UNIT_GAUSS_JORDAN_ALL_OPERATOR_TWO_VARIABLE_INTEGER_IDENTITIES_AND_COEFFICIENT_PLUS_ONE_REJECTION',original_parent_full_augmented_certificate='work/7323_parent_lifted_actual_all_column_check_report.json',original_covectors_on_actual_Cp_zero='work/7322_parent_lifted_three_row_relations.json',pivots=pivots,drops=drops,U=UC,relations=out,independent_two_variable_ZZ_operator_identities=checks,actual_constructed_coefficient_plus_one_rejected=negative,all_other_drop_rows_absent_from_each_relation=True,source_kernel_field_assumptions_not_added=True,scope='Independent unit row relations derived from full actual parent kernel and ell(Cp)=0. Actual candidate projection and its full-parent inverse still pending.');Path('work/7324_three_independent_unit_row_relations.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],checks,flush=True)
