from pathlib import Path
from fractions import Fraction
from functools import lru_cache
import sympy as S,json,time
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);F=[S.sympify(x,locals={'k':k,'tau':t})for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']];PF=[S.Poly(f,k,t,domain='QQ')for f in F];data=json.load(open('work/7404_independent_degree3_anchor_check.json'));original=[]
for r in data['accepted']:
 original.append({x['word']:S.cancel(S.Rational(x['coefficient_q'])*S.sympify(x['coefficient_unknown_numerator'],locals={'k':k,'tau':t})*S.prod(f**e for f,e in zip(F,x['coefficient_known_factor_powers'])))for x in r['weights']})
words=sorted(set().union(*(set(x)for x in original)));nr=len(original);M=S.Matrix([[row.get(w,0)for w in words]for row in original]);U=S.eye(nr)
@lru_cache(None)
def codec(a):
 n,d=S.fraction(S.cancel(a));pn=S.Poly(n,k,t,domain='QQ');pd=S.Poly(d,k,t,domain='QQ');e=[0]*15
 for i,pf in enumerate(PF):
  while pd.total_degree()>0 and pd.rem(pf).is_zero:pd=pd.exquo(pf);e[i]-=1
  while not pn.is_zero and pn.total_degree()>0 and pn.rem(pf).is_zero:pn=pn.exquo(pf);e[i]+=1
 assert pd.total_degree()==0,'unknown denominator '+str(a)
 den,integer=pn.clear_denoms();content,prim=integer.primitive();q=S.cancel(content/den/pd.as_expr());N=prim.as_expr()
 if N!=0 and S.Poly(N,k,t).LC()<0:N=-N;q=-q
 assert S.cancel(q*N*S.prod(f**x for f,x in zip(F,e))-a)==0
 return dict(q=str(q),N=str(N),powers=e)
def unit(a):return a!=0 and not S.sympify(codec(a)['N']).free_symbols
drops=[];pivots=[]
for i in range(nr):
 choices=[]
 for row in range(i,nr):
  support=sum(M[row,j]!=0 for j in range(len(words)))
  for col,w in enumerate(words):
   if w not in drops and unit(M[row,col]):choices.append((support,len(str(M[row,col])),row,col))
 if not choices:break
 _,_,row,col=min(choices)
 if i==0:
  first=[choice for choice in choices if words[choice[3]]==4144 and choice[2]==0];assert first;_,_,row,col=min(first)
 if row!=i:M.row_swap(row,i);U.row_swap(row,i)
 pivot=S.cancel(M[i,col]);pivots.append(str(pivot));drops.append(words[col]);assert unit(pivot)
 for j in range(len(words)):M[i,j]=S.cancel(M[i,j]/pivot)
 for j in range(nr):U[i,j]=S.cancel(U[i,j]/pivot)
 for row in range(nr):
  if row==i:continue
  a=M[row,col]
  if not a:continue
  for j in range(len(words)):M[row,j]=S.cancel(M[row,j]-a*M[i,j])
  for j in range(nr):U[row,j]=S.cancel(U[row,j]-a*U[i,j])
 print('UNIT_GJ_STEP',i,'drop',words[col],'pivot',pivot,flush=True)
n=len(drops);assert n and all(M[i,words.index(d)]==(1 if i==j else 0)for i in range(n)for j,d in enumerate(drops));UC=[[codec(U[i,j])for j in range(nr)]for i in range(n)];out=[];checks=0;negative=False
for i in range(n):
 row=[]
 for j,w in enumerate(words):
  c=codec(M[i,j]);terms=[]
  if M[i,j]!=0:terms.append((Fraction(c['q']),c['powers'],pol(c['N'])))
  for s in range(nr):
   if original[s].get(w,0)!=0 and U[i,s]!=0:
    a=UC[i][s];oc=codec(original[s][w]);terms.append((-Fraction(a['q'])*Fraction(oc['q']),[x+y for x,y in zip(a['powers'],oc['powers'])],pol(a['N'])*pol(oc['N'])))
  if terms:
   assert not zz(terms),(i,w);checks+=1
   if not negative and M[i,j]!=0:
    bad=list(terms);q,e,N=bad[0];bad[0]=(q,e,N+1);assert zz(bad);negative=True
  if M[i,j]!=0:row.append(dict(word=w,coefficient=c))
 out.append(dict(drop=drops[i],terms=row))
assert negative;lines=[str(n)]
for r in out:
 lines.append(f'{len(r["terms"])} {r["drop"]}')
 for x in r['terms']:
  c=x['coefficient'];lines.append(str(x['word'])+' '+c['q']+' '+c['N'].replace(' ','').replace('**','^')+' '+' '.join(map(str,c['powers'])))
Path('work/7405_independent_literal_unit_row_relations.txt').write_text('\n'.join(lines)+'\n');report=dict(status='PASS_KNOWN_UNIT_GAUSS_JORDAN_ALL_OPERATOR_ZZ_IDENTITIES_REAL_PLUS_ONE_REJECTED_FULL_ACTUAL_ORIGINAL_RELATIONS_PENDING',original_full_actual_certificate='work/7408_actual_projected269_cubic_relations_report.json',input_relation_count=nr,pivots=pivots,drops=drops,U=UC,relations=out,independent_two_variable_ZZ_operator_identities=checks,actual_coefficient_plus_one_rejected=negative,all_other_drop_rows_absent_from_each_relation=True,no_unknown_inverse=True,seconds=time.monotonic()-start,scope='Exact derived unit row relations. Adoption requires all original full source/target identities and full projected parent byte inverse.');Path('work/7405_independent_unit_row_relations.json').write_text(json.dumps(report,indent=2)+'\n');print('UNIT_GJ_COMPLETE',n,checks,report['seconds'],flush=True)
