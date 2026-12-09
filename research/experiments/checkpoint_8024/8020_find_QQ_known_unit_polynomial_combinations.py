"""Exact QQ combinations aimed at approved S21 units, not only the polynomial 1."""
from pathlib import Path
from flint import fmpq
import json,collections,sys,time,sympy as S
k,t=S.symbols('k tau')
SF=[k,t,t-2,t-4,k*k-k*t+2*k+1,k-1,k+1,(k+5)*t-6*k+6,(5*k+1)*t+6*k-6,k-2,2*k-1,k-8,8*k-1,k-3,3*k-1,k-5,5*k-1,k+2,2*k+1,k+5,5*k+1]
def order(ex):return(ex!=(0,0),sum(ex),ex)
def clean(v):return{m:c for m,c in v.items()if c}
def targets():
 out=[];seen=set()
 for index,f in [(-1,S.Integer(1))]+list(enumerate(SF)):
  bound=4 if index==-1 else 2
  for degree in range(bound+1):
   for a in range(degree+1):
    b=degree-a;poly=S.Poly(S.expand(f*k**a*t**b),k,t,domain='ZZ')
    terms={(x,y):fmpq(int(c))for(x,y),c in poly.terms()};token=tuple(sorted((x,y,str(c))for(x,y),c in terms.items()))
    if token in seen:continue
    seen.add(token);powers=[0]*21;powers[0]=a;powers[1]=b
    if index>=0:powers[index]+=1
    out.append(dict(terms=terms,powers=powers,label=str(poly.as_expr())))
 return sorted(out,key=lambda a:(len(a['terms']),max(sum(x)for x in a['terms']),a['label']))
units=targets();data=json.load(open(sys.argv[1]));rows=collections.defaultdict(list)
for r in data['records']:rows[r['word']].append(r)
start=time.monotonic();candidates=[];ranks={};coefficient_checks=0
for word,rs in rows.items():
 rs.sort(key=lambda r:(len(r['N']),max(a+b for a,b,c in r['N']),r['source']))
 basis={}
 for index,row in enumerate(rs):
  v={(a,b):fmpq(n)for a,b,n in row['N']};co={index:fmpq(1)}
  while v:
   p=max(v,key=order);a=v[p]
   if p not in basis:
    basis[p]=({ex:c/a for ex,c in v.items()},{j:c/a for j,c in co.items()});break
   bv,bc=basis[p]
   for ex,c in bv.items():
    z=v.get(ex,fmpq(0))-a*c
    if z:v[ex]=z
    else:v.pop(ex,None)
   for j,c in bc.items():
    z=co.get(j,fmpq(0))-a*c
    if z:co[j]=z
    else:co.pop(j,None)
  possible=[]
  for target in units:
   v=target['terms'].copy();weights={}
   while v:
    p=max(v,key=order)
    if p not in basis:break
    a=v[p];bv,bc=basis[p]
    for ex,c in bv.items():
     z=v.get(ex,fmpq(0))-a*c
     if z:v[ex]=z
     else:v.pop(ex,None)
    for j,c in bc.items():
     z=weights.get(j,fmpq(0))+a*c
     if z:weights[j]=z
     else:weights.pop(j,None)
   if v:continue
   total={}
   for j,c in weights.items():
    for a,b,n in rs[j]['N']:total[(a,b)]=total.get((a,b),fmpq(0))+c*fmpq(n)
   assert clean(total)==target['terms'];coefficient_checks+=1
   possible.append((weights,target))
  if possible:
   weights,target=min(possible,key=lambda a:(len(a[0]),sum(len(rs[j]['N'])for j in a[0]),sum(a[1]['powers']),a[1]['label']))
   candidates.append(dict(word=word,source_count=len(weights),target_unit_polynomial=target['label'],target_unit_N=[[a,b,str(c)]for(a,b),c in target['terms'].items()],target_known_S21_powers=target['powers'],coefficients=[dict(source=rs[j]['source'],QQ_weight=str(c),q=rs[j]['q'],e=rs[j]['e'],actual_N=rs[j]['N'])for j,c in weights.items()]))
   break
 ranks[word]=len(basis)
candidates.sort(key=lambda a:(a['source_count'],sum(len(c['actual_N'])for c in a['coefficients']),sum(a['target_known_S21_powers']),a['word']))
out=dict(status='EXACT_QQ_SOURCE_NUMERATOR_COMBINATIONS_TO_APPROVED_KNOWN_UNIT_POLYNOMIALS_CANDIDATES_ONLY',input_raw_sha256=data['input_raw_sha256'],known_unit_polynomial_targets=len(units),rows_scanned=len(rows),rows_with_unit_candidate=len(candidates),exact_QQ_target_polynomial_rebuild_checks=coefficient_checks,source_support_histogram=dict(collections.Counter(a['source_count']for a in candidates)),candidates=candidates,seconds=time.monotonic()-start,matrix_operation_applied=False,unknown_polynomial_inverse_used=False)
Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+'\n')
print('QQ_KNOWN_UNIT_POLYNOMIAL_SYNTHESIS',len(candidates),out['source_support_histogram'],out['seconds'])
