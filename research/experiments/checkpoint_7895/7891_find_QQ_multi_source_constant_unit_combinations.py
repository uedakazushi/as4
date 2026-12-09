from pathlib import Path
from flint import fmpq
import json,collections,sys,time
s=json.load(open(sys.argv[1]));rows=collections.defaultdict(list)
for r in s['records']:rows[r['word']].append(r)
start=time.monotonic();candidates=[];ranks={};checks=0
for w,rs in rows.items():
 # Nonconstant monomials precede 1. Basis polynomials retain their literal source provenance.
 rs.sort(key=lambda r:(len(r['N']),max(a+b for a,b,_ in r['N']),r['source']));basis={}
 for i,r in enumerate(rs):
  v={(a,b):fmpq(n)for a,b,n in r['N']};co={i:fmpq(1)}
  while v:
   p=max(v,key=lambda ex:(ex!=(0,0),sum(ex),ex));a=v[p]
   if p==(0,0):
    weights={j:c/a for j,c in co.items()if c};total={}
    for j,c in weights.items():
     for aa,bb,n in rs[j]['N']:total[(aa,bb)]=total.get((aa,bb),fmpq(0))+c*fmpq(n)
    total={ex:c for ex,c in total.items()if c};assert total=={(0,0):fmpq(1)};checks+=1
    candidates.append(dict(word=w,source_count=len(weights),coefficients=[dict(source=rs[j]['source'],QQ_weight=str(c),q=rs[j]['q'],e=rs[j]['e'],actual_N=rs[j]['N'])for j,c in weights.items()],scope='Exact sum QQ_weight*N=1 for hash-bound actual numerators. Full source combination and Gaussian pivot not applied.'))
    break
   if p not in basis:
    basis[p]=({ex:c/a for ex,c in v.items()},{j:c/a for j,c in co.items()});break
   b,bc=basis[p]
   for ex,c in b.items():
    nv=v.get(ex,fmpq(0))-a*c
    if nv:v[ex]=nv
    else:v.pop(ex,None)
   for j,c in bc.items():
    nv=co.get(j,fmpq(0))-a*c
    if nv:co[j]=nv
    else:co.pop(j,None)
  if candidates and candidates[-1]['word']==w:break
 ranks[w]=len(basis)
candidates.sort(key=lambda r:(r['source_count'],sum(len(c['actual_N'])for c in r['coefficients']),r['word']))
out=dict(status='PASS_EXACT_QQ_MULTI_SOURCE_NUMERATOR_CONSTANT_COMBINATIONS_CANDIDATES_ONLY',input_raw_sha256=s['input_raw_sha256'],rows_scanned=len(rows),rows_with_exact_unit_combination=len(candidates),exact_integer_rational_coefficient_checks=checks,source_support_histogram=dict(collections.Counter(r['source_count']for r in candidates)),candidates=candidates,seconds=time.monotonic()-start,scope='Each c_s/(q_s*product S21^e_s) is in R and a known unit when c_s is nonzero. Their actual source combination has row coefficient 1. No source column replacement, Gaussian step, target membership or AS theorem is claimed.')
Path(sys.argv[2]).write_text(json.dumps(out,indent=2)+'\n');print('MULTI_SOURCE_CONSTANT_SYNTHESIS',len(candidates),out['source_support_histogram'],out['seconds'])
