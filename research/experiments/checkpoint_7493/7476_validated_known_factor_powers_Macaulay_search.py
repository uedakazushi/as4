from pathlib import Path
from fractions import Fraction
from math import lcm
from flint import fmpq_mat,fmpz_mpoly
import json,time,hashlib,sys
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);start=time.monotonic();poolpath=sys.argv[2]if len(sys.argv)>2 else'work/7430_actual262_source_ideal_pool.json';outprefix=sys.argv[3]if len(sys.argv)>3 else'work/7432_bounded_source_row_ideal_Macaulay_search';D=json.load(open(poolpath));assert D['all_source_known_unit_entries']==0;customtargets=True;targets=[ctx.constant(1)]+[F**m for F in sf for m in range(1,5)];assert all(any(T==F**m for F in sf for m in range(1,5))or T==ctx.constant(1)for T in targets);budget=float(sys.argv[1])if len(sys.argv)>1 else 150;rows=[r for r in D['pools']if len(r['entries'])>=2 and r['row']!=2097169];eligible=set(json.load(open('work/7439_small_source_pool_unknown_gcd_audit.json'))['gcd_one_rows']);rows=[r for r in rows if r['row']in eligible]if poolpath=='work/7430_actual262_source_ideal_pool.json'else rows;rows.sort(key=lambda r:(r['entries'][0]['degree'],r['entries'][min(3,len(r['entries'])-1)]['degree'],-len(r['entries']),r['row']));attempts=[];winner=None
for row in rows:
 if time.monotonic()-start>budget:break
 entries=row['entries'];gens=[fmpz_mpoly(x['N'],ctx)for x in entries];gd=[{tuple(map(int,m)):int(c)for m,c in p.to_dict().items()}for p in gens]
 for degree in range(int(sys.argv[5])+1 if len(sys.argv)>5 else 4):
  if time.monotonic()-start>budget:break
  monos=[(a,d-a)for d in range(degree+1)for a in range(d+1)];exponents=set()
  for g in gd:
   for x,y in g:
    for a,b in monos:exponents.add((x+a,y+b))
  for F in targets:exponents.update(tuple(map(int,m))for m in F.to_dict())
  exponents=sorted(exponents);index={m:i for i,m in enumerate(exponents)};nv=len(gens)*len(monos);A=fmpq_mat(len(exponents),nv+len(targets))
  for j,g in enumerate(gd):
   for mb,(a,b)in enumerate(monos):
    for(x,y),c in g.items():A[index[(x+a,y+b)],j*len(monos)+mb]=c
  for j,F in enumerate(targets):
   for m,c in F.to_dict().items():A[index[tuple(map(int,m))],nv+j]=int(c)
  R,rank=A.rref();pivotrows=[];zero_A=[]
  for i in range(R.nrows()):
   pivot=next((j for j in range(nv)if R[i,j]),None)
   if pivot is None:zero_A.append(i)
   else:pivotrows.append((i,pivot))
  found=[]
  for tj,F in enumerate(targets):
   if all(not R[i,nv+tj]for i in zero_A):found.append(tj)
  attempts.append(dict(row=row['row'],degree=degree,source_count=len(gens),unknowns=nv,coefficient_rows=len(exponents),rank_A=len(pivotrows),known_unit_targets_in_exact_QQ_span=found,seconds=time.monotonic()-start))
  print('ROW_MACAULAY',row['row'],'d',degree,'shape',len(exponents),nv,'found',found,flush=True)
  if not found:continue
  tj=min(found,key=lambda j:(targets[j].total_degree(),len(str(targets[j]))));solution=[Fraction(0)]*nv
  for i,j in pivotrows:solution[j]=Fraction(str(R[i,nv+tj]))
  weights=[];polynomial_weights=[];terms=[];negative=False
  for j,entry in enumerate(entries):
   co=solution[j*len(monos):(j+1)*len(monos)];den=lcm(*(q.denominator for q in co));N=ctx.from_dict({m:int(q*den)for m,q in zip(monos,co)if q})
   if not N:continue
   q=Fraction(1,den);terms.append((q,N*gens[j]));weights.append(dict(source_key=entry['source_key'],q=str(q/Fraction(entry['q'])),unknown_numerator=str(N),known_factor_powers=[-e for e in entry['known_factor_powers']]));polynomial_weights.append(dict(source_key=entry['source_key'],q=str(q),N=str(N),source_unknown_numerator=entry['N']))
  den=lcm(*(q.denominator for q,N in terms));total=ctx.constant(0)
  for q,N in terms:total+=N*int(q*den)
  assert total==targets[tj]*den
  # Independent Sympy QQ polynomial reconstruction, then an actual source numerator perturbation.
  symzero=S.Integer(0)
  for x in polynomial_weights:symzero+=S.Rational(x['q'])*S.sympify(x['N'].replace('^','**'),locals={'k':k,'tau':t})*S.sympify(x['source_unknown_numerator'].replace('^','**'),locals={'k':k,'tau':t})
  targetexpr=S.sympify(str(targets[tj]).replace('^','**'),locals={'k':k,'tau':t});assert S.Poly(symzero-targetexpr,k,t,domain='QQ').is_zero;perturb=polynomial_weights[0];assert not S.Poly(symzero-targetexpr+S.Rational(perturb['q'])*S.sympify(perturb['N'].replace('^','**'),locals={'k':k,'tau':t}),k,t,domain='QQ').is_zero
  winner=dict(row=row['row'],Macaulay_multiplier_degree_bound=degree,target_known_unit=str(targets[tj]),target_known_factor_index=None if customtargets or tj==0 else tj-1,target_is_explicit_known_unit_product=customtargets,weights=weights,raw_polynomial_weights=polynomial_weights,exact_QQ_FLINT_integer_cleared_identity=True,independent_Sympy_QQ_identity=True,actual_source_numerator_plusone_rejected=True,requires_complete_actual_source_combination_and_forward_inverse_checks=True,redundant_source_engine_may_be_required=True);print('EXACT_SOURCE_ROW_UNIT_WITNESS',row['row'],'support',len(weights),'target',targets[tj],flush=True);break
 if winner:break
r=dict(status='BOUNDED_EXACT_SOURCE_ROW_IDEAL_UNIT_COMBINATION_DISCOVERY_ONLY'if winner else'BOUNDED_SOURCE_ROW_IDEAL_SEARCH_NO_WITNESS_WITHIN_BUDGET',winner=winner,attempts=attempts,budget_seconds=budget,seconds=time.monotonic()-start,input_pool_sha256=hashlib.file_digest(open(poolpath,'rb'),'sha256').hexdigest(),input_primary_raw_sha256=D['input_raw_sha256'],scope='Exact row-coordinate source combination only. No full source vector, Gaussian pivot, R-module span replacement, AS exclusion or classification claim. If no coefficient weight is a known unit, all original sources must be retained through the proved redundant-source projection lemma. A failed bounded search is not nonexistence.');Path(outprefix+'.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
