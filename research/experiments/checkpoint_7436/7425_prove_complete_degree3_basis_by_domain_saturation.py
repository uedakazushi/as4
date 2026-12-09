from pathlib import Path
from fractions import Fraction
import json,gzip,hashlib,time
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);G=json.load(open('work/7405_independent_unit_row_relations.json'));unitrows=G['relations'][1:];assert len(unitrows)==7;res=json.load(open('work/7413_unit_elimination_residual.json'))['residual'][0];D=json.load(open('work/7424_fifteen_point_degree3_QQ_candidates.json'));K=json.load(open('work/7414_projected269_degree3_fifteen_point_kernel.json'));assert K['modular_rank']==2682 and K['modular_nullity']==8 and len(D['reconstructed'])==8;words=sorted(map(int,D['known_unit_row_weights']));assert len(words)==269;monos=list(map(tuple,D['monomials']));nm=len(monos)
def encoded(rows):
 lines=[str(len(rows))]
 for row in rows:
  terms=row['terms'];lines.append(str(len(terms))+' '+str(row['drop']))
  for x in terms:
   c=x['coefficient'];lines.append(str(x['word'])+' '+c['q']+' '+c['N'].replace(' ','').replace('**','^')+' '+' '.join(map(str,c['powers'])))
 return ('\n'.join(lines)+'\n').encode()
assert encoded(unitrows)==Path('work/7407_remaining_seven_cubic_literal_relations.txt').read_bytes();assert encoded([dict(drop=2097169,terms=res['terms'])])==Path('work/7417_nonunit_residual_literal_relation.txt').read_bytes()
archive=Path('research/experiments/checkpoint_7420')
def pinned_checkpoint_bytes(name):
 p=archive/name
 if p.exists():return p.read_bytes()
 return gzip.decompress(Path(str(p)+'.gz').read_bytes())
inputs=['work/7407_remaining_seven_cubic_literal_relations.txt','work/7417_nonunit_residual_literal_relation.txt','work/7410_actual_projected269_seven_cubic_relations_report.json','work/7417_actual_nonunit_residual_report.json']
for p in inputs:assert Path(p).read_bytes()==pinned_checkpoint_bytes(Path(p).name)
for p,count in [(inputs[2],7),(inputs[3],1)]:
 r=json.load(open(p));assert r['valid_relations']==count and r['input_raw_sha256']=='f6044de3ee5ceba969d7d422d76c0b43c4290540580dfd4340e1879ade3f1503'and r['sources']==634 and r['targets']==3;assert all(x['valid']and x['successful_integer_identities']==637 and x['actual_target_plusone_negatives']==3 for x in r['relations'])
def triple(c):return(Fraction(c['q']),list(c['powers']),pol(c['N']))
def mul(a,b):return(a[0]*b[0],[x+y for x,y in zip(a[1],b[1])],a[2]*b[2])
def neg(a):return(-a[0],a[1],a[2])
U=[{x['word']:triple(x['coefficient'])for x in row['terms']}for row in unitrows];drops=[row['drop']for row in unitrows];R={x['word']:triple(x['coefficient'])for x in res['terms']};lastdrop=2097169;g=R[lastdrop];assert g[2] and not g[2].is_one()
for j,(drop,row)in enumerate(zip(drops,U)):
 q,e,N=row[drop];assert q==1 and not any(e)and str(N)=='1';assert all(w not in row for w in drops if w!=drop);assert 4144 not in row
assert all(w not in R for w in drops+[4144]);assert set().union(set(R),*(set(row)for row in U))<=set(words)
free=[col[-1][0]for col in K['complete_modular_kernel']];proofs=[];total=0;nonempty=0;negatives=0
for candidate_index,candidate in enumerate(D['reconstructed']):
 co=list(map(Fraction,candidate['QQ_coefficients']));v={}
 for i,w in enumerate(words):
  qs=co[i*nm:(i+1)*nm];den=1
  from math import lcm
  for q in qs:den=lcm(den,q.denominator)
  N=ctx.from_dict({m:int(q*den)for m,q in zip(monos,qs)if q})
  if N:v[w]=(Fraction(1,den),[0]*15,N)
 alpha=[v.get(drop)for drop in drops];checked=0;real_negative=False
 for w in words:
  terms=[]
  if w in v:terms.append(mul(g,v[w]))
  for a,row in zip(alpha,U):
   if a and w in row:terms.append(neg(mul(g,mul(a,row[w]))))
  if w in R:
   if lastdrop in v:terms.append(neg(mul(v[lastdrop],R[w])))
   for a,row in zip(alpha,U):
    if a and lastdrop in row:terms.append(mul(mul(a,row[lastdrop]),R[w]))
  if terms:assert not zz(terms),(candidate_index,w);nonempty+=1
  checked+=1
  if not real_negative and w in v and w not in drops+[lastdrop]:
   assert zz(terms+[g]);real_negative=True;negatives+=1
 assert checked==269 and real_negative;total+=checked;proofs.append(dict(kernel_column=candidate['kernel_column'],all_coordinate_ZZ_identities=checked,real_nonpivot_coefficient_plusone_rejected=True))
# Reconstructed canonical free coordinates give an exact QQ identity minor.
by_column={x['kernel_column']:x for x in D['reconstructed']}
for j in range(8):assert[Fraction(by_column[j]['QQ_coefficients'][i])for i in free]==[Fraction(i==j)for i in range(8)]
report=dict(status='PASS_COMPLETE_RAW_TOTAL_DEGREE_AT_MOST_THREE_GLOBAL_COVECTOR_SPACE_EXACTLY_EIGHT_BY_COEFFICIENT_DOMAIN_SATURATION',rows=269,variables=2690,modular_rank_lower_bound=2682,characteristic_zero_dimension_upper_bound=8,independent_global_QQ_basis_count=8,exact_QQ_identity_free_minor=free,coordinate_operator_ZZ_identities=total,nonempty_coordinate_operator_ZZ_identities=nonempty,real_candidate_coefficient_plusone_rejections=negatives,proofs=proofs,domain_scale=dict(q=str(g[0]),known_factor_powers=g[1],unknown_numerator=str(g[2])),algebraic_certificate='For unit relations u_s with distinct coefficient-one drops d_s, set alpha_s=v[d_s] and vprime=v-sum alpha_s*u_s. For global residual r with r[d_s]=0 and g=r[d8]!=0, verify g*vprime=vprime[d8]*r in R at all269 coordinates using denominator-cleared ZZ polynomials. Thus g*(v.V)=0 for every actual source/target V, and the coefficient domain implies v.V=0. No inverse of g is used.',all_eight_source_relations_bound_to_full_actual_same_primary_RAW=True,full_actual_positive_source_relation_count=8,unknown_factor_kplus2_not_inverted=True,coefficient_domain_only_not_AS_domain=True,bounded_modular_upper_bound_source='work/7414_projected269_degree3_fifteen_point_kernel.json',input_hashes={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in inputs+['work/7424_fifteen_point_degree3_QQ_candidates.json','work/7414_projected269_degree3_fifteen_point_kernel.json']},seconds=time.monotonic()-start,scope='Complete basis only in raw total polynomial coefficient degree<=3 on this269-row primary. Not all rational covectors, target source-module membership, AS exclusion or full classification.');Path('work/7425_complete_degree3_basis_domain_saturation_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],total,nonempty,report['seconds'],flush=True)
