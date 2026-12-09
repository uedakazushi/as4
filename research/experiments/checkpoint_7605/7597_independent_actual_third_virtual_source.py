from pathlib import Path
from fractions import Fraction
from flint import fmpz_mpoly
import json,gzip,hashlib,time
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);D=json.load(open('work/7596_actual_third_virtual_source_binding.json'));N=D['native_report'];Bfile=D['third_virtual_source'];assert hashlib.file_digest(gzip.open(Bfile,'rb'),'sha256').hexdigest()==N['output_raw_sha256'];B=decode(Bfile)[4000000000];frames=decode('/tmp/as4-research/7596_actual_five_source_physical261_frame.bin.gz');C=decode('/tmp/as4-research/7596_actual_five_source_current230_frame.bin.gz');L2=decode('work/7497_actual_second_triangular_multipliers_multipliers.bin.gz');B2=decode('work/7487_exact_second_virtual_source.bin.gz')[4000000000];W=json.load(open('work/7593_explicit_current230_unit_row_weights.json'))['winner'];weights={w['source_key']:(Fraction(w['q']),w['known_factor_powers'],fmpz_mpoly(w['unknown_numerator'],ctx))for w in W['weights']};words=json.load(open('work/7554_exact_lazy230_domain_block_manifest.json'))['expression']['retained_word_rows'];source_checks=0;combination_checks=0

def product(a,b):return(a[0]*b[0],[x+y for x,y in zip(a[1],b[1])],a[2]*b[2])
def minus(a):return(-a[0],a[1],a[2])
for key,col in C.items():
 assert 8858374144 not in frames[key];lam=L2[key].get(8590983424)
 for w in words:
  terms=[]
  if w in col:terms.append(col[w])
  if w in frames[key]:terms.append(minus(frames[key][w]))
  if lam and w in B2:terms.append(product(lam,B2[w]))
  assert not terms or not zz(terms),(key,w);source_checks+=1
negative=False
for w in words:
 terms=[product(weights[key],col[w])for key,col in C.items()if w in col]
 if w in B:terms.append(minus(B[w]))
 assert not terms or not zz(terms),w;combination_checks+=1
 if w!=W['row']and w in B and not negative:
  q,e,F=B[w];bad=list(terms);bad[-1]=(-q,e,F+1);assert zz(bad);negative=True
assert negative;u=B[W['row']];assert u[0]==1 and all(e==0 for e in u[1])and u[2]==ctx.constant(1);assert len(words)==230
R=dict(status='PASS_ACTUAL_THIRD_VIRTUAL_SOURCE_ALL230_ROW_INDEPENDENT_ZZ_CURRENT_FIVE_SOURCE_UPDATES_LITERAL_POOL_AND_UNIT1_PIVOT',parent_exact_lazy_manifest='work/7554_exact_lazy230_domain_block_manifest.json',physical_base_raw_sha256=D['physical_base_raw_sha256'],source_keys=list(C),source_coefficient_two_block_ZZ=source_checks,full_vector_source_combination_ZZ=combination_checks,actual_virtual_numerator_plusone_rejected=negative,pivot_row=W['row'],pivot_is_exact_one=True,all634_original_source_keys_must_be_retained=True,third_virtual_source=Bfile,third_virtual_source_raw_sha256=N['output_raw_sha256'],native_binding='work/7596_actual_third_virtual_source_binding.json',source_weights='work/7593_explicit_current230_unit_row_weights.json',seconds=time.monotonic()-start,scope='Exact virtual vector belongs to current230 original-source span. Redundant known-unit projection is now justified algebraically, but no whole634source projection or new primary has yet been materialized or adopted. No AS classification claim.');Path('work/7597_independent_actual_third_virtual_source_certificate.json').write_text(json.dumps(R,indent=2)+'\n');print(R['status'],source_checks,combination_checks,R['seconds'],flush=True)
