from pathlib import Path
from fractions import Fraction
import json,gzip,hashlib,time
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);B1=decode('work/7447_actual_delta_squared_virtual_source_virtual_source.bin.gz')[4000000000];B2=decode('work/7487_exact_second_virtual_source.bin.gz')[4000000000];L1=decode('work/7461_actual_exact_multiplier_prepass_multipliers.bin.gz');L2=decode('work/7497_actual_second_triangular_multipliers_multipliers.bin.gz');nativepath='/tmp/as4-research/7508_actual_three_anchors_lazy259_factorized.bin.gz';R=json.load(open('/tmp/as4-research/7508_actual_three_anchors_lazy259_report.json'));assert hashlib.file_digest(gzip.open(nativepath,'rb'),'sha256').hexdigest()==R['output_raw_sha256'];native=decode(nativepath);words=json.load(open('work/7554_exact_lazy230_domain_block_manifest.json'))['expression']['retained_word_rows'];checks=negative=0
for key in [211,216,232]:
 C=decode(f'work/7372_exact_anchor_source_{key}.bin.gz')[key];a1=L1[key].get(8858374144);a2=L2[key].get(8590983424)
 for w in words:
  terms=[]
  if w in C:terms.append(C[w])
  for a,B in [(a1,B1),(a2,B2)]:
   if a is not None and w in B:q,e,N=a;cq,ce,CN=B[w];terms.append((-q*cq,[x+y for x,y in zip(e,ce)],N*CN))
  if w in native[key]:q,e,N=native[key][w];terms.append((-q,e,N))
  assert not terms or not zz(terms),(key,w);checks+=1
 w=next(w for w in words if w in native[key]);q,e,N=native[key][w];assert q and N;badterms=[(q,e,N+1),(-q,e,N)];assert zz(badterms);negative+=1
report=dict(status='PASS_ACTUAL_THREE_SOURCE_TWO_BLOCK_BATCHED_FORMULA_ALL690_NATIVE_COORDINATES_AND_NONZERO_PERTURBATIONS',source_keys=[211,216,232],retained_words=230,all_exact_two_variable_ZZ_coordinate_comparisons=checks,actual_nonzero_coefficient_plusone_rejections=negative,native_two_successive_projection_report=R,native_snapshot_RAW_sha256=R['output_raw_sha256'],point_operator_preexisting_independent_QQ_checks='work/7505_exact_lazy259_fifteen_point_rowspace_binding.json',seconds=time.monotonic()-start,scope='Actual batched3termphysical-to-lazy230coefficient formula agrees with separate native successive projections at all690coordinates. Missing source cells are actual known zeros from complete source frames. No AS classification conclusion.');Path('work/7560_actual_lazy230_two_block_sum_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],checks,negative,report['seconds'],flush=True)
