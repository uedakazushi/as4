from pathlib import Path
from fractions import Fraction
from flint import fmpz_mpoly
import json,gzip,hashlib,time
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);framepath='work/7445_actual_five_full_source_frame.bin.gz';Bpath='work/7447_actual_delta_squared_virtual_source_virtual_source.bin.gz';frame=decode(framepath);B=decode(Bpath)[4000000000];raw=json.load(open('work/7445_actual_five_full_source_frame.json'));native=json.load(open('work/7447_actual_delta_squared_virtual_source_report.json'));weights=json.load(open('work/7444_actual_delta_squared_source_combination.json'))['winner']['weights'];W={x['source_key']:(Fraction(x['q']),x['known_factor_powers'],fmpz_mpoly(x['unknown_numerator'],ctx))for x in weights};assert set(frame)==set(W);parent=json.load(open('work/7438_full_actual_nonunit_domain_projection_inverse_binding.json'));assert raw['parent_raw_sha256']==parent['child_raw_sha256'];assert hashlib.file_digest(gzip.open(framepath,'rb'),'sha256').hexdigest()==raw['frame_raw_sha256']==native['source_frame_raw_sha256'];assert hashlib.file_digest(gzip.open(Bpath,'rb'),'sha256').hexdigest()==native['output_raw_sha256'];words=sorted(x['row']for x in json.load(open('work/7430_actual262_source_ideal_pool.json'))['pools']if x['row']!=2097169);assert len(words)==261;negative=False
for word in words:
 terms=[]
 for key,(q,e,N)in W.items():
  if word in frame[key]:cq,ce,CN=frame[key][word];terms.append((q*cq,[a+b for a,b in zip(e,ce)],N*CN))
 if word in B:q,e,N=B[word];terms.append((-q,e,N))
 assert terms and not zz(terms),word
 if word!=8858374144 and not negative:
  bad=list(terms)
  if word in B:q,e,N=B[word];bad[-1]=(-q,e,N+1)
  else:bad.append((Fraction(-1),[0]*15,ctx.constant(1)))
  assert zz(bad);negative=True;negativeword=word
assert negative;g=B[8858374144];assert g[0]==1 and g[1]==tuple([0,0,0,0,2]+[0]*10)and str(g[2])=='1';assert json.load(open('work/7443_delta_square_source_weight_classification.json'))['all_original_sources_must_be_retained'];r=dict(status='PASS_ACTUAL_ALL261_ROW_FIVE_SOURCE_VIRTUAL_VECTOR_INDEPENDENT_TWO_VARIABLE_ZZ_REAL_NONPIVOT_PLUSONE_AND_DELTA_SQUARED_KNOWN_UNIT',source_keys=sorted(W),parent_raw_sha256=parent['child_raw_sha256'],input_frame_RAW_verified=True,B_RAW_verified=True,logical_rows=261,all_independent_row_ZZ_identities=261,real_nonpivot_plusone_rejected=True,negative_word=negativeword,unit_pivot_row=8858374144,unit_pivot_known_factor_powers=list(g[1]),all_weights_nonunit=True,requires_all_original_source_columns_retained=True,artifact_hashes={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in [framepath,Bpath,'work/7443_delta_square_actual_source_weights.txt','work/7443_delta_square_source_weight_classification.json']},seconds=time.monotonic()-start,scope='Exact full actual source-vector membership with a known-unit row. No source replacement determinant assumed. Actual redundant-source Gaussian forward and whole parent byte inverse pending.');Path('work/7451_independent_actual_virtual_source_certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
