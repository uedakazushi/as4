from pathlib import Path
from fractions import Fraction
from flint import fmpz_mpoly
import json,gzip,hashlib,time,shutil
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);exec(h[h.index('def zz('):h.index('words=set(cp)')]);framepath='/tmp/as4-research/7484_four_contributor_physical261.bin.gz';Bpath='/tmp/as4-research/7486_second_virtual_source_virtual_source.bin.gz';nativepath='/tmp/as4-research/7486_second_virtual_source_report.json';frame=decode(framepath);B=decode(Bpath)[4000000000];R=json.load(open('work/7484_four_contributor_physical261_binding.json'));G=json.load(open('work/7485_four_virtual260_contributors_report.json'));N=json.load(open(nativepath));M=json.load(open('work/7462_actual_virtual_delta_squared_projection_verified_virtual_matrix.json'));W0=json.load(open('work/7483_virtual260_tau_square_tau_minusfour_unit_search.json'))['winner'];W={x['source_key']:(Fraction(x['q']),x['known_factor_powers'],fmpz_mpoly(x['unknown_numerator'],ctx))for x in W0['weights']};assert set(W)==set(frame);assert R['parent_raw_sha256']==M['physical_base_raw_sha256'];assert G['parent_input_raw_sha256']==G['output_raw_sha256']==R['frame_raw_sha256']==N['source_frame_raw_sha256'];assert G['actual_updated_coefficient_ZZ_identities']==0 and G['pivot_row']==M['pivot_row'];assert hashlib.file_digest(gzip.open(framepath,'rb'),'sha256').hexdigest()==R['frame_raw_sha256'];assert hashlib.file_digest(gzip.open(Bpath,'rb'),'sha256').hexdigest()==N['output_raw_sha256'];words=json.load(open('work/7467_exact_virtual_point_operator_cache.json'))['virtual_ambient_words'];assert len(words)==260;neg=False;classes=[]
for key,(q,e,F)in W.items():
 rem=F
 for f in sf:
  while rem.total_degree()>0:
   quotient,remainder=divmod(rem,f)
   if remainder:break
   rem=quotient
 unit=rem.total_degree()==0;classes.append(dict(source_key=key,weight_known_unit=unit));assert M['pivot_row']not in frame[key]
for word in words:
 terms=[]
 for key,(q,e,F)in W.items():
  if word in frame[key]:cq,ce,CN=frame[key][word];terms.append((q*cq,[a+b for a,b in zip(e,ce)],F*CN))
 if word in B:q,e,F=B[word];terms.append((-q,e,F))
 assert terms and not zz(terms)
 if not neg and word!=W0['row']:
  bad=list(terms);q,e,F=B[word];bad[-1]=(-q,e,F+1);assert zz(bad);neg=True
p=B[W0['row']];powers=[0]*15;powers[1]=2;powers[3]=1;assert p[0]==1 and list(p[1])==powers and p[2]==ctx.constant(1);assert M['pivot_row']not in B and not any(r['weight_known_unit']for r in classes)
for src,dst in [(framepath,'work/7487_exact_four_source_contributor_frame.bin.gz'),(Bpath,'work/7487_exact_second_virtual_source.bin.gz'),(nativepath,'work/7487_native_second_virtual_source_report.json')]:shutil.copy2(src,dst)
r=dict(status='PASS_ALL260_ACTUAL_SECOND_VIRTUAL_SOURCE_ROWS_INDEPENDENT_ZZ_NONPIVOT_PLUSONE_KNOWN_UNIT_TAU_SQUARED_TAU_MINUSFOUR',parent_verified_virtual_manifest='work/7462_actual_virtual_delta_squared_projection_verified_virtual_matrix.json',parent_logical_raw_sha256=M['logical_raw_sha256'],physical_base_raw_sha256=M['physical_base_raw_sha256'],source_keys=sorted(W),source_frame_raw_sha256=R['frame_raw_sha256'],B_raw_sha256=N['output_raw_sha256'],logical_rows=260,all_independent_ZZ_rows=260,real_nonpivot_plusone_rejected=neg,pivot_row=W0['row'],pivot_known_factor_powers=powers,weight_classes=classes,all_original_sources_must_be_retained=True,all_four_contributors_unchanged_by_first_projection=True,all_four_contributors_zero_at_first_pivot=True,source_vector_zero_at_first_pivot=True,artifact_hashes={str(p):hashlib.file_digest(p.open('rb'),'sha256').hexdigest()for p in map(Path,['work/7487_exact_four_source_contributor_frame.bin.gz','work/7487_exact_second_virtual_source.bin.gz','work/7484_tau_square_tau_minusfour_source_weights.txt'])},seconds=time.monotonic()-start,scope='Full exact source-vector membership and known-unit pivot. No global second child RAW/gzip stream has been generated. Further projection may be defined lazily by the proved arbitrary-commutative-ring lemma; no physical child or full byte-inverse claim.');Path('work/7487_independent_second_virtual_source_certificate.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
