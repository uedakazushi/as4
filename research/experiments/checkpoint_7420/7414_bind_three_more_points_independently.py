from pathlib import Path
from fractions import Fraction
import json,gzip,hashlib,time
start=time.monotonic();r=json.load(open('work/7411_actual_projected269_three_more_points.json'));assert r['input_raw_sha256']==json.load(open('work/7403_actual_one_degree3_unit_row_projection_report.json'))['output_raw_sha256']and(r['sources'],r['targets'],r['rows'])==(634,3,269)
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);frames={};paths=['work/7330_actual_eight_full_source_frame.bin.gz','work/7336_actual_two_counterexample_full_source_frame.bin.gz','work/7339_actual_counterexample1267_full_source_frame.bin.gz']
for p in paths:frames.update(decode(p))
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')]);old=json.load(open('work/7344_degree2_raw.json'));drops=set(json.load(open('work/7381_independent_unit_row_relations.json'))['drops'])|{4144};words=[w for w in sorted(map(int,old['known_unit_row_weights']))if w not in drops];checks=0;bindings=[]
for point in r['points']:
 path=Path(point['cache']);K,T,ns,nt,out,rows=decodepoint(path);assert(K,T,ns,nt)==(point['kappa'],point['tau'],634,3)and rows==words
 assert hashlib.file_digest(gzip.open(path,'rb'),'sha256').hexdigest()==point['output_raw_sha256'];assert len(out)==637
 sv=[int(f(K,T))for f in sf];assert all(sv)
 for key,col in frames.items():
  for w in words:
   v=col.get(w)
   if v:
    q,e,N=v;value=q*int(N(K,T))
    for f,a in zip(sv,e):value*=Fraction(f)**a
   else:value=Fraction(0)
   assert value==out[key].get(w,Fraction(0)),(K,T,key,w);checks+=1
 point.update(compressed_bytes=path.stat().st_size,compressed_sha256=hashlib.file_digest(path.open('rb'),'sha256').hexdigest());bindings.append(point)
report=dict(status='PASS_THREE_EXACT_QQ_POINT_MATRICES_CURRENT_PRIMARY_STRICT_RAW_SHA_INDEPENDENT_ALL_ELEVEN_ANCHOR_VALUES',parent_raw_sha256=r['input_raw_sha256'],points=bindings,independent_anchor_cell_checks=checks,source_anchor_keys=sorted(frames),all_output_RAW_SHA_independently_verified=True,small_full_matrix_Sympy_and_IO_control='work/7397_multiple_exact_point_controls.json',seconds=time.monotonic()-start,scope='Complete exact QQ evaluations of all634sources+3targets at three admissible points. Independent eleven-source anchor cell comparisons, not characteristic-zero global identities or membership.');Path('work/7414_three_more_exact_point_bindings.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],checks,report['seconds'],flush=True)
