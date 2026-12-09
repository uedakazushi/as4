from pathlib import Path
from fractions import Fraction
import json,gzip,hashlib,time,shutil
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')]);reportpath='/tmp/as4-research/7623_eight_degree7_physical261_exact_points.json';D=json.load(open(reportpath));current=json.load(open('work/7438_full_actual_nonunit_domain_projection_inverse_binding.json'));assert D['status'].startswith('PASS_')and D['input_raw_sha256']==current['child_raw_sha256']and D['input_raw_bytes']==6085680111;words=list(map(int,Path('work/7445_current261_word_rows.txt').read_text().split()[1:]));chain=['work/7328_full_actual_three_unit_projection_inverse_binding.json']+json.load(open('work/7467_exact_virtual_point_operator_cache.json'))['source_frame_chain'];ancestry={current['child_raw_sha256']}
for i,p in enumerate(chain):
 R=json.load(open(p));assert R['status'].startswith('PASS_');ancestry.update([R['parent_raw_sha256'],R['child_raw_sha256']])
 if i:assert json.load(open(chain[i-1]))['child_raw_sha256']==R['parent_raw_sha256']
frame={};frames=[('work/7445_actual_five_full_source_frame.bin.gz','work/7445_actual_five_full_source_frame.json'),('/tmp/as4-research/7595_actual_source260_full_physical261.bin.gz','work/7595_source260_full_physical261_binding.json'),('work/7330_actual_eight_full_source_frame.bin.gz','work/7330_actual_eight_full_source_frame.json'),('work/7336_actual_two_counterexample_full_source_frame.bin.gz','work/7336_actual_two_counterexample_full_source_frame.json'),('work/7339_actual_counterexample1267_full_source_frame.bin.gz','work/7339_actual_counterexample1267_full_source_frame.json'),('work/7487_exact_four_source_contributor_frame.bin.gz','work/7484_four_contributor_physical261_binding.json'),('/tmp/as4-research/7535_five_new_full_source_anchors.bin.gz','work/7535_five_new_full_source_anchors_binding.json')]
for file,cert in frames:
 R=json.load(open(cert));assert R['parent_raw_sha256']in ancestry and hashlib.file_digest(gzip.open(file,'rb'),'sha256').hexdigest()==R['frame_raw_sha256'];frame.update(decode(file))
assert len(frame)==26;checks=0;negative=0;points=[]
for p in D['points']:
 file=p['cache'];assert hashlib.file_digest(gzip.open(file,'rb'),'sha256').hexdigest()==p['output_raw_sha256'];K,T,ns,nt,C,pwords=decodepoint(file);assert(ns,nt)==(634,3)and pwords==words;sv=[int(F(K,T))for F in sf];assert all(sv)
 def value(a):
  if a is None:return Fraction(0)
  q,e,F=a;x=q*int(F(K,T))
  for f,n in zip(sv,e):x*=Fraction(f)**n
  return x
 for key,col in frame.items():
  for w in words:assert value(col.get(w))==C[key].get(w,0);checks+=1
 key=min(frame);w=next(w for w in words if w in frame[key]);q,e,F=frame[key][w];assert value((q,e,F+1))!=C[key].get(w,0);negative+=1
 points.append(dict(kappa=K,tau=T,cache=file,raw_sha256=p['output_raw_sha256'],compressed_sha256=hashlib.file_digest(open(file,'rb'),'sha256').hexdigest(),all26_anchor_QQ_cells_checked=6786));print('EIGHT_DEGREE7_POINT_INDEPENDENT_ANCHORS',K,T,checks,flush=True)
shutil.copy2(reportpath,'work/7623_eight_degree7_physical261_exact_points_native.json');r=dict(status='PASS_EIGHT_DEGREE7_FULL_ACTUAL_EXACT_QQ_POINT_CACHES_STRICT_PHYSICAL261_PARENT_RAW_OUTPUT_RAW_HASHES_ALL26_SOURCE_ANCHOR_VALUES_AND_ACTUAL_PLUSONE_NEGATIVES',input_physical_raw_sha256=D['input_raw_sha256'],rows=261,sources=634,targets=3,points=points,all_independent_source_anchor_QQ_checks=checks,actual_source_numerator_plusone_rejections=negative,full_row_deletion_inverse_ancestry=chain,seconds=time.monotonic()-start,scope='Full actual QQ point data and independent20anchor controls. Finite points impose necessary row-covector constraints; no global positive identity or AS classification claim.');Path('work/7624_eight_degree7_exact_point_bindings.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],checks,r['seconds'],flush=True)
