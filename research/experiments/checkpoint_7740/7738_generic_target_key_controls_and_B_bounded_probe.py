from pathlib import Path
import json,gzip,struct,hashlib,subprocess,runpy
verify=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['verify'];read=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix'];old='/tmp/as4-research/7707_short_GF_control_p1009_matrix.bin.gz';A=read(old);p=A['prime'];raw=bytearray(struct.pack('<IIQqIII',0x41533455,2,p,5,A['rows'],A['sources'],A['targets']))
for w in A['word_rows']:raw+=struct.pack('<Q',w)
for f in A['known_linear_factors']:raw+=struct.pack('<QQ',*f)
for c in A['columns']:
 key=c['key']+2000 if c['role']=='target'else c['key'];raw+=struct.pack('<I6q',key,*c['known_unit_scale_exponents'])
 for F in c['polynomial_coefficients']:
  raw+=struct.pack('<I',len(F))
  for n in F:raw+=struct.pack('<Q',n)
prefix='/tmp/as4-research/7738_target8000_control';matrix=prefix+'_GF_matrix.bin.gz';Path(matrix).write_bytes(gzip.compress(raw,mtime=0));sha=hashlib.sha256(raw).hexdigest();q=subprocess.run(['work/7736_bounded_source_coefficient_image',matrix,prefix+'_map','3',sha],capture_output=True,text=True);assert q.returncode==0,q.stderr;q=subprocess.run(['work/7736_short_GF_profile',matrix,prefix,'3',sha],capture_output=True,text=True);assert q.returncode==0,q.stderr;R=json.load(open(prefix+'_report.json'));V=verify(matrix,prefix+'_witness.bin.gz');assert V['identities']==6;P=json.load(open(prefix+'_profile_report.json'))
# Exact QQ input with exactly the same relabeled source/target integer columns.
C=runpy.run_path('work/7682_exact_fixed_QQ_matrix_codec_and_controls.py')['decode_fixed_QQ_matrix']('/tmp/as4-research/7712_QQ_short_solve_control_matrix.bin.gz');qr=bytearray(struct.pack('<IIqIII',0x41533455,5,5,C['rows'],C['sources'],C['targets']))
def string(out,x):b=str(x).encode();out.extend(struct.pack('<I',len(b)));out.extend(b)
for w in C['word_rows']:qr+=struct.pack('<Q',w)
for f in C['known_linear_factors']:qr+=struct.pack('<qq',*f)
for c in C['columns']:
 key=c['key']+2000 if c['role']=='target'else c['key'];qr+=struct.pack('<I6q',key,*c['scale'])
 for den,N in c['values']:
  string(qr,den);qr+=struct.pack('<I',len(N))
  for n in N:string(qr,n)
qq=prefix+'_QQ_matrix.bin.gz';Path(qq).write_bytes(gzip.compress(qr,mtime=0));qsha=hashlib.sha256(qr).hexdigest();out=prefix+'_exact';q=subprocess.run(['work/7736_exact_QQ_short_source_solve',qq,prefix+'_profile.bin.gz',out,qsha,P['profile_raw_sha256'],'dixon'],capture_output=True,text=True);assert q.returncode==0,q.stderr;Q=json.load(open(out+'_report.json'));q=subprocess.run(['work/7699_verify_exact_QQ_source_witnesses',qq,out+'_witness.bin.gz',out+'_verified',qsha,Q['witness_raw_sha256']],capture_output=True,text=True);assert q.returncode==0,q.stderr;report=dict(status='PASS_GENERIC_COEFFICIENT_SOLVERS_USE_SECOND_TARGET_INDEX_WITH_KEYS8000_8001_8002',GF_identities=6,QQ_identities=6,GF_and_QQ_target_plusone_negatives=3,source_variable_rank=7,second_target_factor='tau-2',scope='Independent toy with relabeled target keys only; actual B necessities remain pending.');Path('work/7738_generic_target_key_control_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)
from flint import nmod_mat,nmod_poly
A=read('/tmp/as4-research/7737_fresh_original_B_GF_matrix.bin.gz');p=A['prime'];values=[[int(nmod_poly(F,p)(7))for F in c['polynomial_coefficients']]for c in A['columns']];F,rank=nmod_mat(values[:A['sources']],p).rref();assert rank==nmod_mat(values,p).rank();pivots=[next(j for j in range(A['rows'])if F[i,j])for i in range(rank)];words=[A['word_rows'][i]for i in pivots];raw=bytearray(struct.pack('<IIQqIII',0x41533455,2,p,5,rank,A['sources'],A['targets']))
for w in words:raw+=struct.pack('<Q',w)
for f in A['known_linear_factors']:raw+=struct.pack('<QQ',*f)
for c in A['columns']:
 raw+=struct.pack('<I6q',c['key'],*c['known_unit_scale_exponents'])
 for i in pivots:
  N=c['polynomial_coefficients'][i];raw+=struct.pack('<I',len(N))
  for n in N:raw+=struct.pack('<Q',n)
prefix='/tmp/as4-research/7738_fresh_B_candidate_slice';matrix=prefix+'_matrix.bin.gz';Path(matrix).write_bytes(gzip.compress(raw,mtime=0));sha=hashlib.sha256(raw).hexdigest();Path('work/7738_fresh_B_candidate_words.txt').write_text(str(rank)+'\n'+'\n'.join(map(str,words))+'\n');R=dict(status='GF_POINT_SOURCE_INDEPENDENT_CANDIDATE_COORDINATE_SLICE_NO_ROW_EQUIVALENCE',rows=rank,source_GF_matrix_raw_sha256=A['raw_sha256'],output_raw_sha256=sha,retained_coordinate_indices=pivots,retained_word_rows=words,scope='All full495 coordinates must be independently checked before any positive B conclusion.');Path('work/7738_fresh_B_candidate_GF_slice_binding.json').write_text(json.dumps(R,indent=2)+'\n')
with open('work/7738_fresh_B_bounded7.txt','w')as f:subprocess.run(['work/7736_bounded_source_coefficient_image',matrix,prefix+'_bounded7','7',sha],stdout=f,stderr=subprocess.STDOUT,check=True)
R=json.load(open(prefix+'_bounded7_report.json'));Path('work/7738_fresh_B_bounded7_report.json').write_text(json.dumps(R,indent=2)+'\n');print('FRESH_ORIGINAL_B_BOUNDED7',R,flush=True)
