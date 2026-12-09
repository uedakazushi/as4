from pathlib import Path
import struct,gzip,json,hashlib,runpy,subprocess,time
read=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix'];A=read('/tmp/as4-research/7722_actual_original_PL_root_fixed5_GF_matrix.bin.gz');sliceM=json.load(open('work/7725_original_PL_candidate_slice_binding.json'));hpath='/tmp/as4-research/7725_original_PL_root_candidate_slice_extraction_witness.bin.gz';raw=bytearray(gzip.open(hpath,'rb').read());assert struct.unpack('<I',raw[24:28])[0]==len(sliceM['retained_words']);raw[24:28]=struct.pack('<I',A['rows']);assert struct.unpack('<I',raw[36:40])[0]==64;assert raw[40:104].decode()==sliceM['slice_GF_matrix_raw_sha256'];raw[40:104]=A['raw_sha256'].encode();fullW='/tmp/as4-research/7727_original_PL_full516_GF_witness.bin.gz';Path(fullW).write_bytes(gzip.compress(raw,mtime=0));V=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['verify']('/tmp/as4-research/7722_actual_original_PL_root_fixed5_GF_matrix.bin.gz',fullW);assert V['identities']==1548;Path('work/7727_original_PL_full516_GF_witness_identity_certificate.json').write_text(json.dumps(V,indent=2)+'\n');print('FULL_ORIGINAL_PL_GF_WITNESS_PASS',V['details'],flush=True)
B=read('/tmp/as4-research/7725_original_PL_root_candidate_slice_matrix.bin.gz');p=B['prime'];out=bytearray(struct.pack('<IIQqIII',0x41533455,2,p,5,B['rows'],B['sources'],B['targets']))
for w in B['word_rows']:out+=struct.pack('<Q',w)
for f in B['known_linear_factors']:out+=struct.pack('<QQ',*f)
for c in B['columns']:
 shifted=c['role']=='target'and c['key']in[6000,6001];scale=c['known_unit_scale_exponents'].copy();scale[0]+=int(shifted);out+=struct.pack('<I6q',c['key'],*scale)
 for F in c['polynomial_coefficients']:
  if shifted and F:F=[0]+F
  out+=struct.pack('<I',len(F))
  for n in F:out+=struct.pack('<Q',n)
prefix='/tmp/as4-research/7727_original_PL_slice_tau_targets';matrix=prefix+'_matrix.bin.gz';Path(matrix).write_bytes(gzip.compress(out,mtime=0));sha=hashlib.sha256(out).hexdigest();R=dict(status='GF_LITERAL_CANDIDATE_SLICE_AND_KNOWN_TAU_TARGET_UNIT_ONLY',rows=B['rows'],sources=B['sources'],targets=B['targets'],output_raw_sha256=sha,output_raw_bytes=len(out),source_matrix_raw_sha256=B['raw_sha256'],target6000_and6001_multiplied_by_tau=True,source_scaling_unchanged=True);Path('work/7727_original_PL_tau_target_GF_input_binding.json').write_text(json.dumps(R,indent=2)+'\n')
with open('work/7727_original_PL_tau_target_bounded12.txt','w')as f:subprocess.run(['work/7704_unprojected144_bounded_polynomial_source_image',matrix,prefix+'_bounded12','12',sha],stdout=f,stderr=subprocess.STDOUT,check=True)
N=json.load(open(prefix+'_bounded12_report.json'));Path('work/7727_original_PL_tau_target_bounded12_report.json').write_text(json.dumps(N,indent=2)+'\n');print('ORIGINAL_PL_TAU_TARGET_BOUNDED12',N,flush=True)
