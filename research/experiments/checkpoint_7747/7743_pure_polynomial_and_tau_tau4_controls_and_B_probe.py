from pathlib import Path
import json,runpy,subprocess,gzip,struct,hashlib
# Reuse the independently prescribed toy, changing only the solver variants and output paths.
s=Path('work/7738_generic_target_key_controls_and_B_bounded_probe.py').read_text().split('\nfrom flint import nmod_mat,nmod_poly')[0]
s=s.replace('work/7736_bounded_source_coefficient_image','work/7741_pure_bounded_coefficient_image').replace('work/7736_short_GF_profile','work/7741_pure_short_GF_profile').replace('work/7736_exact_QQ_short_source_solve','work/7741_pure_exact_QQ_short_solve').replace('/tmp/as4-research/7738_target8000_control','/tmp/as4-research/7743_pure_target8000_control').replace('work/7738_generic_target_key_control_certificate.json','work/7743_pure_polynomial_control_certificate.json').replace("second_target_factor='tau-2'","second_target_factor='none_pure_polynomial_coefficients'").replace('PASS_GENERIC_COEFFICIENT_SOLVERS_USE_SECOND_TARGET_INDEX_WITH_KEYS8000_8001_8002','PASS_PURE_POLYNOMIAL_SOURCE_COEFFICIENT_SOLVERS_WITH_TARGET_KEYS8000_8001_8002')
exec(s);W=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['decode_witness'](prefix+'_witness.bin.gz');assert all(not any(e)for T in W['target_weights']for N,e in T['weights']);QW=runpy.run_path('work/7714_convert_QQ_scaled_witness_to_physical_R5.py')['read_QQ_witness'](out+'_witness.bin.gz');assert all(not any(w['e'])for T in QW['weights']for w in T['weights'])
readQQ=runpy.run_path('work/7682_exact_fixed_QQ_matrix_codec_and_controls.py')['decode_fixed_QQ_matrix'];A=readQQ(qq);wordfile='work/7743_filter_control_reordered_words.txt';Path(wordfile).write_text('2\n256\n16\n');filterprefix='/tmp/as4-research/7743_tau_tau4_filter_control';args=['work/7742_QQ_coordinate_filter_tau_tau4_all_targets',qq,wordfile,filterprefix,qsha];q=subprocess.run(args,capture_output=True,text=True);assert q.returncode==0,q.stderr;B=readQQ(filterprefix+'_matrix.bin.gz')
from flint import fmpq_poly,fmpq
factor=fmpq_poly([0,-4,1]);checks=0
for a,b in zip(A['columns'],B['columns']):
 e=a['scale'].copy()
 if a['role']=='target':e[0]+=1;e[2]+=1
 assert e==b['scale']
 for i,(den,N)in enumerate(b['values']):
  oldden,oldN=a['values'][1-i];expected=fmpq_poly([fmpq(n,oldden)for n in oldN]);actual=fmpq_poly([fmpq(n,den)for n in N])
  if a['role']=='target':expected*=factor
  assert actual==expected;checks+=1
bad=args.copy();bad[3]=filterprefix+'_wrongSHA';bad[4]='0'*64;q=subprocess.run(bad,capture_output=True,text=True);assert q.returncode;Path('work/7743_tau_tau4_filter_control_certificate.json').write_text(json.dumps({'status':'PASS_LITERAL_QQ_SOURCE_REORDER_AND_ALL_TARGETS_TAU_TAU_MINUS4_MULTIPLICATION','independent_exact_polynomial_cells':checks,'source_coefficients_unchanged':True,'wrong_parent_RAW_rejected':True},indent=2)+'\n');print('PURE_SOLVERS_AND_TAU_TAU4_FILTER_CONTROLS_PASS',flush=True)
readGF=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix'];G=readGF('/tmp/as4-research/7738_fresh_B_candidate_slice_matrix.bin.gz');p=G['prime'];raw=bytearray(struct.pack('<IIQqIII',0x41533455,2,p,5,G['rows'],G['sources'],G['targets']))
for w in G['word_rows']:raw+=struct.pack('<Q',w)
for f in G['known_linear_factors']:raw+=struct.pack('<QQ',*f)
from flint import nmod_poly
for C in G['columns']:
 e=C['known_unit_scale_exponents'].copy()
 if C['role']=='target':e[0]+=1;e[2]+=1
 raw+=struct.pack('<I6q',C['key'],*e)
 for N in C['polynomial_coefficients']:
  P=nmod_poly(N,p)
  if C['role']=='target':P*=nmod_poly([0,p-4,1],p)
  coefficients=[int(c)for c in P.coeffs()];raw+=struct.pack('<I',len(coefficients))
  for c in coefficients:raw+=struct.pack('<Q',c)
prefix='/tmp/as4-research/7743_fresh_B_tau_tau4_targets';matrix=prefix+'_GF_matrix.bin.gz';Path(matrix).write_bytes(gzip.compress(raw,mtime=0));gfsha=hashlib.sha256(raw).hexdigest();Path('work/7743_fresh_B_tau_tau4_GF_binding.json').write_text(json.dumps({'status':'KNOWN_TAU_TAU4_TARGET_UNIT_MULTIPLICATION_ONLY','output_raw_sha256':gfsha,'source_raw_sha256':G['raw_sha256'],'rows':G['rows'],'source_scaling_unchanged':True,'target_column_unit_exponents0and2_incremented':True},indent=2)+'\n')
Q=json.load(open('work/7737_fresh_original_B_QQ_export_report.json'));qprefix=prefix+'_QQ'
with open('work/7743_fresh_B_tau_tau4_QQ_filter.txt','w')as f:
 subprocess.run(['work/7742_QQ_coordinate_filter_tau_tau4_all_targets','/tmp/as4-research/7737_fresh_original_B_QQ_matrix.bin.gz','work/7738_fresh_B_candidate_words.txt',qprefix,Q['output_raw_sha256']],stdout=f,stderr=subprocess.STDOUT,check=True);C=json.load(open(qprefix+'_report.json'));Path('work/7743_fresh_B_tau_tau4_QQ_input_report.json').write_text(json.dumps(C,indent=2)+'\n');mod=prefix+'_QQ_to_GF';subprocess.run(['work/7684_reduce_exact_fixed_QQ_matrix_to_GF',qprefix+'_matrix.bin.gz','1000000007',mod,C['output_raw_sha256']],stdout=f,stderr=subprocess.STDOUT,check=True);M=json.load(open(mod+'_report.json'));assert M['output_raw_sha256']==gfsha
for D in range(7,11):
 out=prefix+'_bounded'+str(D)
 with open('work/7743_fresh_B_tau_tau4_degree'+str(D)+'.txt','w')as f:subprocess.run(['work/7741_pure_bounded_coefficient_image',matrix,out,str(D),gfsha],stdout=f,stderr=subprocess.STDOUT,check=True)
 B=json.load(open(out+'_report.json'));Path('work/7743_fresh_B_tau_tau4_degree'+str(D)+'_report.json').write_text(json.dumps(B,indent=2)+'\n');print('FRESH_B_PURE_BOUNDED',D,B['coefficient_map_rank'],B['target_membership_in_bounded_polynomial_source_span'],B['seconds'],flush=True)
 if all(B['target_membership_in_bounded_polynomial_source_span']):
  choice=dict(status='GF_BOUNDED_TAU_TAU4_TARGETS_ALL_CONSISTENT_CHAR0_PENDING',degree=D,rank=B['coefficient_map_rank'],GF_input=matrix,GF_input_raw_sha256=gfsha,QQ_input=qprefix+'_matrix.bin.gz',QQ_input_raw_sha256=C['output_raw_sha256'],GF_source_binding='work/7743_fresh_B_tau_tau4_GF_binding.json',QQ_source_binding='work/7743_fresh_B_tau_tau4_QQ_input_report.json',QQ_direct_GF_all_RAW_equal=True);Path('work/7743_fresh_B_short_source_degree_choice.json').write_text(json.dumps(choice,indent=2)+'\n');break
else:raise RuntimeError('No bounded degree7..10 source witness found; preserve diagnostic reports and use another method.')
