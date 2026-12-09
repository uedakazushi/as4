from pathlib import Path
import json,subprocess,runpy,time
assert json.load(open('work/7760_signed_kappa_export_and_solver_control_certificate.json'))['status'].startswith('PASS_');base='/tmp/as4-research/7775_kminus5_original_PL';B=json.load(open('work/7775_kminus5_original_PL_QQ_direct_GF_binding.json'));prefix='/tmp/as4-research/7777_kminus5_PL_tau_tau2_targets';start=time.monotonic()
def run(args,label):
 with open('work/7777_'+label+'.txt','w')as f:subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True)
 print('KMINUS5_QQ_SHORT_STAGE',label,time.monotonic()-start,flush=True)
# The generalized literal filter is first checked on the independent exact toy,
# including reordered coordinates and the actual signed specialization.
Qread=runpy.run_path('work/7682_exact_fixed_QQ_matrix_codec_and_controls.py')['decode_fixed_QQ_matrix'];toy='/tmp/as4-research/7760_signed_kappa_-2_QQ_matrix.bin.gz';T=Qread(toy);Path('work/7777_toy_reordered_words.txt').write_text('2\n256\n16\n');run(['work/7759_QQ_filter_tau_tau2_all_targets',toy,'work/7777_toy_reordered_words.txt',prefix+'_toy',T['raw_sha256']],'filter_independent_toy');TT=Qread(prefix+'_toy_matrix.bin.gz');assert TT['kappa']==-2
for j,(c,o)in enumerate(zip(TT['columns'],T['columns'])):
 expected=o['scale'].copy()
 if j>=3:expected[0]+=1;expected[1]+=1
 assert c['scale']==expected
 for i,oi in enumerate([1,0]):
  den,N=o['values'][oi];D,NN=c['values'][i];assert D==den
  if j>=3:
   E=[0]*(len(N)+2)if N else[]
   for a,v in enumerate(N):E[a+1]-=2*v;E[a+2]+=v
   while E and E[-1]==0:E.pop()
  else:E=N
  assert NN==E
Path('work/7777_signed_filter_control_certificate.json').write_text(json.dumps({'status':'PASS_SIGNED_KAPPA_QQ_LITERAL_FILTER_REORDER_AND_TAU_TAU2_TARGET_UNITS','cells':12},indent=2)+'\n')
run(['work/7759_QQ_filter_tau_tau2_all_targets',base+'_QQ_matrix.bin.gz','work/7775_kminus5_candidate_words.txt',prefix,B['QQ_export']['output_raw_sha256']],'actual_QQ_filter');Q=json.load(open(prefix+'_report.json'));run(['work/7759_reduce_QQ_to_GF',prefix+'_matrix.bin.gz','1000000007',prefix+'_GF',Q['output_raw_sha256']],'actual_GF_reduce');G=json.load(open(prefix+'_GF_report.json'));degree=13;profile=prefix+'_short_profile';run(['work/7759_pure_short_GF_profile',prefix+'_GF_matrix.bin.gz',profile,str(degree),G['output_raw_sha256']],'short_GF_profile');P=json.load(open(profile+'_profile_report.json'));Path('work/7777_kminus5_PL_short_profile_certificate.json').write_text(json.dumps(P,indent=2)+'\n');print('SHORT_PROFILE',P,flush=True)
solve=prefix+'_QQ_Dixon';run(['work/7759_pure_exact_QQ_short_solve',prefix+'_matrix.bin.gz',profile+'_profile.bin.gz',solve,Q['output_raw_sha256'],P['profile_raw_sha256'],'dixon'],'exact_QQ_Dixon');W=json.load(open(solve+'_report.json'));Path('work/7777_kminus5_PL_short_QQ_candidate.json').write_text(json.dumps(W,indent=2)+'\n');run(['work/7759_verify_QQ_identities',prefix+'_matrix.bin.gz',solve+'_witness.bin.gz',solve+'_slice_check',Q['output_raw_sha256'],W['witness_raw_sha256']],'exact_QQ_all_slice_identities');V=json.load(open(solve+'_slice_check_report.json'));V.update(QQ_input=prefix+'_matrix.bin.gz',QQ_input_raw_sha256=Q['output_raw_sha256'],GF_input=prefix+'_GF_matrix.bin.gz',GF_input_raw_sha256=G['output_raw_sha256'],short_witness=solve+'_witness.bin.gz',degree=degree,wall_seconds=time.monotonic()-start,actual_original_full516_check='PENDING_TRANSPORT_AND_INDEPENDENT_FULL_CHECK');Path('work/7777_kminus5_PL_short_QQ_slice_identity_certificate.json').write_text(json.dumps(V,indent=2)+'\n');print('KMINUS5_PL_SHORT_QQ_SLICE_PASS',V['QQ_polynomial_identities'],V['wall_seconds'],flush=True)
