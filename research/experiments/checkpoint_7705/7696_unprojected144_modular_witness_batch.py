from pathlib import Path
import json,subprocess,hashlib,runpy,time,sys,sympy as S
verify=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['verify'];decode=runpy.run_path('work/7673_check_fixed_GF_source_witnesses.py')['decode_witness'];N=json.load(open('work/7694_exact_QQ_unprojected144_export_report.json'));assert json.load(open('work/7694_exact_QQ_unprojected144_binding.json'))['status'].startswith('PASS_');assert json.load(open('work/7695_fixed_C0_unprojected144_domain_equivalence_certificate.json'))['status'].startswith('PASS_');base=decode('/tmp/as4-research/7691_fixed_kappa5_unprojected144_p1000000007_extraction_witness.bin.gz');base_shape=[[(len(F),e)for F,e in T['weights']]for T in base['target_weights']]
primes=sys.argv[1:]
if not primes:
 p=2305843009213693900
 for i in range(8):p=int(S.prevprime(p));primes.append(str(p));p-=1
for P in primes:
 assert P.isdecimal();prefix='/tmp/as4-research/7696_unprojected144_p'+P;out='work/7696_witness_identity_p'+P+'.json'
 if Path(out).exists():continue
 start=time.monotonic();commands=[]
 with open('work/7696_pipeline_p'+P+'.txt','w')as log:
  def run(args):commands.append(args);subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,check=True)
  run(['work/7684_reduce_exact_fixed_QQ_matrix_to_GF','/tmp/as4-research/7694_exact_QQ_unprojected144_matrix.bin.gz',P,prefix,N['output_raw_sha256']]);R=json.load(open(prefix+'_report.json'));Path('work/7696_matrix_p'+P+'_report.json').write_text(json.dumps(R,indent=2)+'\n')
  run(['work/7667_fixed_GF_source_image_weak_popov',prefix+'_matrix.bin.gz',prefix+'_module',R['output_raw_sha256']]);M=json.load(open(prefix+'_module_report.json'));assert all(M['target_membership_over_localized_finite_field']);Path('work/7696_module_p'+P+'_report.json').write_text(json.dumps(M,indent=2)+'\n')
  run(['work/7672_extract_fixed_GF_known_unit_witness',prefix+'_module_trace.bin.gz',prefix+'_extraction',M['trace_raw_sha256'],R['output_raw_sha256']]);E=json.load(open(prefix+'_extraction_report.json'));Path('work/7696_extraction_p'+P+'_report.json').write_text(json.dumps(E,indent=2)+'\n')
  W=decode(prefix+'_extraction_witness.bin.gz');assert W['keys']==base['keys'];assert [[(len(F),e)for F,e in T['weights']]for T in W['target_weights']]==base_shape,('unstable witness shape',P)
  checked=verify(prefix+'_matrix.bin.gz',prefix+'_extraction_witness.bin.gz');checked.update(wall_seconds=time.monotonic()-start,exact_QQ_input_binding='work/7694_exact_QQ_unprojected144_binding.json',source_witness_shape_equal_first_prime=True);Path(out).write_text(json.dumps(checked,indent=2)+'\n')
  # These two ignored intermediates are reproducible from the pinned exact QQ input and saved commands.
  # Keep the independently verified witness itself for CRT; record full bytes/hash before reclaiming space.
  reclaimed=[]
  for suffix,rawsha in [('_matrix.bin.gz',R['output_raw_sha256']),('_module_trace.bin.gz',M['trace_raw_sha256'])]:
   path=Path(prefix+suffix);reclaimed.append({'path':str(path),'gzip_bytes':path.stat().st_size,'gzip_sha256':hashlib.file_digest(open(path,'rb'),'sha256').hexdigest(),'raw_sha256':rawsha});path.unlink()
  Path('work/7696_reproducible_cache_reclamation_p'+P+'.json').write_text(json.dumps({'status':'VERIFIED_REGENERABLE_IGNORED_GF_CACHE_RECLAIMED_WITNESS_RETAINED','exact_QQ_input_raw_sha256':N['output_raw_sha256'],'commands':commands,'removed_intermediates':reclaimed,'retained_verified_witness':prefix+'_extraction_witness.bin.gz'},indent=2)+'\n');print('UNPROJECTED144_PRIME_PASS',P,checked['identities'],checked['wall_seconds'],flush=True)
