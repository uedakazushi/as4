from pathlib import Path
import json,subprocess,os,gzip,hashlib
exe='work/7408_parallel_augmented_row_verifier';env=dict(os.environ,OMP_NUM_THREADS='4');valid=Path('work/7408_zero_target_relations.txt').read_text().split('\n',1)[1];invalid=Path('work/7408_all_invalid_relations.txt').read_text().split('\n',1)[1];source='work/7408_mixed_input.bin';sha=hashlib.file_digest(open(source,'rb'),'sha256').hexdigest();cases=[]
for name,relation,count in [('seven_valid',valid,7),('seven_same_source_failure',invalid,0)]:
 literal='work/7410_'+name+'_relations.txt';Path(literal).write_text('7\n'+relation*7);prefix='work/7410_'+name
 with open(prefix+'.txt','w')as f:subprocess.run([exe,source,literal,prefix,sha],env=env,stdout=f,stderr=subprocess.STDOUT,check=True)
 r=json.load(open(prefix+'_report.json'));assert r['valid_relations']==count
 if count==0:
  assert len(r['counterexample_snapshots'])==1 and all(x['first_failure_key']==10 for x in r['relations']);assert gzip.open(r['counterexample_snapshots'][0]['path'],'rb').read()==gzip.open('work/7408_mixed_counterexample_column_10.bin.gz','rb').read()
 else:assert all(x['successful_integer_identities']==2 and x['actual_target_plusone_negatives']==1 for x in r['relations'])
 cases.append(name)
Path('work/7410_parallel_shared_read_and_counter_snapshot_controls.json').write_text(json.dumps(dict(status='PASS_FOUR_THREAD_SEVEN_RELATION_SHARED_COLUMN_READ_AND_SAME_FAILURE_SINGLE_SNAPSHOT',cases=cases),indent=2)+'\n')
assert json.load(open('work/7408_row_verifier_counter_snapshot_controls.json'))['status'].startswith('PASS_')
p=json.load(open('work/7403_actual_one_degree3_unit_row_projection_report.json'));assert p['remaining_rows']==269;prefix='work/7410_actual_projected269_seven_cubic_relations'
with open(prefix+'.txt','w')as f:subprocess.run([exe,'work/7403_actual_one_degree3_unit_row_projection_factorized.bin.gz','work/7407_remaining_seven_cubic_literal_relations.txt',prefix,p['output_raw_sha256']],env=env,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=1400)
