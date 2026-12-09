from pathlib import Path
import json,gzip,hashlib,subprocess
results=[]
for fixture in ['work/7301_high_quotient','work/7303_high_quotient','work/7289_unit_product','work/7289_nonunit_other']:
 native=json.load(open(fixture+'_report.json'));inp=fixture+'_input.bin';raw=Path(inp).read_bytes();expected=hashlib.sha256(raw).hexdigest();prefix='work/7313_'+Path(fixture).name
 with open(prefix+'.txt','w')as log:subprocess.run(['work/7312_stream_replay_one_traced_R15_pivot',inp,fixture,prefix,expected,str(native['residual_sources']),'6'],stdout=log,stderr=subprocess.STDOUT,check=True)
 actual=json.load(open(prefix+'_report.json'));assert actual['output_raw_sha256']==native['output_raw_sha256'];assert gzip.open(prefix+'_factorized.bin.gz','rb').read()==gzip.open(fixture+'_factorized.bin.gz','rb').read()
 with open(prefix+'_inverse.txt','w')as log:subprocess.run(['work/7250_single_pass_R15_batch_inverse',prefix+'_factorized.bin.gz',prefix,prefix+'_restored.bin.gz',prefix+'_inverse.json',expected,'1'],stdout=log,stderr=subprocess.STDOUT,check=True)
 assert gzip.open(prefix+'_restored.bin.gz','rb').read()==raw;results.append(dict(fixture=fixture,all_child_RAW_bytes_match_independently_Sympy_checked_native_fixture=True,entire_parent_bytes_restored=True,all_updated_coefficients_ZZ=actual['batch_all_actual_Gaussian_ZZ_identities'],actual_target_negatives=actual['actual_target_coordinate_plus_one_negatives']))
# Wrong whole-parent input SHA must refuse to finalize the new matrix.
fixture='work/7303_high_quotient';prefix='work/7313_wrong_parent_sha'
with open(prefix+'.txt','w')as log:p=subprocess.run(['work/7312_stream_replay_one_traced_R15_pivot',fixture+'_input.bin',fixture,prefix,'0'*64,'2','6'],stdout=log,stderr=subprocess.STDOUT)
assert p.returncode!=0 and 'ENTIRE_PARENT_INPUT_RAW_SHA_MISMATCH' in Path(prefix+'.txt').read_text()and not Path(prefix+'_factorized.bin.gz').exists()
r=dict(status='PASS_FOUR_COLUMN_STREAM_REPLAY_ALL_CHILD_RAW_BYTES_MATCH_INDEPENDENTLY_SYMPY_CHECKED_FIXTURES_ENTIRE_PARENT_INVERSE_AND_WRONG_INPUT_SHA_REFUSAL',controls=results,wrong_parent_raw_sha_rejected_before_final_rename=True,scope='Small controls; real replay not yet run. Source completion determinant premises are separately proved by the original fixture controls.');Path('work/7313_stream_replay_independent_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
