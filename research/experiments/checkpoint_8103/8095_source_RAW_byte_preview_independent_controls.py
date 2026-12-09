from pathlib import Path
import os,json,gzip,hashlib,struct,sys,importlib,subprocess,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
sys.path.insert(0,'work');cache=importlib.import_module('8084_complete_source_compressed_cache_loader')
def ops(ih,scalar):return struct.pack('<III',0x41533445,28,21)+txt(ih)+struct.pack('<III',1,10,1)+struct.pack('<I',20)+item(0,scalar)+struct.pack('<I',2**32-1)+txt('protected_source_donors_only')
def run(args,fds=(),ok=True):
 p=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert(p.returncode==0)==ok,(args,p.stdout,p.stderr);return p
base='/tmp/as4-research/8095_RAW_byte_preview';cases=[]
for label,cols,scalar,accepted in [('decreases_NN_and_bytes',{10:{16:(k+7)*(t+1),64:S.Integer(3)},20:{16:t+1},6000:{16:k+2,64:S.Integer(5)}},k+7,1),('NN_decrease_RAW_increase',{10:{16:k+1},20:{16:k+1-S.Integer(10)**1000},6000:{16:S.Integer(3)}},S.Integer(1),0)]:
 p=base+'_'+label;raw=matrix(cols,2);ih=save(p+'_input.gz',raw);literal=ops(ih,scalar);oh=save(p+'_ops.gz',literal)
 run(['work/8095_preview_source_NN_and_canonical_RAW_bytes',p+'_input.gz',p+'_ops.gz',p,ih,oh]);R=json.load(open(p+'_report.json'));assert R['accepted_sources']==accepted and R['input_RAW_bytes']==len(raw)
 fd=cache.new_cache();run(['work/8088_protected_source_E_compressed_output',p+'_input.gz',p+'_accepted_ops.bin.gz',p+'_actual',ih,R['accepted_ops_raw_sha256'],f'/proc/self/fd/{fd}'],[fd]);A=json.load(open(p+'_actual_report.json'))
 assert A['output_RAW_bytes']==R['predicted_output_RAW_bytes']and A['output_NN']==R['predicted_output_NN']
 with cache.alias(fd)as path:actual=subprocess.check_output(['zstd','-q','-f','-d','-c',path],pass_fds=[fd])
 if accepted:assert len(actual)<len(raw)and R['predicted_output_NN']<R['input_NN']
 else:
  assert actual==raw
  run(['work/7972_preview_protected_source_preconditioner',p+'_input.gz',p+'_ops.gz',p+'_NN_only',ih,oh]);old=json.load(open(p+'_NN_only_report.json'));assert old['accepted_sources']==1
  score=json.loads(Path(p+'_scores.jsonl').read_text().strip());assert score['after_NN']<score['before_NN']and score['after_RAW_bytes']>score['before_RAW_bytes']
 os.close(fd);cases.append(dict(label=label,accepted=accepted,predicted_all_RAW_bytes_equal_actual_full_producer=True,predicted_NN_equal_actual=True))
 if accepted:
  # Same mathematics and fresh input/ops hashes, but noncanonical rational text.
  assert raw[32:37]==txt(1);bad=raw[:32]+txt('2/2')+raw[37:];bh=save(p+'_noncanonical_input.gz',bad);oh2=save(p+'_noncanonical_ops.gz',ops(bh,scalar))
  result=run(['work/8095_preview_source_NN_and_canonical_RAW_bytes',p+'_noncanonical_input.gz',p+'_noncanonical_ops.gz',p+'_noncanonical',bh,oh2],ok=False);assert 'CANONICAL_INPUT_REENCODING_RAW_SHA'in result.stderr
Path('work/8095_source_RAW_byte_preview_controls.json').write_text(json.dumps(dict(status='PASS_FULL_ACTUAL_RAW_BYTE_AND_NN_PREVIEW_MATCH_PRODUCER_NN_ONLY_FALSE_OPTIMIZATION_AND_NONCANONICAL_INPUT_REJECTED',cases=cases,NN_only_acceptance_with_actual_RAW_growth_reproduced=True,noncanonical_rational_text_with_fresh_input_and_ops_hash_rejected=True,unknown_polynomial_coefficient_inversion_used=False),indent=2)+'\n');print('SOURCE_NN_AND_RAW_BYTE_PREVIEW_CONTROLS_PASS',cases)
