from pathlib import Path
import json,hashlib,shutil
c=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));assert c['active_prefix'].endswith('batch30') and c['completed_unit_pivots_from_original_PL_root']==159
p=Path('/tmp/as4-research/7800_S21_original_L_batch31_matrix.bin.gz.incomplete');trace=Path('/tmp/as4-research/7800_S21_original_L_batch31_trace.bin.gz');out=dict(status='FAILED_UNVERIFIED_NONACTIVE_CANDIDATE_OUTPUT_TERM_GUARD_55M_NO_GAUSS_ADDED',path=str(p),compressed_bytes=p.stat().st_size,compressed_sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest(),active_parent_retained=c['active_prefix'],input_raw_sha256=c['active_raw_sha256'],attempt_completed=False,Gauss_steps_added=0)
for source,dest in [(trace,'work/7906_failed55M_partial_literal_trace.bin.gz'),(Path('work/7800_S21_original_L_batch31_produce.txt'),'work/7906_failed55M_produce.txt'),(Path('work/7800_cycle31_multi_source_run.txt'),'work/7906_failed55M_manager.txt')]:shutil.copy2(source,dest)
Path('work/7906_failed55M_candidate_reclamation.json').write_text(json.dumps(out,indent=2)+'\n');p.unlink();trace.unlink();print(out)
