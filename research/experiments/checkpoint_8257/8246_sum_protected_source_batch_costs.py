"""Sum exact canonical column costs for a protected source batch.

Columns are independent because every donor is protected. The result is a size
preview, never a proof that the candidate belongs to the original full module.
"""
from pathlib import Path
import sys,json,shutil
prefix=sys.argv[1];r=json.load(open(prefix+'_independent_certificate.json'));p=json.load(open(prefix+'_individual_preview_report.json'));scores=[json.loads(l)for l in open(prefix+'_individual_preview_scores.jsonl')]
assert p['status'].startswith('PASS_ACTUAL_SOURCE_NN_')and p['input_raw_sha256']==r['input_raw_sha256']and p['input_ops_raw_sha256']==r['ops_raw_sha256']
assert {s['source']for s in scores}==set(r['selected_destinations'])and len(scores)==len(r['selected_destinations'])
NN=p['input_NN']+sum(s['after_NN']-s['before_NN']for s in scores)
RAW=p['input_RAW_bytes']+sum(s['after_RAW_bytes']-s['before_RAW_bytes']for s in scores)
assert NN<p['input_NN']and RAW<p['input_RAW_bytes'],'Batch is not smaller in both measures; do not use the monotone batch controller'
assert RAW<2*1024**3 and NN<60_000_000
out=dict(p,status='PASS_SUMMED_PROTECTED_BATCH_COST_FROM_ALL_EXACT_CANONICAL_SOURCE_COLUMN_PREVIEWS_NO_ACTUAL_MATRIX_OPERATION',accepted_sources=len(scores),accepted_ops_raw_sha256=r['ops_raw_sha256'],predicted_output_NN=NN,predicted_output_RAW_bytes=RAW,selection_rule='Batch total NN and RAW decrease; individual columns may grow',all_columns_evaluated_by_original_preview=True,original_individual_preview=prefix+'_individual_preview_report.json',original_literal_subset_certificate=prefix+'_independent_certificate.json',combined_G_cost_uses_partial_heuristic_only=True)
dest=prefix+'_batch_total';shutil.copy2(r['file'],dest+'_accepted_ops.bin.gz');Path(dest+'_report.json').write_text(json.dumps(out,indent=2)+'\n')
print('EXACT_BATCH_SUM_NN_RAW_PREVIEW_PASS',p['input_NN'],NN,p['input_RAW_bytes'],RAW,flush=True)
