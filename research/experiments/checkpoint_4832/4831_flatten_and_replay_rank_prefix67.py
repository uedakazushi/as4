from pathlib import Path
import json,hashlib,re
prefixes=['4790_tzero_source_unit_rank','4792_tzero_generic_source_rank','4797_tzero_generic_source_rank_stage2','4803_tzero_generic_source_rank_stage3','4805_tzero_generic_source_rank_stage4','4811_tzero_generic_source_rank_stage5','4817_tzero_cached_source_rank_stage6','4819_tzero_cached_source_rank_stage7','4821_tzero_cached_source_rank_stage8','4827_tzero_duplicate_aware_rank_stage9'];records=[];alllines=[];total=0
for i,name in enumerate(prefixes):
 op=Path('work')/(name+'_operations.txt');r=json.load(open(Path('work')/(name+'_report.json')));np=r.get('new_exact_generic_pivots',r.get('new_exact_monomial_pivots'));assert np is not None;lines=op.read_text().splitlines();assert sum(a.startswith('PIVOT\t') for a in lines)==np;total+=np
 if i==0:
  lines=[re.sub(r'\bs\b','x',re.sub(r'\bq\b','y',re.sub(r'\bu\b','z',a))) for a in lines]
 records.append({'prefix':name,'pivots':np,'operation_sha256':hashlib.sha256(op.read_bytes()).hexdigest(),'status':r['status'],'operation_lines':len(lines)});alllines.extend(lines)
assert total==67;out=Path('work/4831_tzero_exact_prefix67_operations.txt');out.write_text('\n'.join(alllines)+'\n');Path('work/4831_exact_prefix67_operations_manifest.json').write_text(json.dumps({'status':'PREPARED_EXACT_SOURCE_RANK_PREFIX67_OPERATION_CERTIFICATE_NOT_YET_REPLAYED','total_pivots':total,'stages':records,'flattened_sha256':hashlib.sha256(out.read_bytes()).hexdigest()},indent=2)+'\n');print('PREPARED_EXACT_SOURCE_RANK_PREFIX67_OPERATION_CERTIFICATE',len(alllines),out.stat().st_size,flush=True)
