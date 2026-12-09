"""Include every source used by a verified polynomial-identity candidate."""
from pathlib import Path
import json,struct,hashlib
s=json.load(open('work/8150_after5_weighted_source_pool.json'));r=json.load(open('work/8147_pool_after5_general_degree2_candidates.json'));assert s['input_raw_sha256']==r['input_raw_sha256']
needed={x['source']for x in r['candidates'][0]['coefficients']};before=set(s['selected_source_keys']);wanted=before|needed;costs=s['source_costs'];added=[x for x in costs if x['source']in wanted-before]
keys=[x['source']for x in costs if x['source']in wanted];assert len(keys)==len(wanted)
s.update(selected_source_keys=keys,selected_sources=len(keys),predicted_pool_NN_including_all_targets=s['predicted_pool_NN_including_all_targets']+sum(x['NN']for x in added),predicted_pool_RAW_bytes_including_all_targets=s['predicted_pool_RAW_bytes_including_all_targets']+sum(x['RAW_bytes']for x in added),protected_polynomial_unit_candidate_sources=sorted(needed),additional_protected_sources=[x['source']for x in added],candidate_identity_source='work/8147_pool_after5_general_degree2_candidates.json')
def text(value):
 b=value.encode();return struct.pack('<I',len(b))+b
raw=struct.pack('<III',0x41533453,35,21)+text(s['input_raw_sha256'])+struct.pack('<III',s['sources'],s['targets'],len(keys))+struct.pack('<'+'I'*len(keys),*keys)+struct.pack('<I',2**32-1)+text('candidate_source_subset_all_parent_rows_and_targets_retained')
spec='work/8151_after5_unit_protected_subset_sourcelist.bin';Path(spec).write_bytes(raw);s.update(source_list_file=spec,source_list_raw_sha256=hashlib.sha256(raw).hexdigest())
Path('work/8151_after5_unit_protected_subset.json').write_text(json.dumps(s,indent=2)+'\n');print('PROTECTED_NEXT_UNIT_SOURCE_SUBSET',s['sources'],len(keys),'NN',s['predicted_pool_NN_including_all_targets'],'RAW',s['predicted_pool_RAW_bytes_including_all_targets'],'added',s['additional_protected_sources'])
