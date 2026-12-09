"""Correct a copied descriptor count; no RAW matrix, trace, or mathematical operation changes."""
from pathlib import Path
import json,datetime
p=Path('work/8070_zero_auxiliary_unit_E04_complete_source_image.json');d=json.loads(p.read_text())
R=json.load(open('work/8070_discovery_zero_auxiliary_unit_E04_producer_certificate.json'));V=json.load(open('work/8070_discovery_zero_auxiliary_unit_E04_literal_RAW_replay.json'));W=json.load(open('work/8070_discovery_zero_auxiliary_unit_E04_literal_RAW_restore.json'))
assert R['sources']==W['sources']==679 and d['output_raw_sha256']==R['output_raw_sha256']==W['raw_sha256']==V['output_raw_sha256']
assert d['output_RAW_bytes']==R['output_RAW_bytes']==W['RAW_bytes']
before=d['sources'];assert before in [679,680]
if before!=679:
 Path('work/8071_E04_descriptor_before_source_count_correction.json').write_text(json.dumps(d,indent=2)+'\n')
 d['sources']=679;tmp=p.with_suffix('.json.corrected');tmp.write_text(json.dumps(d,indent=2)+'\n');tmp.replace(p)
Path('work/8071_E04_source_count_metadata_correction.json').write_text(json.dumps(dict(status='PASS_DESCRIPTOR_SOURCE_COUNT_MATCHES_ACTUAL_PRODUCER_AND_COMPLETE_RAW_RESTORATION',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),descriptor=str(p),old_sources=before,correct_sources=679,actual_RAW_and_literal_ops_and_P_V_W_unchanged=True,reason='Copied source count constant was 680; running producer and verifier/restorer require and actually preserve 679. Source code corrected for later runs; this repairs only the already-loaded worker metadata after it writes the descriptor.'),indent=2)+'\n')
print('ACTUAL_UNIT_E04_SOURCE_COUNT_METADATA_CONFIRMED',before,'->',679)
