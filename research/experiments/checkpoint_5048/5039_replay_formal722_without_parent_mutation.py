from pathlib import Path
import sys,json,gzip,hashlib,time
sys.path.insert(0,str(Path('code').resolve()))
from first_I_resonant_third_degree2_Koszul import verify_third_uniform
root=Path('.').resolve();st=time.monotonic();slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul';inp=json.loads((root/'research_inputs'/(slug+'.json')).read_text())
for p,h in inp['pinned_sha256'].items():assert hashlib.sha256((root/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
with gzip.open(root/inp['literal_coefficients'],'rt')as f:lit=json.load(f)
ref=json.loads((root/inp['filtration_reference']).read_text());out=verify_third_uniform(root,lit,ref);assert out['positive_full32_norm_witnesses']['minor_count']==59 and out['all11_colon_dimension_vectors_match'];out['replay_seconds']=time.monotonic()-st
Path('work/5039_fresh_formal722_replay.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print('PASS_FRESH_FORMAL722_REPLAY_PARENT_FILES_UNCHANGED',out['replay_seconds'],flush=True)
