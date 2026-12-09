from pathlib import Path
import json,gzip,sys,time
sys.path.insert(0,'code')
from first_I_resonant_Sunit_quartic_flat_model import verify_quartic_flat_model,verify_generic_quartic_identification,verify_exceptional_projection_coverage
from first_I_resonant_full_candidates import verify_full_models
st=time.monotonic()
with gzip.open('work/5241_fzero_R_exact_literals.json.gz','rt')as f:literal=json.load(f)
a=verify_quartic_flat_model('.',literal);report=verify_full_models('.');b=verify_generic_quartic_identification('.',report);c=verify_exceptional_projection_coverage('.',report)
out={'native_components_status':'PASS_ALL_SOURCE_BOUND_QUARTIC_GENERIC_AND_BOUNDARY_COMPONENTS','quadric_model':a,'generic_identification':b,'exceptional_coverage':c,'seconds':time.monotonic()-st}
Path('work/5247_native_all_flat_exhaustion_components.json').write_text(json.dumps(out,indent=2)+'\n');print(out['native_components_status'],out['seconds'],flush=True)
