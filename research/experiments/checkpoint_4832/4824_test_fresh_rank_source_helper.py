from pathlib import Path
import json,importlib.util,time
st=time.monotonic()
def load(name,path):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
source=load('fresh_tzero_sources','work/4822_first_I_tzero_original_source.py');io=load('tzero_rank_IO','work/4822_tzero_rank_matrix_IO.py');cols=source.fresh_residual_sources(Path('.'));record=io.export_integer_sources(cols,'work/4824_fresh_tzero_residual_sources.bin');digest=io.matrix_digest('work/4824_fresh_tzero_residual_sources.bin');old=json.load(open('work/4822_original_tzero_rank_matrix_digest.json'));assert all(digest[k]==old[k] for k in digest);report={'status':'PASS_NEW_CACHE_FREE_FRESH_SOURCE_HELPER_ALL1348150_TERMS_CANONICAL_NATIVE_MATRIX_BRIDGE','digest':digest,'export_summary':{k:v for k,v in record.items() if k!='column_scales'},'seconds':time.monotonic()-st};Path('work/4824_fresh_rank_source_helper_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
