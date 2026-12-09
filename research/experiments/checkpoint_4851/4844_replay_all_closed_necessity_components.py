from pathlib import Path
import importlib.util,json,gzip,time,sys
def load(name,path):
 spec=importlib.util.spec_from_file_location(name,path);module=importlib.util.module_from_spec(spec);sys.modules[name]=module;spec.loader.exec_module(module);return module
if __name__=='__main__':
 st=time.monotonic();source=load('original_tzero','work/4822_first_I_tzero_original_source.py');targets=load('target_memberships','work/4843_tzero_generic_target_memberships.py');cover=load('finite_exception_cover','work/4812_tzero_exception_cover.py');norm=load('split_source_minor','work/4825_tzero_split_minor_norm.py')
 cols=source.fresh_residual_sources(Path('.'));identities=targets.verify_memberships(Path('.'),cols)
 finite=cover.verify(Path('.'),json.loads(gzip.decompress(Path('work/4812_tzero_exception_cover_literal.json.gz').read_bytes())))
 minor_literal=json.load(open('work/4796_exception_six_fiber_positive_minors.json'));cover_literal=json.loads(gzip.decompress(Path('work/4812_tzero_exception_cover_literal.json.gz').read_bytes()));assert minor_literal['prime']==cover_literal['split_fiber']['prime'] and minor_literal['s']==cover_literal['split_fiber']['s'];assert {(r['q'],r['x'],r['y'])for r in minor_literal['fibers']}=={(r['q'],r['x'],r['y'])for r in cover_literal['split_fiber']['fibers']}
 minor=norm.verify_split_minor('work/4789_tzero_full_residual_ZZ.bin',minor_literal)
 result={'status':'PASS_FRESH_GENERIC_TARGETS_EXACT_FINITE_EXCEPTION_COVER_AND_ALL_SIX_MINOR_NORMS_SOURCE_UPPER_STILL_SEPARATE','fresh_target_identities':identities,'finite_exception_cover':finite,'six_fiber_minor_norm':minor,'source_rank_upper78_proved_by_this_script':False,'seconds':time.monotonic()-st};Path('work/4844_all_closed_necessity_components_verified.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],result['seconds'],flush=True)
