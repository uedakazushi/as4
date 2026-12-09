from pathlib import Path
import json,hashlib,time
script=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_II_generic_open_complete.py').resolve();ns={'__file__':str(script),'__name__':'fresh_source83'};exec(compile(script.read_text().split('raw17=')[0],str(script),'exec'),ns)
start=ns['start'];base=ns['base'];v=ns['v'];LP=ns['LP'];g=ns['g'];basis=ns['basis'];pivots=ns['pivots'];value=ns['value'];dec=ns['dec'];pw=ns['pw'];r=LP(base['decode'](v['witness']['expected_cubic']).p*g[8]);assert pw['source_pool_descriptors'][83]=={'kind':'newraw17_times_variable','index':8}
for k,p in enumerate(pivots):
 c=value(r,p)
 if c:r=r-c*basis[k]
expected=json.loads(Path('work/3231_exact_source83_coordinates.json').read_text())['new_projected_record'];assert not(r-dec(expected))
report={'status':'FRESH_ORIGINAL_RAW17_V8_594_UNIT_PROJECTION_FULL_LP_MATCH_PASS','source_pool_index':83,'original_sources':700,'unit_basis':594,'full_LP_match':True,'original_source_sha256':pw['source700_sha256'],'projected_record':r.encode(),'seconds':time.monotonic()-start};Path('work/3234_fresh_source83_projection.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
