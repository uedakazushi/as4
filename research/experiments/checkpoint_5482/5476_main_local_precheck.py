from pathlib import Path
import sys,json,gzip
sys.path.insert(0,'code')
from first_I_tzero_global_Sunit_all_closed import construct_global_main_model
from first_I_tzero_global_Sunit_finite_cover import construct_orbit_cover,reconstruct_closed_cases,reduce_vertical_cases
from first_I_tzero_global_Sunit_local_units import verify_all_local_units
lit={'D_factors':json.load(open('work/5442_uniform_coordinate_localization_factors.json'))['factors'],'allowed_factor_sources':json.load(open('work/5449_main_surface_allowed_factors.json')),'orbit_models':json.load(open('work/5446_main_surface_orbit_denominators.json'))['models'],'bad_factor_sets':json.load(open('work/5452_main_finite_exception_bound.json'))['bad_factor_sets'],'closed_cases':json.load(open('work/5466_main_closed_exception_cases.json')),'vertical_reductions':json.load(open('work/5468_main_vertical_case_reduction.json'))['cases']}
locals0=json.load(open('work/5467_main_simple_local_unit_covers.json'))['results']+json.load(open('work/5470_main_vertical_local_unit_covers.json'))['results'];locmap={v['case_index']:v for v in locals0 if v['status']!='NOT_COVERED'}
for v in json.load(open('work/5471_main_vertical_quadratic_covers.json'))['results']:locmap[v['case_index']]=v
lit['local_covers']=[locmap[i]for i in range(62)];m=construct_global_main_model('.');c=construct_orbit_cover(m,lit);closed=reconstruct_closed_cases(c,lit);vertical=reduce_vertical_cases(c,closed,lit);generic={'finite_filtration':json.load(gzip.open('work/5441_uniform_coordinate_filtration.json.gz'))['finite_filtration']};r=verify_all_local_units('.',m,c,closed,vertical,lit,generic);print(r['status'],r['seconds']);Path('work/5476_main_all_closed_literals.json').write_text(json.dumps(lit,indent=2)+'\n')
