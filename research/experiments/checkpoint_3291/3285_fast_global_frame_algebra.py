from pathlib import Path
import json,gzip,sys,time
sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,fmpq
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
start=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('xi','eta'),ordering='lex');LP,zero,one,dec=make_DLC_Laurent_space(ctx)
with gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_generic_all_closed_witnesses.json.gz','rt')as st:proof=json.load(st)
with gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_generic_open_complete_projection_witness.json.gz','rt')as st:pw=json.load(st)
with gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_generic_open_complete_flat_witnesses.json.gz','rt')as st:old=json.load(st)
pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');oldH=fmpq_mpoly(old['global_flat_identities'][0]['nonunit_multiplier_H'],pc);H30=fmpq_mpoly(json.loads(Path('work/3236_frame_40_target_0.json').read_text())['nonunit_multiplier_H'],pc)
f={'projected':[dec(pw['expected_projected_sources'][str(i)])for i in pw['initial_selected_source_indices']],'pw':pw,'proof':old,'global_H':oldH};ns={'r':dec(proof['coordinate_identities']['raw17v8']['new_projected_record']),'H30':H30};q=dec(proof['coordinate_identities']['old679']['new_projected_record']);r=dec(proof['coordinate_identities']['C21v9']['new_projected_record']);tail=Path('work/3283_generic_all_closed_tail.py').read_text();exec(compile(tail[:tail.index("report={'status':")],'native_global_frame_algebra_discovery','exec'));Path('work/3285_fast_global_frame_algebra.json').write_text(json.dumps({'status':'EXACT_QQ_THREE_SOURCE_COORDINATE_25_FRAME_CONVERSION_SEVEN_RESULTANT_ALL_R_COVER_PASS','compact_source_coefficients':compact_checks,'scalar_conversion_coefficients':scalar_checks,'all_closed_R_scalar_cover':True,'fresh_original_replay_here':False,'seconds':time.monotonic()-start},indent=2)+'\n')
