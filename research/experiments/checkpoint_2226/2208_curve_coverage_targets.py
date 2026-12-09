import sys,json,itertools,math
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_nonreduced_211_cas import replay
from scalar_quarter_native_pfaffians import native_pfaffians
records=[]
base=Path('certificates/scalar_quarter_two_point_unbalanced_double_curve_linear_reduction/last_linear_all_nonzero_t_QQ.sing').read_text();extra='ideal TARGETS=16*v0^2-(3*v3+2*v4)^2,24*v0*v1-8*v1^2-7*v3^2-6*v3*v4,144*v2^2-7*v3^2-20*v3*v4-12*v4^2-16*v5^2,23*v2*v3+6*v2*v4+4*v0*v5-12*v1*v5;ideal RT=reduce(TARGETS,G);for(int k=1;k<=ncols(RT);k++){if(RT[k]!=0){ERROR("Globalquadtarget");}}'
script=base.replace('print("CURVE_LAST_GLOBAL_QQ_LINEAR_REPLAY_PASS")',extra+'print("CURVE_COVER_GLOBAL_QUADS_QQ_PASS")');print('START_GLOBAL_QUAD_TARGETS',flush=True);records.append(replay(script,'global_quadratic_targets_QQ','scalar_quarter_Kronecker_samples_discovery','CURVE_COVER_GLOBAL_QUADS_QQ_PASS',timeout=90));Path('work/2208_curve_coverage_targets.json').write_text(json.dumps(records,indent=2)+'\n')
base=Path('work/2202_curve_split_q2.sing').read_text().replace('G=interred(G);','');extra='poly T=v2-3;if(reduce(T,G)!=0){ERROR("SecondbranchA");}'
script=base.replace('print("CURVE_SPLIT_Q_QQ_DISCOVERY_PASS")',extra+'print("CURVE_SECOND_BRANCH_INTERSECTION_QQ_PASS")');print('START_SECOND_BRANCH_TARGET',flush=True);records.append(replay(script,'second_branch_intersection_QQ','scalar_quarter_Kronecker_samples_discovery','CURVE_SECOND_BRANCH_INTERSECTION_QQ_PASS',timeout=60));Path('work/2208_curve_coverage_targets.json').write_text(json.dumps(records,indent=2)+'\n')
base=Path('work/2198_curve_plus_p0.sing').read_text();extra='ideal TARGETS=4*v1^2-v3^2,4*v4-7*v3*t;ideal RT=reduce(TARGETS,G);for(int k=1;k<=ncols(RT);k++){if(RT[k]!=0){ERROR("Pzeroquadtarget");}}'
script=base.replace('print("CURVE_PLUS_CHART_QQ_DISCOVERY_PASS")',extra+'print("CURVE_PZERO_SIGN_CHOICE_QQ_PASS")');print('START_PZERO_TARGETS',flush=True);records.append(replay(script,'pzero_sign_choice_QQ','scalar_quarter_Kronecker_samples_discovery','CURVE_PZERO_SIGN_CHOICE_QQ_PASS',timeout=60));Path('work/2208_curve_coverage_targets.json').write_text(json.dumps(records,indent=2)+'\n')
base=Path('work/2204_curve_A_two1.sing').read_text();extra='ideal TARGETS=v1-v3+2*t,2*(v0+1)*v3-(3*v0+7)*t,(2*v3-3*t)^2+2*v0-2;ideal RT=reduce(TARGETS,G);for(int k=1;k<=ncols(RT);k++){if(RT[k]!=0){ERROR("A2target");}}'
script=base.replace('print("CURVE_SPLIT_Q_QQ_DISCOVERY_PASS")',extra+'print("CURVE_A_TWO_RATIONAL_COVER_QQ_PASS")');print('START_A_TWO_TARGETS',flush=True);records.append(replay(script,'A_two_rational_cover_QQ','scalar_quarter_Kronecker_samples_discovery','CURVE_A_TWO_RATIONAL_COVER_QQ_PASS',timeout=60));Path('work/2208_curve_coverage_targets.json').write_text(json.dumps(records,indent=2)+'\n')
print('ALL_CANDIDATE_COVERAGE_QQ_TARGETS_PASS',flush=True)
