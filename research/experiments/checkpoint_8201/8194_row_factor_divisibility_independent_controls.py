from pathlib import Path
import json,struct,subprocess,sympy as S
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
base='work/8194_row_factor';G=k+7;spec=base+'_factor.bin.gz';sh=save(spec,struct.pack('<IIIIII',0x41533456,21,0,1,0,1)+item(16,G));cases=[]
def run(args,ok=True):
 p=subprocess.run(args,capture_output=True,text=True,timeout=60);assert(p.returncode==0)==ok,(args,p.stdout,p.stderr);return p
for label in ['all_divisible','bad_source','bad_target']:
 C={10:{16:G,64:S.Integer(1)},20:{16:G*(t+7),64:k+9},6000:{16:G*(k+9),64:t+10},6001:{16:G*(t+11),64:k+11},6002:{16:G,64:S.Integer(1)}}
 if label=='bad_source':C[20][16]+=1
 if label=='bad_target':C[6001][16]+=1
 parent=base+'_'+label+'.bin.gz';ih=save(parent,matrix(C,2));prefix=base+'_'+label;run(['work/8193_native',parent,spec,prefix,ih,sh]);r=json.load(open(prefix+'.json'));a=r['rows'][0]
 div=lambda key:S.div(S.Poly(C[key][16],k,t,domain='QQ'),S.Poly(G,k,t,domain='QQ'))[1].is_zero
 sources=all(div(key)for key in [10,20]);targets=all(div(key)for key in [6000,6001,6002]);assert a['all_source_numerators_divisible']==sources
 assert a['all_target_numerators_divisible']==(targets if sources else None)
 assert r['accepted_rows']==int(sources and targets)and r['all_sources_but_not_targets_rows']==int(sources and not targets)
 if label=='all_divisible':assert a['new_known_unit_source_cells']==1 and(a['source_NN_before'],a['source_NN_after'])==(6,3)
 run(['work/8193_native',parent,spec,prefix+'_bad_SHA','0'*64,sh],False)
 cases.append(dict(case=label,all_exact_divisibility_flags_match_independent_Sympy=True))
bad=base+'_bad_known_factor.bin.gz';bh=save(bad,struct.pack('<IIIIII',0x41533456,21,0,1,0,1)+item(16,k-1));run(['work/8193_native',parent,bad,base+'_bad_factor',ih,bh],False)
assert G.subs({k:-7,t:11})==0 and all(f.subs({k:-7,t:11})!=0 for f in SF)
Path('work/8194_row_factor_divisibility_certificate.json').write_text(json.dumps(dict(status='PASS_FULL_ROW_FACTOR_PREVIEW_ALL_SOURCE_TARGET_DIVISIBILITY_NN_UNITS_AND_SUBSET_ROW_OBSTRUCTION_CONTROLS',cases=cases,source_failure_target_not_claimed_checked=True,whole_input_SHA_required=True,declared_known_factor_coprimality_required=True,unknown_factor_zero_parameter_point_not_excluded=True,large_matrix_row_transform_not_applied=True),indent=2)+'\n');print('ROW_FACTOR_EXACT_DIVISIBILITY_CONTROLS_PASS')
