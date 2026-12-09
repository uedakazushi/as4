from pathlib import Path
s=Path('work/7059_select_alternate_fixed_kappa3_actual_frame.py').read_text().replace('7049_fixed_kappa3_actual_frame.json','7080_conditional_B_fixed_kappa3_actual_frame.json').replace('7048_actual_fixed_kappa3_unit_prefix_residual.bin.gz','7079_conditional_B_fixed_kappa3_unit_prefix_residual.bin.gz').replace('7059_alternate_fixed_kappa3_actual_frame','7102_lowdegree_alternate_conditional_B_fixed_kappa3_actual_frame').replace('Original kappa=3, serialized k=original tau, L3 NOT assumed.','Conditional original PB nine-dimensional source, original L3 ASSUMED; no flat6 assumed. Original kappa=3, serialized k=original tau.')
s=s.replace('keys[j] in old,cost[j],-keys[j]','cost[j][0],keys[j] in old,cost[j][2],cost[j][1],-keys[j]')
exec(compile(s,__file__,'exec'))
