from pathlib import Path
s=Path('work/7059_select_alternate_fixed_kappa3_actual_frame.py').read_text()
s=s.replace('7049_fixed_kappa3_actual_frame.json','7070_direct_root_fixed_kappa3_actual_frame.json').replace('7048_actual_fixed_kappa3_unit_prefix_residual.bin.gz','7067_direct_root_fixed_kappa3_unit_prefix_residual.bin.gz').replace('7059_alternate_fixed_kappa3_actual_frame','7073_direct_root_alternate_fixed_kappa3_actual_frame')
s=s.replace('Original kappa=3, serialized k=original tau, L3 NOT assumed.','Direct original PL root; original kappa=3, serialized k=original tau, L3 NOT assumed; no later bivariate source completion / unknown-pivot / row projections.')
exec(compile(s,__file__,'exec'))
