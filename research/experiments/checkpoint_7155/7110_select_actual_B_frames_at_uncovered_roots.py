from pathlib import Path
s=Path('work/6615_select_H_residual_actual_frame.py').read_text().replace('import hashlib,json,struct,time','import hashlib,json,struct,time,gzip')
s=s.replace("path=Path('work/6614_H_708_parallel_unit_prefix_residual.bin');data=path.read_bytes()","path=Path('work/7079_conditional_B_fixed_kappa3_unit_prefix_residual.bin.gz');data=gzip.decompress(path.read_bytes())")
s=s.replace("[(1000000007,2),(1000000009,3),(1000000007,8)]","[(1000000007,756531399),(1000000007,302002885),(1000000007,666666674),(1000000007,5),(1000000009,7),(1000000007,3)]")
s=s.replace('if passed and frame is None:','if passed and rank==156 and frame is None:')
s=s.replace('6615_H_original_PB_actual_frame','7110_uncovered_root_conditional_B_actual_frame').replace('kappa_on_H','original_tau').replace('FINITE_H_RESIDUAL_FRAME_ONLY','FINITE_ACTUAL_B_UNCOVERED_FACTOR_ROOT_FRAME_ONLY').replace('UNTRUSTED_FINITE_GUIDED_H_ORIGINAL_PB_ACTUAL_RESIDUAL_FRAME_NOT_MEMBERSHIP_PROOF','UNTRUSTED_FINITE_GUIDED_ACTUAL_CONDITIONAL_B_FRAME_SELECTED_AT_UNCOVERED_ROOT')
s=s.replace('Original L3 assumed; 258 exact known-unit prefix operations/source binding and all-row integer identities still required. No characteristic-zero upper rank or original B necessity concluded.','Original L3 ASSUMED. Actual PB source; no flat6 assumed. Select156 actual sources at a finite root of uncovered irreducible15factor, also diagnose7factor and3s-8root. Discoveryonly; actual integer rows and exact denominator gcd required.')
exec(compile(s,__file__,'exec'))
