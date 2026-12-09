from pathlib import Path
s=Path('work/6615_select_H_residual_actual_frame.py').read_text().replace('import hashlib,json,struct,time','import hashlib,json,struct,time,gzip')
s=s.replace("path=Path('work/6614_H_708_parallel_unit_prefix_residual.bin');data=path.read_bytes()","path=Path('work/7067_direct_root_fixed_kappa3_unit_prefix_residual.bin.gz');data=gzip.decompress(path.read_bytes())")
s=s.replace("[(1000000007,2),(1000000009,3),(1000000007,8)]","[(1000000007,5),(1000000009,7),(1000000007,3)]")
s=s.replace('6615_H_original_PB_actual_frame','7070_direct_root_fixed_kappa3_actual_frame').replace('kappa_on_H','original_tau').replace('FINITE_H_RESIDUAL_FRAME_ONLY','FINITE_DIRECT_ROOT_KAPPA3_RESIDUAL_FRAME_ONLY').replace('UNTRUSTED_FINITE_GUIDED_H_ORIGINAL_PB_ACTUAL_RESIDUAL_FRAME_NOT_MEMBERSHIP_PROOF','UNTRUSTED_FINITE_GUIDED_DIRECT_ROOT_KAPPA3_ACTUAL_PL_FRAME_NOT_MEMBERSHIP_PROOF')
s=s.replace('Original L3 assumed; 258 exact known-unit prefix operations/source binding and all-row integer identities still required. No characteristic-zero upper rank or original B necessity concluded.','Original kappa=3; serialized k=original tau. Actual original PL root after817 verified k/tau unit operations, then172 six-factor pivots. NO original L3 or flat6 assumed. No later bivariate row/source completion stages used. Finite frame diagnostic only.')
exec(compile(s,__file__,'exec'))
