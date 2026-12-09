from pathlib import Path
s=Path('work/6615_select_H_residual_actual_frame.py').read_text()
s=s.replace('import hashlib,json,struct,time','import hashlib,json,struct,time,gzip')
s=s.replace("path=Path('work/6614_H_708_parallel_unit_prefix_residual.bin');data=path.read_bytes()","path=Path('work/7048_actual_fixed_kappa3_unit_prefix_residual.bin.gz');data=gzip.decompress(path.read_bytes())")
s=s.replace("[(1000000007,2),(1000000009,3),(1000000007,8)]","[(1000000007,5),(1000000009,7),(1000000007,3)]")
s=s.replace('6615_H_original_PB_actual_frame','7049_fixed_kappa3_actual_frame').replace('kappa_on_H','original_tau').replace('FINITE_H_RESIDUAL_FRAME_ONLY','FINITE_FIXED_KAPPA3_RESIDUAL_FRAME_ONLY').replace('UNTRUSTED_FINITE_GUIDED_H_ORIGINAL_PB_ACTUAL_RESIDUAL_FRAME_NOT_MEMBERSHIP_PROOF','UNTRUSTED_FINITE_GUIDED_FIXED_KAPPA3_ORIGINAL_PL_ACTUAL_FRAME_NOT_MEMBERSHIP_PROOF')
s=s.replace('Original L3 assumed; 258 exact known-unit prefix operations/source binding and all-row integer identities still required. No characteristic-zero upper rank or original B necessity concluded.','Original kappa=3, serialized k=original tau; original L3 NOT assumed. Five exact six-unit prefix operations and actual source binding / all-row integer identities still require independent checks. Finite frame selection proves no characteristic-zero upper rank or necessity.')
exec(compile(s,__file__,'exec'))
