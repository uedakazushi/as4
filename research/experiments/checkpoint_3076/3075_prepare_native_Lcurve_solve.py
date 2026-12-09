from pathlib import Path
p=Path('work/3056_D0_fraction_free_small_solve.py').read_text().replace('3054_D0_small_field_selected','3074_Lcurve_small_field_selected');a=p.index('M=[a+b for a,b in zip(A,B)]');b=p.index('# original source coefficient weights',a)
p=p[:a]+'''import sys,importlib
sys.path.insert(0,'work');bridge=importlib.import_module('3073_native_polynomial_matrix');print('NATIVE_MATRIX_SOLVE_START',n,time.monotonic()-start,flush=True)
Y,D=bridge.solve(A,B,method='solve',verify=True);print('NATIVE_MATRIX_PROJECTED_SOLVE_PASS',n,D.degree(),time.monotonic()-start,flush=True)
'''+p[b:];p=p.replace('3056_D0','3075_Lcurve');Path('work/3075_native_Lcurve_small_solve.py').write_text(p)
