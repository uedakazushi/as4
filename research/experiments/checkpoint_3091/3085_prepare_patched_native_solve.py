from pathlib import Path
p=Path('work/3075_native_Lcurve_small_solve.py').read_text().replace('3074_Lcurve_small_field_selected','3084_Lcurve_patched_field_selected');a=p.index("n=meta['rank'];mons=");b=p.index('originalA=',a)
p=p[:a]+'''n=meta['rank'];fns=meta['coordinate_functionals']
A=[[sum((int(q)*cofs[j].get(tuple(m),fmpz_poly([]))for m,q in fn),fmpz_poly([]))for j in range(n)]for fn in fns]
B=[[sum((int(q)*cofs[n+j].get(tuple(m),fmpz_poly([]))for m,q in fn),fmpz_poly([]))for j in range(6)]for fn in fns];'''+p[b:];p=p.replace('3075_Lcurve','3085_Lcurve');Path('work/3085_native_Lcurve_patched_solve.py').write_text(p)
