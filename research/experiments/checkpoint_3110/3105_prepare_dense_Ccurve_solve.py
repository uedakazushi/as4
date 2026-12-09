from pathlib import Path
p=Path('work/3100_big_integer_safe_Ccurve_solve.py').read_text().replace('3096_Ccurve_small_field_selected','3104_Ccurve_dense_field_selected');a=p.index("n=meta['rank'];mons=");b=p.index('originalA=',a);p=p[:a]+'''n=meta['rank'];fns=meta['coordinate_functionals']
A=[[sum((int(q)*cofs[j].get(tuple(m),fmpz_poly([]))for m,q in fn),fmpz_poly([]))for j in range(n)]for fn in fns]
B=[[sum((int(q)*cofs[n+j].get(tuple(m),fmpz_poly([]))for m,q in fn),fmpz_poly([]))for j in range(6)]for fn in fns];'''+p[b:];p=p.replace('3100_Ccurve','3105_Ccurve');Path('work/3105_native_dense_Ccurve_solve.py').write_text(p)
