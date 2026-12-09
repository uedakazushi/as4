from pathlib import Path
p=Path('work/3105_native_dense_Ccurve_solve.py').read_text().replace('3104_Ccurve_dense_field_selected','3108_Ccurve_sparse_field_selected').replace('3105_Ccurve','3109_Ccurve');Path('work/3109_native_sparse_Ccurve_solve.py').write_text(p)
