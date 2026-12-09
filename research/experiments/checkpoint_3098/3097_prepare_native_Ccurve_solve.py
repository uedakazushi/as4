from pathlib import Path
p=Path('work/3075_native_Lcurve_small_solve.py').read_text().replace('3074_Lcurve_small_field_selected','3096_Ccurve_small_field_selected').replace('3075_Lcurve','3097_Ccurve');Path('work/3097_native_Ccurve_small_solve.py').write_text(p)
