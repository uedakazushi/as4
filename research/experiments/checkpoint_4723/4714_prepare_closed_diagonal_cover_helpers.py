from pathlib import Path
import shutil
for src,dst in [('work/4694_generic_diagonal_projective_model.py','code/diagonal_projective_candidate_models.py'),('work/4704_apolar_basis_trace.py','code/apolar_finite_filtration_basis_trace.py'),('work/4705_local_product_field.py','code/finite_split_fiber_product.py')]:shutil.copy2(src,dst)
p=Path('code/diagonal_projective_candidate_models.py');s=p.read_text().replace("scale_expr=S.one if hasattr(S,'one') else S.Integer(1)","scale_expr=S.Integer(1)");p.write_text(s)
