"""G24 polynomial cubic frame with an actual projective ratio witness."""
import json
from first_I_reflected_regular_points import archive
from first_I_E_regular_field import Context
from first_I_three_roots_unit_frames import inputs
from first_I_G24_cubic_chart import construct
from first_I_G24_positive_polynomial_frame_gate import gate as polynomial_gate
from first_I_projective_ratio_completeness import witness


def context(scratch):
    C=Context(scratch);_,gates,_=inputs(scratch);extra=json.loads((scratch/'raw/work/5894_double_surface_conditional_source_report.json').read_text());C.units=C.S21+C.model['parameter_contents']+extra['extra_parameter_contents']+[C.model['embedding_common_denominator'],C.a0w['common_denominator'],C.geom['coordinate_D']]+gates[3:]
    atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=atlas['finite_residual_factored_polynomial'];refs={r['polynomial']:r['reciprocal_primitive_factor']for r in atlas['primitive_reciprocal_factors']};C.units+=fs[14:27]+[refs[q]for q in fs[14:27]]
    C.G24_polynomial_frame=construct(scratch/'polynomial_chart');return C


def gate(pt,C):
    r=polynomial_gate(pt,C);r['complete_projective_ratio_witness']=witness(pt,C);return r
