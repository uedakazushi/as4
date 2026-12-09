"""New projective protocol replaces finite-root leading-unit assumptions.
The homogeneous quotient resultant is an additional required actual witness.
"""
import json
from first_I_reflected_regular_points import archive
from first_I_E_regular_field import Context
from first_I_three_roots_unit_frames import inputs
from first_I_double_cubic_generic_exclusion import Division
from first_I_positive_left_regular_frame_gate import gate as frame_gate
from first_I_projective_ratio_completeness import witness


def context(scratch):
    C=Context(scratch);_,gates,_=inputs(scratch);assert len(gates)>=9;extra=json.loads((scratch/'raw/work/5894_double_surface_conditional_source_report.json').read_text())
    # gates[:3] are affine leading coefficients. Their old proof role is
    # replaced by the actual homogeneous resultant in gate(),not by omission.
    C.units=C.S21+C.model['parameter_contents']+extra['extra_parameter_contents']+[C.model['embedding_common_denominator'],C.a0w['common_denominator'],C.geom['coordinate_D']]+gates[3:]
    atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=atlas['finite_residual_factored_polynomial'];refs={r['polynomial']:r['reciprocal_primitive_factor']for r in atlas['primitive_reciprocal_factors']};C.units+=fs[14:27]+[refs[q]for q in fs[14:27]]
    E=Division(C.candidate)
    for i,text in enumerate(C.model['quadrics']):assert not E.reduce(E.parse(text),'actual_original_Q'+str(i))
    return C


def gate(pt,C):
    a0=frame_gate(pt,C);a0['complete_projective_ratio_witness']=witness(pt,C);return a0
