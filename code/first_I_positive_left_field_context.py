"""Explicit source/pencil localization for positive-left closed fields.
Monic quartic poles are handled by the gate; no vanished scalar is dropped
without replacing its old proof role by the actual positive-left minor.
"""
import json
from first_I_reflected_regular_points import archive
from first_I_E_regular_field import Context
from first_I_three_roots_unit_frames import inputs
from first_I_double_cubic_generic_exclusion import Division


def context(scratch):
    C=Context(scratch);_,gates,_=inputs(scratch);extra=json.loads((scratch/'raw/work/5894_double_surface_conditional_source_report.json').read_text())
    C.units=C.S21+C.model['parameter_contents']+extra['extra_parameter_contents']+[C.model['embedding_common_denominator'],C.a0w['common_denominator'],C.geom['coordinate_D']]+gates
    atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=atlas['finite_residual_factored_polynomial'];refs={r['polynomial']:r['reciprocal_primitive_factor']for r in atlas['primitive_reciprocal_factors']}
    C.units+=fs[14:27]+[refs[q]for q in fs[14:27]]
    E=Division(C.candidate)
    for i,text in enumerate(C.model['quadrics']):assert not E.reduce(E.parse(text),'actual_original_Q'+str(i))
    return C
