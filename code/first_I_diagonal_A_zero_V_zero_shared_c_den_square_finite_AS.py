"""V-zero: remove the shared c-denominator square without expanding eta176."""
import json,time,signal,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish

def shared_c_denominator_square(previous201):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('e', 'c', 'k'))
    e, c, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = previous201
    maps = x['fresh_entire_revision200_finite_AS_replay']['fresh_rational_c_m_AS_maps_and_unexpanded_eta_nonzero_degree_bound']
    oldC = fmpq_mpoly_ctx.get(('m', 'c', 'k'))
    base = fmpq_mpoly(maps['actual_remaining_base_necessity_text'], oldC)
    cimage = a.decode(maps['actual_c_image'])
    mimage = a.decode(maps['actual_m_image_on_Q_unit'])
    eimage = a.mul(mimage, a.inv(cimage))
    assert a.mul(eimage, cimage) == mimage
    EN, ED = eimage
    CN, CD = cimage
    MN, MD = mimage
    assert a.pmul(EN, CN) == MN and a.pmul(ED, CD) == MD
    assert [int(P.degrees()[2]) for P in [EN, ED, CN, CD]] == [30, 25, 32, 33]
    trans = a.bound(a.C.from_dict({(mo[0], mo[0] + mo[1], mo[2]): q for mo, q in base.to_dict().items()}))
    assert trans.degrees()[0:2] == (2, 3)
    records = []
    bound = 0
    for mo, q in sorted(base.to_dict().items()):
        mi, ci, ki = map(int, mo)
        j = mi + ci
        assert j <= 3
        oldCDexp = 2 - mi + 3 - ci
        newCDexp = 3 - j
        assert oldCDexp == newCDexp + 2
        budget = mi * 30 + (2 - mi) * 25 + j * 32 + (3 - j) * 33 + ki
        bound = max(bound, budget)
        records.append({'actual_original_m_c_k_exponents': [mi, ci, ki], 'actual_coefficient': str(q), 'actual_e_c_k_exponents': [mi, j, ki], 'old_c_denominator_exponent': oldCDexp, 'new_c_denominator_exponent': newCDexp, 'actual_new_numerator_degree_budget': budget})
    assert bound == 176
    kv = fmpq(2)
    def value(poly):
        assert all((not mo[0] and (not mo[1]) for mo in poly.to_dict()))
        v = fmpq(0)
        for mo, q in poly.to_dict().items():
            v += q * kv ** int(mo[2])
        a.bound(a.C.constant(v))
        return v
    EV = value(EN) / value(ED)
    CV = value(CN) / value(CD)
    MV = value(MN) / value(MD)
    assert MV == EV * CV
    res = fmpq(0)
    for mo, q in trans.to_dict().items():
        res += q * EV ** int(mo[0]) * CV ** int(mo[1]) * kv ** int(mo[2])
        a.bound(a.C.constant(res))
    assert res and res == fmpq(maps['exact_witness_base_necessity_value'])
    clear = value(ED) ** 2 * value(CD) ** 3
    witness = a.bound(a.C.constant(res * clear))
    assert witness
    signal.alarm(0)
    out = {'status': 'V_ZERO_ALL_CLOSED_SHARED_C_DENOMINATOR_SQUARE_REMOVAL_FINITE_352_NATIVE_PREFIX_PASS', 'actual_original_base_necessity_text': str(base), 'actual_e_equals_m_over_c_image': a.encode(eimage), 'actual_c_image': a.encode(cimage), 'actual_m_image': a.encode(mimage), 'actual_base_after_m_equals_e_c_text': str(trans), 'all_normalized_m_numerator_and_denominator_product_identities_exact': True, 'all_unexpanded_eta_old_equals_cden_squared_times_new_termwise_exponents_exact': True, 'term_records': records, 'unexpanded_new_eta_numerator_degree_bound': bound, 'unexpanded_old_eta_degree_bound_retained': 242, 'actual_shared_AS_unit_factor_text': str(a.pmul(CD, CD)), 'actual_witness_k': str(kv), 'actual_witness_e': str(EV), 'actual_witness_c': str(CV), 'actual_witness_m': str(MV), 'actual_witness_base_value': str(res), 'actual_new_cleared_eta_nonzero_witness_text': str(witness), 'entire_V_zero_normalized_AS_bound_both_u_per_Nak_sign': 352, 'new_entire_VZ_zero_bound': 11328, 'new_entire_A0_finite_exception_envelope_bound': 43638, 'scope': '201allQ6/Q20closedASempty=>ALLremainingV0c/mrationalmapsunique,dennonzero/cunit. cDen^2ASunit,cDen33/eDen25native<=66. NewETA176NOTexpanded/notallclosedeta-coefficientreplay;termwisecompositiondegree+exactk2nonzero=>finite<=176κ,uniquephysicalparams/phase*2u=>352. RetainZ0Vunit10976/Cu15480/openbadleading16830=>11328VZclosed/43638globalfiniteexceptionenvelope;outsideenvelopestillproperAScurveOPEN.', 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
    print('V0_SHARED_C_DEN_SQUARE_FINITE_352_NATIVE_PASS', a.products, a.maxdegrees, a.maxbits, 'eta176NOTexpanded', time.monotonic() - st, flush=True)
    assert maps['unexpanded_eta_numerator_degree_bound']==242
    assert bound+2*int(CD.degrees()[2])==242
    back=oldC.from_dict({(mo[0],mo[1]-mo[0],mo[2]):v for mo,v in trans.to_dict().items()})
    assert back==base
    return finish(out,a,st)

def primitive_known_AS_unit_content(refined176,previous201):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('e', 'c', 'k'))
    e, c, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = refined176
    base = a.C.from_dict(fmpq_mpoly(x['actual_original_base_necessity_text'], fmpq_mpoly_ctx.get(('m', 'c', 'k'))).to_dict())
    EN, ED = a.decode(x['actual_e_equals_m_over_c_image'])
    CN, CD = a.decode(x['actual_c_image'])
    inputs = {}
    polys = {}
    def factors(P):
        scalar, ff = P.factor()
        dd = {}
        actual = a.C.constant(scalar)
        for f, z in ff:
            for j in range(z):
                actual = a.pmul(actual, f)
            lc = f.leading_coefficient()
            scalar *= lc ** int(z)
            f = f / lc
            key = str(f)
            dd[key] = dd.get(key, 0) + int(z)
            polys[key] = f
        assert actual == P
        return (scalar, dd)
    for name, P in [('EN', EN), ('ED', ED), ('CN', CN), ('CD', CD)]:
        inputs[name] = factors(P)
    terms = []
    for mi, ci in sorted(set((mo[:2] for mo in base.to_dict()))):
        coeff = a.C.from_dict({(0, 0, mo[2]): q for mo, q in base.to_dict().items() if mo[:2] == (mi, ci)})
        scalar, dd = factors(coeff)
        j = int(mi + ci)
        powers = {'EN': int(mi), 'ED': 2 - int(mi), 'CN': j, 'CD': 3 - j}
        for name, power in powers.items():
            scalar *= inputs[name][0] ** power
            for f, z in inputs[name][1].items():
                dd[f] = dd.get(f, 0) + z * power
        dd = {f: z for f, z in dd.items() if z}
        terms.append({'actual_original_m_c_powers': [int(mi), int(ci)], 'actual_scalar': str(scalar), 'actual_factor_powers': dd})
    common = dict(terms[0]['actual_factor_powers'])
    for row in terms[1:]:
        common = {f: min(z, row['actual_factor_powers'].get(f, 0)) for f, z in common.items() if row['actual_factor_powers'].get(f, 0)}
    deg = sum((int(polys[f].degrees()[2]) * z for f, z in common.items()))
    newbound = 176 - deg
    print('V0_ETA176_COMMON_AS_UNIT_FACTOR_DEGREE', deg, [(f, z) for f, z in common.items()], 'NEW_DEGREE_BOUND', newbound, flush=True)
    for row in terms:
        row['actual_reduced_factor_powers'] = {f: z - common.get(f, 0) for f, z in row['actual_factor_powers'].items() if z - common.get(f, 0)}
        d = sum((int(polys[f].degrees()[2]) * z for f, z in row['actual_reduced_factor_powers'].items()))
        row['actual_reduced_term_degree'] = d
        assert d <= newbound
    signal.alarm(0)
    out = {'status': 'UNEXPANDED_ETA176_COMMON_KNOWN_AS_UNIT_FACTOR_DEGREE_NATIVE_INPUT_FACTOR_PASS', 'input_factorizations': {k: {'scalar': str(v[0]), 'factors': v[1]} for k, v in inputs.items()}, 'term_records': terms, 'actual_common_AS_unit_factor_powers': common, 'actual_common_AS_unit_factor_degree': deg, 'primitive_unexpanded_eta_degree_bound': newbound, 'entire_V_zero_normalized_AS_candidate_bound_both_u': 2 * newbound, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
    print('V0_ETA176_CONTENT_FINISH', a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
    assert deg==25 and newbound==151
    old_units=previous201['fresh_all_actual_M_coordinate_15_Q_and_actual_P_sources']['working_unit_texts']
    oldctx=fmpq_mpoly_ctx.get(('m','c','k'));a.units=[]
    for text in old_units:
     P=fmpq_mpoly(text,oldctx)
     if all(not mo[0]and not mo[1]for mo in P.to_dict()):a.units.append(a.C.from_dict(P.to_dict()))
    F=a.o
    for text,power in common.items():
     f=fmpq_mpoly(text,a.C);a.unit(f)
     for j in range(power):F=a.pmul(F,f)
    a.unit(F);assert F.degrees()[2]==25
    for f,power in CD.factor()[1]:
     f=f/f.leading_coefficient()
     if f not in a.units:a.units.append(f)
    a.unit(CD);combined=a.pmul(a.pmul(CD,CD),F);a.unit(combined);assert combined.degrees()[2]==91
    kv=fmpq(2);Fvalue=sum((q*kv**int(mo[2])for mo,q in F.to_dict().items()),fmpq(0));assert Fvalue
    primitive_value=fmpq(refined176['actual_new_cleared_eta_nonzero_witness_text'])/Fvalue;a.bound(a.C.constant(primitive_value));assert primitive_value
    out.update(status='V_ZERO_UNEXPANDED_ETA151_KNOWN_AS_UNIT_CONTENT_FINITE302_EXACT',actual_common_known_AS_unit_factor_text=str(F),actual_combined_cden_square_and_known_content_AS_unit_factor_text=str(combined),actual_combined_AS_unit_factor_degree=91,actual_primitive_eta_nonzero_witness=str(primitive_value),entire_V_zero_normalized_AS_candidate_bound_both_u=302,new_entire_VZ_zero_bound=11278,new_entire_A0_finite_exception_envelope_bound=43588,scope='ONLYold201V0ASmaps. AllfourEN/ED/CN/CDnonzeroonAS;commoncontentalsoexplicitqminus^2*F4^2*(k-1)^3*B5^2oldphysicalASunits. eta242=CD^2*F25*eta151byformaltermwisefactoridentities. Noeta176/151/242expansion,notcoefficientreplaythere. Actualexpandedcombinedunitfactor91within100. Primitiveeta151nonzerowitnessk2anddegreebound=>allclosedASfinite<=302bothu/sign.')
    return finish(out,a,st)
