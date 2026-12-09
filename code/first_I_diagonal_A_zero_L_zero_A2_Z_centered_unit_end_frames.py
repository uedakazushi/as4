"""L-zero: closed A2 AS exclusion and actual Z-centered p7/m3 unit-end frames."""
import json,time,signal,resource
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT="research_inputs/first_I_diagonal_A_zero_L_zero_A2_all_closed_positive_P_weights.json.gz"
def A2_closed_source(field_input):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('h', 'p', 's', 'k'))
    h, p, s, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 4
    x = field_input
    q = k * k + k + 1
    degree = int(q.degrees()[3])
    assert q.factor()[1] == [(q, 1)]
    qu = fmpq_poly([q.to_dict().get((0, 0, 0, j), 0) for j in range(degree + 1)])
    def reduce(P):
        Q, R = divmod(a.bound(P), q)
        assert a.bound(a.pmul(Q, q) + R) == P
        return a.bound(R)
    def mul(P, Q):
        return reduce(a.pmul(P, Q))
    def inv(P):
        assert P and all((not any(mo[:3]) for mo in P.to_dict()))
        pu = fmpq_poly([P.to_dict().get((0, 0, 0, j), 0) for j in range(int(P.degrees()[3]) + 1)])
        g, u, v = pu.xgcd(qu)
        assert g == 1
        im = a.C.from_dict({(0, 0, 0, j): c for j, c in enumerate(u.coeffs())})
        assert mul(P, im) == a.o
        return im
    unitimages = []
    for text in x['working_unit_texts']:
        P = fmpq_mpoly(text, a.C)
        image = reduce(P)
        assert image
        unitimages.append(image)
    records = []
    for rec in x['records']:
        idx = rec['source_index']
        P = fmpq_mpoly(rec['actual_scaled_source_text'], a.C)
        image = reduce(P)
        v = image
        U = a.o
        divisions = []
        if v:
            for j, f in enumerate(unitimages):
                if f.is_constant() or all((not any(mo[:3]) for mo in f.to_dict())):
                    continue
                while v and (not v.is_constant()) and (not v % f):
                    quotient = v // f
                    assert a.pmul(quotient, f) == v
                    v = quotient
                    U = mul(U, f)
                    divisions.append(j)
            lead = max((mo[:3] for mo in v.to_dict()))
            c = a.C.from_dict({(0, 0, 0, mo[3]): c for mo, c in v.to_dict().items() if mo[:3] == lead})
            ci = inv(c)
            normal = mul(v, ci)
            assert mul(normal, c) == v
            assert mul(mul(normal, c), U) == image
        else:
            c = a.o
            ci = a.o
            normal = a.z
        records.append({'source_index': idx, 'actual_old_polynomial_text': str(P), 'actual_closed_field_image_text': str(image), 'actual_removed_known_workingunit_image_indices': divisions, 'actual_removed_workingunit_product_text': str(U), 'actual_coefficient_field_unit_text': str(c), 'actual_coefficient_field_unit_inverse_text': str(ci), 'actual_normalized_closed_field_source_text': str(normal)})
        print('CLOSED_SPECTRAL_M_MODULE_SOURCE', 'A2', idx, normal.degrees(), len(normal.to_dict()), a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
    assert records[-1]['source_index'] == len(records) - 1
    out = {'status': 'ALL_CLOSED_SPECTRAL_TRUE_M_ACTION_MODULE_SOURCE_NATIVE_PASS', 'case': 'A2', 'actual_irreducible_spectral_minimal_polynomial_text': str(q), 'closed_field_degree': degree, 'actual_working_unit_images': list(map(str, unitimages)), 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
    print('CLOSED_SPECTRAL_MODULE_SOURCE_NATIVE_PASS', 'A2', a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)

    return finish(out,a,st)

def A2_positive(fresh,fixed,field_input):
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('h','p','s','k'));h,p,s,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4
    a.units=[fmpq_mpoly(t,a.C)for t in field_input['working_unit_texts']]
    D=p*s*(p-1)*(p+1)*(p*p+1)*(p*p-p+1)*(s-1)*(p-s)*(p+s)*(p*k-s*(k*k+k+1))*(2*p*p*k*k+2*p*s+(p-1)*(k*k+1));a.unit(D)
    q=k*k+k+1;assert fresh['actual_irreducible_spectral_minimal_polynomial_text']==str(q)
    T=a.bound(fmpq_mpoly(fresh['records'][-1]['actual_normalized_closed_field_source_text'],a.C));weights=fixed['weights'];assert len(weights)==len(fresh['records'])-1==13;total=a.z
    for rec,text in zip(fresh['records'][:-1],weights):
        P=a.bound(fmpq_mpoly(rec['actual_normalized_closed_field_source_text'],a.C));w=a.bound(fmpq_mpoly(text,a.C));assert not w or all(not mo[0]and mo[3]<2 for mo in w.to_dict());total=a.bound(total+a.pmul(P,w))
    difference=a.bound(total-a.pmul(D,T));Q,R=divmod(difference,q);assert not R and a.pmul(Q,q)==difference
    out={'all_full_char_zero_positive_actual_P_mod_A2_coefficients_exact':True,'actual_P_target_text':str(T),'actual_old_workingunit_multiplier_text':str(D),'actual_weights':weights,'actual_A2_quotient_text':str(Q),'scope':'ONLYproperL0ALL2closedA2rootsoriginalASempty. FullQQ[h,p,s,k]sumwiVi-D*T=A2Q;DoldASunit,TactualPderivedunit. A2ASunitONL0,notglobalA0.'}
    return finish(out,a,st)
def Z_centered_source_and_unit_ends(Lsource):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'm', 'k'))
    p, m, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    old = fmpq_mpoly_ctx.get(('p', 'c', 'k'))
    x = Lsource
    extra = Lsource['extra']
    ci = a.norm(2 * p * m - 2 * p * p * k * k - (p - 1) * (k * k + 1), 2 * p)
    def image(P):
        if not P:
            return a.Z
        dc = int(P.degrees()[1])
        co = [a.poly(a.C.from_dict({(mo[0], 0, mo[2]): q for mo, q in P.to_dict().items() if mo[1] == j})) for j in range(dc + 1)]
        v = co[-1]
        for j in range(dc - 1, -1, -1):
            v = a.add(a.mul(v, ci), co[j])
        return v
    units = [p, m]
    unitrecords = []
    for text in x['working_unit_texts']:
        v = image(fmpq_mpoly(text, old))
        assert v[0]
        sc, ff = v[0].factor()
        back = a.C.constant(sc)
        for f, e in ff:
            for j in range(e):
                back = a.pmul(back, f)
            f = f / f.leading_coefficient()
            if f not in units:
                units.append(f)
        assert back == v[0]
        unitrecords.append({'actual_old_unit_text': text, 'actual_centered_image': a.encode(v), 'actual_numerator_factorization': [(str(f), int(e)) for f, e in ff]})
    a.units = units
    for rec in unitrecords:
        v = a.decode(rec['actual_centered_image'])
        a.unit(v[0])
        a.unit(v[1])
    pp, cc, kk = old.gens()
    assert image(2 * pp * pp * kk * kk + 2 * pp * cc + (pp - 1) * (kk * kk + 1)) == a.poly(2 * p * m)
    texts = [r['actual_parameter_necessary_text'] for r in x['records']] + [extra['actual_additional_parameter_necessity_text'], extra['actual_derived_P_unit_target_text']]
    records = []
    status = 'RUNNING'
    error = None
    try:
        for idx, text in enumerate(texts):
            v = image(fmpq_mpoly(text, old))
            oldv = v
            U = a.o
            for f in units:
                while v[0] and (not v[0].is_constant()) and (not v[0] % f):
                    v = a.norm(v[0] // f, v[1])
                    U = a.pmul(U, f)
            assert a.mul(v, a.poly(U)) == oldv
            a.unit(U)
            a.unit(v[1])
            records.append({'source_index': idx, 'actual_old_text': text, 'actual_removed_AS_unit_text': str(U), 'actual_centered_fraction': a.encode(v), 'actual_polynomial_text': str(v[0])})
            print('L0_CENTERED_Z_M_UNIT_SOURCE', idx, v[0].degrees(), v[1].degrees(), len(v[0].to_dict()), a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        base = fmpq_mpoly(records[0]['actual_polynomial_text'], a.C)
        bar = a.C.from_dict({(mo[0], mo[1], 0): q for mo, q in base.to_dict().items() if mo[2] == 0})
        a.unit(bar)
        print('L0_CENTERED_Z_M_UNIT_K0_REFERENCE', str(bar), base.degrees(), flush=True)
        status = 'ALL_L0_ACTUAL_Z_UNIT_CENTERED_SOURCES_K0_REFERENCE_UNIT_NATIVE_PASS'
    except Exception as e:
        status = 'STOP_RESOURCE_OR_ALGORITHM_GATE'
        error = {'source_index': idx, 'type': type(e).__name__, 'message': str(e)}
    finally:
        signal.alarm(0)
        out = {'status': status, 'error': error, 'actual_c_image': a.encode(ci), 'actual_Z_image_text': str(2 * p * m), 'working_unit_texts': list(map(str, units)), 'actual_working_unit_images': unitrecords, 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
        print('L0_CENTERED_Z_UNIT_SOURCE_FINISH', status, error, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)

    assert out['status']=='ALL_L0_ACTUAL_Z_UNIT_CENTERED_SOURCES_K0_REFERENCE_UNIT_NATIVE_PASS'
    F=fmpq_mpoly(records[0]['actual_polynomial_text'],a.C);t=k*k+1;qm=k*k-2*k-1;A2=k*k+k+1;X3=k**3+k*k+2*k+1;H2=2*p*p*k*(k+1)+(p-1)*A2
    new_units=[X3,H2,A2]
    for f in new_units:
     if f not in a.units:a.units.append(f)
    def section(var,j):return a.bound(a.C.from_dict({tuple(0 if i==var else v for i,v in enumerate(mo)):q for mo,q in F.to_dict().items()if mo[var]==j}))
    expected=[(0,7,-4*qm*(k+1)**2*t*t*k**4),(0,0,qm*k*k*t*t*A2*A2),(1,3,4*p**4*k*(k-1)*(k+1)*X3),(1,0,-qm*(p-1)*k*k*t*t*(p+1)**2*H2**2),(2,0,-4*p**5*m*m)]
    ends=[]
    for var,j,value in expected:
     actual=section(var,j);assert actual==a.bound(value);a.unit(actual);ends.append({'variable_index':var,'power':j,'actual_coefficient_text':str(actual),'actual_unit_factorization':a.unit(actual)})
    out['actual_five_reference_unit_end_coefficients']=ends;out['working_unit_texts_after_all_closed_L0_gates']=list(map(str,a.units))

    return finish(out,a,st)

def p7_monic_module(centered):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'm', 'k'))
    p, m, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = centered
    a.units = [fmpq_mpoly(t, a.C) for t in x['working_unit_texts']] + [k ** 3 + k * k + 2 * k + 1, 2 * p * p * k * (k + 1) + (p - 1) * (k * k + k + 1), k * k + k + 1]
    base = fmpq_mpoly(x['records'][0]['actual_polynomial_text'], a.C)
    def co(P, j):
        return a.C.from_dict({(0, mo[1], mo[2]): v for mo, v in P.to_dict().items() if mo[0] == j})
    LC = co(base, 7)
    a.unit(LC)
    monic = a.norm(base, LC)
    records = []
    status = 'RUNNING'
    error = None
    try:
        for idx in range(1, 14):
            v = a.poly(fmpq_mpoly(x['records'][idx]['actual_polynomial_text'], a.C))
            old = v
            ops = []
            while v[0] and v[0].degrees()[0] >= 7:
                d = int(v[0].degrees()[0])
                w = a.mul(a.norm(co(v[0], d), v[1]), a.poly(p ** (d - 7)))
                before = v
                v = a.sub(v, a.mul(w, monic))
                assert a.add(v, a.mul(w, monic)) == before
                ops.append(a.encode(w))
            pre = v
            U = a.o
            for f in a.units:
                while v[0] and (not v[0].is_constant()) and (not v[0] % f):
                    v = a.norm(v[0] // f, v[1])
                    U = a.pmul(U, f)
            assert a.mul(v, a.poly(U)) == pre
            a.unit(U)
            a.unit(v[1])
            assert v[0].degrees()[0] <= 6
            records.append({'source_index': idx, 'kind': 'ASunit_target' if idx == 13 else 'ASnecessity', 'actual_old_fraction': a.encode(old), 'actual_monic_p7_reduction_weights': ops, 'actual_AS_unit_removed_text': str(U), 'actual_p_degree_at_most_six_fraction': a.encode(v)})
            print('L0_GLOBAL_MONIC_P7_MODULE_ROW', idx, v[0].degrees(), v[1].degrees(), len(v[0].to_dict()), a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        status = 'ALL_L0_GLOBAL_P7_MONIC_M_K_MODULE_SOURCES_NATIVE_PASS'
    except Exception as e:
        status = 'STOP_RESOURCE_OR_ALGORITHM_GATE'
        error = {'source_index': idx, 'type': type(e).__name__, 'message': str(e)}
    finally:
        signal.alarm(0)
        out = {'status': status, 'error': error, 'actual_p7_leading_known_AS_unit_text': str(LC), 'actual_monic_p7_necessary': a.encode(monic), 'working_unit_texts': list(map(str, a.units)), 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
        print('L0_GLOBAL_MONIC_P7_MODULE_FINISH', status, error, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
    assert out['status']=='ALL_L0_GLOBAL_P7_MONIC_M_K_MODULE_SOURCES_NATIVE_PASS'
    return finish(out,a,st)

def p0_unit_adic_module(centered):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'm', 'k'))
    p, m, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = centered
    H2 = 2 * p * p * k * (k + 1) + (p - 1) * (k * k + k + 1)
    a.units = [fmpq_mpoly(t, a.C) for t in x['working_unit_texts']] + [k ** 3 + k * k + 2 * k + 1, H2, k * k + k + 1]
    base = fmpq_mpoly(x['records'][0]['actual_polynomial_text'], a.C)
    def co(P, j):
        return a.C.from_dict({(0, mo[1], mo[2]): q for mo, q in P.to_dict().items() if mo[0] == j})
    bar = co(base, 0)
    a.unit(bar)
    records = []
    status = 'RUNNING'
    error = None
    try:
        for idx in range(1, 14):
            v = a.poly(fmpq_mpoly(x['records'][idx]['actual_polynomial_text'], a.C))
            old = v
            ops = []
            for it in range(16):
                if not v[0] or v[0].degrees()[0] < 7:
                    break
                before = v
                rho = a.norm(co(v[0], 0), a.pmul(v[1], bar))
                a.unit(rho[1])
                W = a.sub(v, a.mul(rho, a.poly(base)))
                Q, R = divmod(W[0], p)
                assert not R and a.pmul(Q, p) == W[0]
                v = a.norm(Q, W[1])
                assert a.add(a.mul(a.poly(p), v), a.mul(rho, a.poly(base))) == before
                U = a.o
                pre = v
                for f in a.units:
                    while v[0] and (not v[0].is_constant()) and (not v[0] % f):
                        v = a.norm(v[0] // f, v[1])
                        U = a.pmul(U, f)
                assert a.mul(v, a.poly(U)) == pre
                a.unit(U)
                a.unit(v[1])
                ops.append({'actual_p0_reference_weight': a.encode(rho), 'actual_AS_unit_removed_text': str(U), 'actual_new_fraction': a.encode(v)})
            assert not v[0] or v[0].degrees()[0] < 7
            records.append({'source_index': idx, 'kind': 'ASunit_target' if idx == 13 else 'ASnecessity', 'actual_old_fraction': a.encode(old), 'operations': ops, 'actual_p_degree_six_fraction': a.encode(v)})
            print('L0_A2_UNIT_P_ADIC_QUADRATIC_SOURCE', idx, len(ops), v[0].degrees(), v[1].degrees(), len(v[0].to_dict()), a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        status = 'ALL_L0_A2_UNIT_CENTERED_P_ADIC_DEGREE_SIX_SOURCES_NATIVE_PASS'
    except Exception as e:
        status = 'STOP_RESOURCE_OR_ALGORITHM_GATE'
        error = {'source_index': idx, 'type': type(e).__name__, 'message': str(e)}
    finally:
        signal.alarm(0)
        out = {'status': status, 'error': error, 'actual_reference_p7_necessity_text': str(base), 'actual_p0_reference_workingunit_text': str(bar), 'working_unit_texts': list(map(str, a.units)), 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
        print('L0_A2_UNIT_P_ADIC_REGULARIZATION_FINISH', status, error, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
    assert out['status']=='ALL_L0_A2_UNIT_CENTERED_P_ADIC_DEGREE_SIX_SOURCES_NATIVE_PASS'
    return finish(out,a,st)

def m0_unit_adic_quadratics(centered):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'm', 'k'))
    p, m, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = centered
    H2 = 2 * p * p * k * (k + 1) + (p - 1) * (k * k + k + 1)
    a.units = [fmpq_mpoly(t, a.C) for t in x['working_unit_texts']] + [k ** 3 + k * k + 2 * k + 1, H2]
    base = fmpq_mpoly(x['records'][0]['actual_polynomial_text'], a.C)
    def co(P, j):
        return a.C.from_dict({(mo[0], 0, mo[2]): q for mo, q in P.to_dict().items() if mo[1] == j})
    bar = co(base, 0)
    a.unit(bar)
    records = []
    status = 'RUNNING'
    error = None
    try:
        for idx in range(1, 14):
            v = a.poly(fmpq_mpoly(x['records'][idx]['actual_polynomial_text'], a.C))
            old = v
            ops = []
            for it in range(16):
                if not v[0] or v[0].degrees()[1] < 3:
                    break
                before = v
                rho = a.norm(co(v[0], 0), a.pmul(v[1], bar))
                a.unit(rho[1])
                W = a.sub(v, a.mul(rho, a.poly(base)))
                Q, R = divmod(W[0], m)
                assert not R and a.pmul(Q, m) == W[0]
                v = a.norm(Q, W[1])
                assert a.add(a.mul(a.poly(m), v), a.mul(rho, a.poly(base))) == before
                U = a.o
                pre = v
                for f in a.units:
                    while v[0] and (not v[0].is_constant()) and (not v[0] % f):
                        v = a.norm(v[0] // f, v[1])
                        U = a.pmul(U, f)
                assert a.mul(v, a.poly(U)) == pre
                a.unit(U)
                a.unit(v[1])
                ops.append({'actual_m0_reference_weight': a.encode(rho), 'actual_AS_unit_removed_text': str(U), 'actual_new_fraction': a.encode(v)})
            assert not v[0] or v[0].degrees()[1] < 3
            records.append({'source_index': idx, 'kind': 'ASunit_target' if idx == 13 else 'ASnecessity', 'actual_old_fraction': a.encode(old), 'operations': ops, 'actual_m_quadratic_fraction': a.encode(v)})
            print('L0_H2_UNIT_M_ADIC_QUADRATIC_SOURCE', idx, len(ops), v[0].degrees(), v[1].degrees(), len(v[0].to_dict()), a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        status = 'ALL_L0_H2_UNIT_CENTERED_M_ADIC_QUADRATIC_SOURCES_NATIVE_PASS'
    except Exception as e:
        status = 'STOP_RESOURCE_OR_ALGORITHM_GATE'
        error = {'source_index': idx, 'type': type(e).__name__, 'message': str(e)}
    finally:
        signal.alarm(0)
        out = {'status': status, 'error': error, 'actual_reference_m_cubic_necessity_text': str(base), 'actual_m0_reference_workingunit_text': str(bar), 'working_unit_texts': list(map(str, a.units)), 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
        print('L0_H2_UNIT_M_ADIC_REGULARIZATION_FINISH', status, error, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
    assert out['status']=='ALL_L0_H2_UNIT_CENTERED_M_ADIC_QUADRATIC_SOURCES_NATIVE_PASS'
    return finish(out,a,st)

def true_m_action_module(quadratics):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'm', 'k'))
    p, m, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = quadratics
    a.units = [fmpq_mpoly(t, a.C) for t in x['working_unit_texts']]
    base = fmpq_mpoly(x['actual_reference_m_cubic_necessity_text'], a.C)
    def co(P, j):
        return a.C.from_dict({(mo[0], 0, mo[2]): v for mo, v in P.to_dict().items() if mo[1] == j})
    LC = co(base, 3)
    a.unit(LC)
    monic = a.norm(base, LC)
    records = []
    def add(P, idx, power, kind):
        v = a.poly(P)
        ops = []
        while v[0] and v[0].degrees()[1] >= 3:
            d = int(v[0].degrees()[1])
            w = a.mul(a.norm(co(v[0], d), v[1]), a.poly(m ** (d - 3)))
            before = v
            v = a.sub(v, a.mul(w, monic))
            assert a.add(v, a.mul(w, monic)) == before
            ops.append(a.encode(w))
        U = a.o
        before = v
        for f in a.units:
            while v[0] and (not v[0].is_constant()) and (not v[0] % f):
                v = a.norm(v[0] // f, v[1])
                U = a.pmul(U, f)
        assert a.mul(v, a.poly(U)) == before
        a.unit(U)
        a.unit(v[1])
        assert v[0].degrees()[1] <= 2
        records.append({'owner': {'source_index': idx, 'm_power': power}, 'kind': kind, 'actual_starting_polynomial_text': str(P), 'actual_monic_m3_reduction_weights': ops, 'actual_AS_unit_removed_text': str(U), 'actual_reduced_fraction': a.encode(v), 'actual_coefficient_vector_texts': [str(co(v[0], j)) for j in range(3)]})
        print('L0_NEW_TRUE_M_ACTION', idx, power, v[0].degrees(), v[1].degrees(), len(v[0].to_dict()), a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        return v[0]
    for r in x['records']:
        idx = r['source_index']
        v = a.decode(r['actual_m_quadratic_fraction'])
        a.unit(v[1])
        P = add(v[0], idx, 0, r['kind'])
        if idx in [2, 3, 4, 7, 8, 12]:
            for power in [1, 2]:
                P = add(a.pmul(P, m), idx, power, 'ASnecessity')
    signal.alarm(0)
    out = {'status': 'ALL_L0_H2_UNIT_CENTERED_TRUE_M_ACTION_MODULE_NATIVE_PASS', 'actual_reference_m3_monic_fraction': a.encode(monic), 'working_unit_texts': x['working_unit_texts'], 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
    print('L0_NEW_TRUE_M_MODULE_FINISH', a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)

    return finish(out,a,st)

def actual_P_m2_unit_target(module):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'm', 'k'))
    p, m, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = module
    a.units = [fmpq_mpoly(t, a.C) for t in x['working_unit_texts']]
    H = a.decode(x['actual_reference_m3_monic_fraction'])
    P = a.decode(x['records'][-1]['actual_reduced_fraction'])[0]
    records = []
    def co(P, j):
        return a.C.from_dict({(mo[0], 0, mo[2]): v for mo, v in P.to_dict().items() if mo[1] == j})
    for power in [1, 2]:
        old = P
        v = a.poly(a.pmul(m, P))
        ops = []
        while v[0] and v[0].degrees()[1] >= 3:
            d = int(v[0].degrees()[1])
            w = a.mul(a.norm(co(v[0], d), v[1]), a.poly(m ** (d - 3)))
            before = v
            v = a.sub(v, a.mul(w, H))
            assert a.add(v, a.mul(w, H)) == before
            ops.append(a.encode(w))
        pre = v
        U = a.o
        for f in a.units:
            while v[0] and (not v[0].is_constant()) and (not v[0] % f):
                v = a.norm(v[0] // f, v[1])
                U = a.pmul(U, f)
        assert a.mul(v, a.poly(U)) == pre
        a.unit(U)
        a.unit(v[1])
        P = v[0]
        records.append({'owner': {'source_index': 13, 'm_power': power}, 'kind': 'ASunit_target', 'actual_starting_P_text': str(old), 'actual_monic_m3_reduction_weights': ops, 'actual_AS_unit_removed_text': str(U), 'actual_reduced_fraction': a.encode(v), 'actual_coefficient_vector_texts': [str(co(v[0], j)) for j in range(3)]})
        print('L0_ACTUAL_P_TRUE_M_UNIT_ACTION', power, v[0].degrees(), v[1].degrees(), len(v[0].to_dict()), a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
    signal.alarm(0)
    out = dict(x)
    out['status'] = 'ALL_L0_H2_UNIT_CENTERED_ACTUAL_P_TRUE_M2_TARGET_NATIVE_PASS'
    out['records'] = x['records'][:-1] + [records[-1]]
    out['actual_target_action_chain'] = records
    out['native_products'] = a.products
    out['native_max_degrees'] = a.maxdegrees
    out['native_max_coefficient_bits'] = a.maxbits
    out['seconds'] = time.monotonic() - st
    print('L0_ACTUAL_P_TRUE_M2_UNIT_TARGET_PASS', a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)

    return finish(out,a,st)
