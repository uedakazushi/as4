"""Proper L-zero: actual P-unit phase, closed X3/H2 exclusions, and finite plane support."""
import json,time,signal,resource,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,fmpq
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish
INPUT="research_inputs/first_I_diagonal_A_zero_proper_L_zero_X3_all_closed_positive_P_weights.json.gz"
def global_P_phase(descent193,bridge194):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('n', 'r', 'c', 'k'))
    n, r, c, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 4
    qplus = k * k + 2 * k - 1
    C3 = k ** 3 - k * k + 3 * k - 1
    K = r * k - k * k - k - 1
    M = (k * k + 1) * (n + 3 * r * c) - 2 * c * (r - 1)
    a.units = [n, n - 1, n + 1, n - 3, r, r - 1, r + 1, c, c - 1, k, k - 1, k + 1, K, M, k * k + 1, k * k - 2 * k - 1, qplus, C3, r * c + 1]
    x = descent193
    Pbridge = bridge194
    PS, PG, PB = map(a.decode, Pbridge['actual_P_linear_three_source'])
    a.unit(PG[0])
    a.unit(PG[1])
    aa = a.mul(PS, a.inv(PG))
    bb = a.mul(PB, a.inv(PG))
    a.unit(aa[1])
    a.unit(bb[1])
    ph = [[a.O, a.Z, a.Z], [a.neg(aa), a.O, a.neg(bb)], [a.Z, a.Z, a.O]]
    oldmons = [tuple(t) for t in x['phase2_monomials']]
    newmons = [tuple((ids.count(j) for j in range(3))) for ids in itertools.combinations_with_replacement(range(3), 2)]
    mi = {mo: j for j, mo in enumerate(newmons)}
    phaseproducts = []
    for mo in oldmons:
        inds = [i for i, ee in enumerate(mo) for j in range(ee)]
        assert len(inds) == 2
        ii, jj = inds
        row = [a.Z for _ in newmons]
        for h0, h1 in itertools.product(range(3), repeat=2):
            at = tuple((int(t == h0) + int(t == h1) for t in range(3)))
            row[mi[at]] = a.add(row[mi[at]], a.mul(ph[ii][h0], ph[jj][h1]))
        phaseproducts.append(row)
    oldrows = [[a.decode(v) for v in row] for row in x['actual_original15Q_three_r_c_source']]
    records = []
    rows = []
    status = 'RUNNING'
    error = None
    current = None
    try:
        for idx, oldrow in enumerate(oldrows):
            current = idx
            vals = [a.total((a.mul(oldrow[j], phaseproducts[j][ell]) for j in range(6))) for ell in range(6)]
            D = a.o
            for num, den in vals:
                a.unit(den)
                D = a.pmul(D, den // D.gcd(den))
            pp = [a.pmul(num, D // den) for num, den in vals]
            g = a.z
            for P in pp:
                g = g.gcd(P)
            U = a.o
            for f in a.units:
                while g and (not g.is_constant()) and (not g % f):
                    g = g // f
                    U = a.pmul(U, f)
            scale = a.norm(D, U)
            a.unit(scale[0])
            a.unit(scale[1])
            new = [a.mul(v, scale) for v in vals]
            assert all((den == a.o for num, den in new))
            rows.append(new)
            records.append({'source_index': idx, 'actual_old_quadratic_coefficients': [a.encode(v) for v in oldrow], 'actual_new_quadratic_coefficients': [a.encode(v) for v in new], 'actual_workingunit_scale': a.encode(scale)})
            print('GLOBAL_P_UNIT_PHASE_QUADRIC', idx, [(v[0].degrees(), len(v[0].to_dict())) for v in new if v[0]], a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        status = 'ALL_FIFTEEN_GLOBAL_P_UNIT_PHASE_QUADRICS_NATIVE_PASS'
    except Exception as e:
        status = 'STOP_RESOURCE_OR_ALGORITHM_GATE'
        error = {'source_index': current, 'type': type(e).__name__, 'message': str(e)}
    finally:
        signal.alarm(0)
        out = {'status': status, 'error': error, 'scope': 'properALLA0allclosedafter208qplusglobalASunit. T=(PS*S+PG*G+PB*bhat)/PGASunitbecauseactualprincipalP=oldworkingunit*u3*bhat2*linearP,bhatASunit. G=T-aa*S-bb*bhat;invertiblehomogeneousphasechangeNOTarbitraryPparameterfixed. T,bhatbothASunits.', 'actual_P_linear_coefficients': [a.encode(v) for v in [PS, PG, PB]], 'actual_aa_PS_over_PG': a.encode(aa), 'actual_bb_PB_over_PG': a.encode(bb), 'actual_phase_transform': [[a.encode(v) for v in row] for row in ph], 'old_monomials': oldmons, 'new_phase_names': ['S', 'T_actual_P_over_PG', 'bhat'], 'new_monomials': newmons, 'actual_phase_quadratic_transform': [[a.encode(v) for v in row] for row in phaseproducts], 'working_unit_texts': list(map(str, a.units)), 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
        print('GLOBAL_P_UNIT_PHASE_FRAME_FINISH', status, error, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)

    return finish(out,a,st)

def positive_blowup(phase):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('n', 'r', 'c', 'k'))
    n, r, c, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 4
    x = phase
    assert x['status'] == 'ALL_FIFTEEN_GLOBAL_P_UNIT_PHASE_QUADRICS_NATIVE_PASS'
    a.units = [fmpq_mpoly(t, a.C) for t in x['working_unit_texts']]
    old = [[a.decode(v) for v in rec['actual_new_quadratic_coefficients']] for rec in x['records']]
    assert all((not row[3][0] for row in old))
    original = [[row[j] for j in [0, 2, 5, 1, 4]] for row in old]
    R = [r.copy() for r in original]
    W = [[a.O if i == j else a.Z for j in range(15)] for i in range(15)]
    piv = []
    rank = 0
    status = 'RUNNING'
    error = None
    records = []
    try:
        while rank < 5:
            choices = []
            for i in range(rank, 15):
                for j, v in enumerate(R[i]):
                    if j in piv or not v[0]:
                        continue
                    try:
                        a.unit(v[0])
                        a.unit(v[1])
                        choices.append((len(v[0].to_dict()) + len(v[1].to_dict()), j, i))
                    except AssertionError:
                        pass
            if not choices:
                break
            cost, j, i = min(choices)
            R[rank], R[i] = (R[i], R[rank])
            W[rank], W[i] = (W[i], W[rank])
            iv = a.inv(R[rank][j])
            R[rank] = [a.mul(v, iv) for v in R[rank]]
            W[rank] = [a.mul(v, iv) for v in W[rank]]
            for ii in range(15):
                if ii == rank:
                    continue
                factor = R[ii][j]
                R[ii] = [a.sub(v, a.mul(factor, w)) for v, w in zip(R[ii], R[rank])]
                W[ii] = [a.sub(v, a.mul(factor, w)) for v, w in zip(W[ii], W[rank])]
            rank += 1
            piv.append(j)
            print('GLOBAL_P_UNIT_BLOWUP_PIVOT', rank, j, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        for i, row in enumerate(R):
            for j, v in enumerate(row):
                assert a.total((a.mul(W[i][ii], original[ii][j]) for ii in range(15))) == v
            support = [j for j, v in enumerate(row) if v[0]]
            records.append({'row': i, 'support': support, 'actual_coefficients': [a.encode(v) for v in row], 'actual_positive_old15_weights': [a.encode(v) for v in W[i]]})
            print('GLOBAL_P_UNIT_BLOWUP_FINAL_ROW', i, support, [(v[0].degrees(), len(v[0].to_dict()), v[1].degrees()) for v in row if v[0]], flush=True)
        status = 'GLOBAL_P_UNIT_BLOWUP_UNIT_FRAME_ALL_COEFFICIENTS_NATIVE_PASS'
    except Exception as e:
        status = 'STOP_RESOURCE_OR_ALGORITHM_GATE'
        error = {'rank': rank, 'type': type(e).__name__, 'message': str(e)}
    finally:
        signal.alarm(0)
        out = {'status': status, 'error': error, 'rank': rank, 'pivots': piv, 'basis': ['B*z2', 'B*z', 'B', 'z', '1'], 'scope': 'T_actual_Punit=1projectivephasegauge,S=z*B,B=bhat/TASunit. OriginalQ/T2/B=B*quadratic(z)+linear(z);T2coeffidenticallyzero,bothT/Bunitsjustifiedby208andβcriterion. Nozunitassumption.', 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
        print('GLOBAL_P_UNIT_BLOWUP_FRAME_FINISH', status, error, rank, piv, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)

    return finish(out,a,st)

def L_zero_source(blowup,phase):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'c', 'k'))
    p, c, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    old = fmpq_mpoly_ctx.get(('n', 'r', 'c', 'k'))
    x = blowup
    phase = phase
    assert x['status'] == 'GLOBAL_P_UNIT_BLOWUP_UNIT_FRAME_ALL_COEFFICIENTS_NATIVE_PASS'
    Nim = a.norm(p - p * p - 1, p)
    Rim = a.norm(p, c)
    def image(P):
        if not P:
            return a.Z
        dn = int(P.degrees()[0])
        nco = []
        for ni in range(dn + 1):
            PP = old.from_dict({mo: v for mo, v in P.to_dict().items() if mo[0] == ni})
            if not PP:
                nco.append(a.Z)
                continue
            dr = int(PP.degrees()[1])
            co = [a.poly(a.C.from_dict({(0, mo[2], mo[3]): v for mo, v in PP.to_dict().items() if mo[1] == j})) for j in range(dr + 1)]
            v = co[-1]
            for j in range(dr - 1, -1, -1):
                v = a.add(a.mul(v, Rim), co[j])
            nco.append(v)
        v = nco[-1]
        for ni in range(dn - 1, -1, -1):
            v = a.add(a.mul(v, Nim), nco[ni])
        return v
    units = [p, c]
    unitrecords = []
    for text in phase['working_unit_texts']:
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
        unitrecords.append({'actual_old_unit_text': text, 'actual_L0_image': a.encode(v), 'actual_numerator_factors': [(str(f), int(e)) for f, e in ff]})
    a.units = units
    for rec in unitrecords:
        v = a.decode(rec['actual_L0_image'])
        a.unit(v[0])
        a.unit(v[1])
    nn, rr, cc, kk = old.gens()
    L = nn * rr * cc + rr * rr * cc * cc - rr * cc + 1
    assert image(L) == a.Z
    records = []
    status = 'RUNNING'
    error = None
    current = None
    gcd = None
    def fraction_image(encoded):
        assert not encoded['imag']
        num = old.from_dict({tuple(mo): fmpq(v) for mo, v in encoded['real']})
        den = old.from_dict({tuple(mo): fmpq(v) for mo, v in encoded['den']})
        vn = image(num)
        vd = image(den)
        a.unit(vd[0])
        a.unit(vd[1])
        v = a.mul(vn, a.inv(vd))
        a.unit(v[1])
        return v
    try:
        for rec in x['records'][3:]:
            current = rec['row']
            assert rec['support'] == [0, 2]
            SS = fraction_image(rec['actual_coefficients'][0])
            assert not SS[0]
            value = fraction_image(rec['actual_coefficients'][2])
            P = value[0]
            U = a.o
            for f in units:
                while P and (not P.is_constant()) and (not P % f):
                    P = P // f
                    U = a.pmul(U, f)
            assert a.pmul(P, U) == value[0]
            a.unit(U)
            gcd = P if gcd is None else gcd.gcd(P)
            try:
                a.unit(P)
                unit = True
            except AssertionError:
                unit = False
            records.append({'source_row': current, 'actual_SS_coefficient_L0_image': a.encode(SS), 'actual_constant_necessary_L0_image': a.encode(value), 'actual_removed_AS_unit_text': str(U), 'actual_parameter_necessary_text': str(P), 'is_AS_unit': unit})
            print('PROPER_L0_P_UNIT_PHASE_PARAMETER_SOURCE', current, P.degrees(), len(P.to_dict()), 'unit', unit, 'prefixgcd', gcd.degrees(), len(gcd.to_dict()), 'factors', [(str(f) if len(f.to_dict()) < 20 else str(f.degrees()) + '_' + str(len(f.to_dict())), int(e)) for f, e in P.factor()[1]], a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        status = 'ALL_PROPER_L_ZERO_P_UNIT_PHASE_PARAMETER_NECESSITIES_NATIVE_PASS'
    except Exception as e:
        status = 'STOP_RESOURCE_OR_ALGORITHM_GATE'
        error = {'source_row': current, 'type': type(e).__name__, 'message': str(e)}
    finally:
        signal.alarm(0)
        out = {'status': status, 'error': error, 'actual_n_image': a.encode(Nim), 'actual_r_image': a.encode(Rim), 'all_L_zero_and_phase_SS_coefficient_multiplybacks_exact': error is None, 'working_unit_texts': list(map(str, units)), 'actual_workingunit_images': unitrecords, 'records': records, 'actual_all_parameter_necessary_gcd_text': str(gcd) if gcd is not None else None, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
        print('PROPER_L0_P_UNIT_PHASE_SOURCE_FINISH', status, error, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)

    assert out['status']=='ALL_PROPER_L_ZERO_P_UNIT_PHASE_PARAMETER_NECESSITIES_NATIVE_PASS'
    z=a.neg(fraction_image(x['records'][0]['actual_coefficients'][2]))
    C1=fraction_image(x['records'][1]['actual_coefficients'][2]);C2=fraction_image(x['records'][2]['actual_coefficients'][2])
    assert not fraction_image(x['records'][1]['actual_coefficients'][0])[0]and not fraction_image(x['records'][2]['actual_coefficients'][0])[0]
    assert fraction_image(x['records'][0]['actual_coefficients'][1])==a.O and fraction_image(x['records'][1]['actual_coefficients'][3])==a.O and fraction_image(x['records'][2]['actual_coefficients'][4])==a.O
    N=a.sub(a.mul(z,C2),C1)
    def normalize(v):
     P=v[0];U=a.o
     for f in a.units:
      while P and not P.is_constant()and not P%f:P=P//f;U=a.pmul(U,f)
     assert a.pmul(P,U)==v[0];a.unit(U);a.unit(v[1]);return P,U
    P,PU=normalize(N);T,TU=normalize(C2)
    out['extra']={'actual_z_from_parameters':a.encode(z),'actual_C1':a.encode(C1),'actual_C2_AS_unit_from_1_plus_B_C2_zero':a.encode(C2),'actual_additional_parameter_necessary_fraction':a.encode(N),'actual_additional_parameter_necessity_text':str(P),'actual_additional_removed_AS_unit_text':str(PU),'actual_derived_P_unit_target_text':str(T),'actual_target_removed_AS_unit_text':str(TU)}

    return finish(out,a,st)

def c_cubic_module(Lsource):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'c', 'k'))
    p, c, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = Lsource
    extra = Lsource['extra']
    units = [fmpq_mpoly(t, a.C) for t in x['working_unit_texts']]
    X3 = k ** 3 + k * k + 2 * k + 1
    units.append(X3)
    a.units = units
    source = [fmpq_mpoly(r['actual_parameter_necessary_text'], a.C) for r in x['records']] + [fmpq_mpoly(extra['actual_additional_parameter_necessity_text'], a.C)]
    T = fmpq_mpoly(extra['actual_derived_P_unit_target_text'], a.C)
    ref = source[0]
    co = lambda P, j: a.C.from_dict({(mo[0], 0, mo[2]): v for mo, v in P.to_dict().items() if mo[1] == j})
    lc = co(ref, 3)
    assert lc.degrees()[1] == 0
    a.unit(lc)
    H = a.norm(ref, lc)
    records = []
    status = 'RUNNING'
    error = None
    current = None
    def add(P, owner, kind):
        v = a.poly(P)
        ops = []
        while v[0] and v[0].degrees()[1] >= 3:
            deg = int(v[0].degrees()[1])
            w = a.mul(a.norm(co(v[0], deg), v[1]), a.poly(c ** (deg - 3)))
            old = v
            v = a.sub(v, a.mul(w, H))
            assert a.add(v, a.mul(w, H)) == old
            ops.append({'actual_monic_c3_weight': a.encode(w), 'actual_new_fraction': a.encode(v)})
        a.unit(v[1])
        U = a.o
        old = v
        for f in units:
            while v[0] and (not v[0].is_constant()) and (not v[0] % f):
                v = a.norm(v[0] // f, v[1])
                U = a.pmul(U, f)
        assert a.mul(v, a.poly(U)) == old
        a.unit(U)
        assert v[0].degrees()[1] <= 2
        records.append({'owner': owner, 'kind': kind, 'actual_old_polynomial_text': str(P), 'operations': ops, 'actual_AS_unit_removed_text': str(U), 'actual_reduced_fraction': a.encode(v), 'actual_c_degree_two_coefficient_vector_texts': [str(co(v[0], j)) for j in range(3)]})
        print('PROPER_L0_C_CUBIC_VECTOR', owner, kind, v[0].degrees(), v[1].degrees(), len(v[0].to_dict()), a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        return v[0]
    try:
        for idx, P in enumerate(source):
            current = idx
            P = add(P, {'source_index': idx, 'c_power': 0}, 'ASnecessity')
            if idx in [2, 3, 4, 7, 12]:
                for power in [1, 2]:
                    P = add(a.pmul(P, c), {'source_index': idx, 'c_power': power, 'from_previous_reduced_necessary': True}, 'ASnecessity')
        add(T, {'actual_P_unit_target': True, 'c_power': 0}, 'ASunit_target')
        status = 'ALL_PROPER_L_ZERO_X3_UNIT_C_CUBIC_MODULE_NATIVE_PASS'
    except Exception as e:
        status = 'STOP_RESOURCE_OR_ALGORITHM_GATE'
        error = {'source_index': current, 'type': type(e).__name__, 'message': str(e)}
    finally:
        signal.alarm(0)
        out = {'status': status, 'error': error, 'actual_new_spectral_X3_text': str(X3), 'actual_monic_c3_necessary': a.encode(H), 'actual_c3_leading_unit_ON_X3_UNIT_text': str(lc), 'working_unit_texts': list(map(str, units)), 'records': records, 'scope': 'ONLYproperL0workingASandX3=k3+k2+2k+1nonzero. X3NOTclaimedglobalASunit;itsALL3closedrootsmustbehandledseparately. Truecactionsbeforeunitnormalization,physicalcunit/punit/allglobal208κgatesretained.', 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
        print('PROPER_L0_C_CUBIC_MODULE_FINISH', status, error, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
    assert out['status']=='ALL_PROPER_L_ZERO_X3_UNIT_C_CUBIC_MODULE_NATIVE_PASS'
    return finish(out,a,st)

def X3_input(Lsource):
    C=fmpq_mpoly_ctx.get(('p','c','k'));E=fmpq_mpoly_ctx.get(('h','p','s','k'))
    def embed(text):
        P=fmpq_mpoly(text,C)
        return str(E.from_dict({(0,*mo):v for mo,v in P.to_dict().items()}))
    source=[r['actual_parameter_necessary_text']for r in Lsource['records']]+[Lsource['extra']['actual_additional_parameter_necessity_text'],Lsource['extra']['actual_derived_P_unit_target_text']]
    return {'working_unit_texts':[embed(t)for t in Lsource['working_unit_texts']],'records':[{'source_index':i,'actual_scaled_source_text':embed(t)}for i,t in enumerate(source)]}
def X3_closed_source(field_input):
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
    q = k ** 3 + k * k + 2 * k + 1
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
        print('CLOSED_SPECTRAL_M_MODULE_SOURCE', 'X3', idx, normal.degrees(), len(normal.to_dict()), a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
    assert records[-1]['source_index'] == len(records) - 1
    out = {'status': 'ALL_CLOSED_SPECTRAL_TRUE_M_ACTION_MODULE_SOURCE_NATIVE_PASS', 'case': 'X3', 'actual_irreducible_spectral_minimal_polynomial_text': str(q), 'closed_field_degree': degree, 'actual_working_unit_images': list(map(str, unitimages)), 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
    print('CLOSED_SPECTRAL_MODULE_SOURCE_NATIVE_PASS', 'X3', a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)

    return finish(out,a,st)

def X3_positive(fresh,fixed,field_input):
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('h','p','s','k'));h,p,s,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4
    a.units=[fmpq_mpoly(t,a.C)for t in field_input['working_unit_texts']]
    D=p*s*(p-1)*(p+1)*(p*p+1)*(p*p-p+1)*(s-1)*(p-s)*(p+s)*(p*k-s*(k*k+k+1))*(2*p*p*k*k+2*p*s+(p-1)*(k*k+1));a.unit(D)
    q=k**3+k*k+2*k+1;assert fresh['actual_irreducible_spectral_minimal_polynomial_text']==str(q)
    T=a.bound(fmpq_mpoly(fresh['records'][-1]['actual_normalized_closed_field_source_text'],a.C));weights=fixed['weights'];assert len(weights)==len(fresh['records'])-1==13;total=a.z
    for rec,text in zip(fresh['records'][:-1],weights):
        P=a.bound(fmpq_mpoly(rec['actual_normalized_closed_field_source_text'],a.C));w=a.bound(fmpq_mpoly(text,a.C));assert not w or all(not mo[0]and mo[3]<3 for mo in w.to_dict());total=a.bound(total+a.pmul(P,w))
    difference=a.bound(total-a.pmul(D,T));Q,R=divmod(difference,q);assert not R and a.pmul(Q,q)==difference
    out={'all_full_char_zero_positive_actual_P_mod_X3_coefficients_exact':True,'actual_P_target_text':str(T),'actual_old_workingunit_multiplier_text':str(D),'actual_weights':weights,'actual_X3_quotient_text':str(Q),'scope':'ONLYproperL0ALL3closedX3rootsoriginalASempty. FullQQ[h,p,s,k]sumwiVi-D*T=X3Q;DoldASunit,TactualPderivedunit. X3ASunitONL0,notglobalA0.'}
    return finish(out,a,st)
def primitive_plane_minors(cubic):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'c', 'k'))
    p, c, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = cubic
    a.units = [fmpq_mpoly(t, a.C) for t in x['working_unit_texts']]
    rows = {}
    for r in x['records']:
        if r['kind'] == 'ASnecessity':
            rows[r['owner']['source_index'], r['owner']['c_power']] = [fmpq_mpoly(t, a.C) for t in r['actual_c_degree_two_coefficient_vector_texts']]
    keys = [(7, 0), (2, 0), (7, 1), (4, 0), (3, 0)]
    records = []
    dets = []
    status = 'RUNNING'
    error = None
    try:
        r0, r1 = (rows[keys[0]], rows[keys[1]])
        wedge = [a.bound(a.pmul(r0[i], r1[j]) - a.pmul(r0[j], r1[i])) for i, j in [(1, 2), (2, 0), (0, 1)]]
        original = wedge.copy()
        wedgeunit = a.o
        for f in a.units:
            while any(wedge) and all((not v % f for v in wedge)):
                wedge = [v // f for v in wedge]
                wedgeunit = a.pmul(wedgeunit, f)
        assert [a.pmul(v, wedgeunit) for v in wedge] == original
        a.unit(wedgeunit)
        print('PRIMITIVE_WEDGE', [(v.degrees(), len(v.to_dict())) for v in wedge], wedgeunit.degrees(), a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        for key in keys[2:]:
            value = a.z
            for w, v in zip(wedge, rows[key]):
                value = a.bound(value + a.pmul(w, v))
            raw = value
            U = a.o
            for f in a.units:
                while value and (not value.is_constant()) and (not value % f):
                    value = value // f
                    U = a.pmul(U, f)
            assert a.pmul(value, U) == raw
            a.unit(U)
            assert value and value.degrees()[1] == 0
            deg = int(max((sum(mo) for mo in value.to_dict())))
            rec = {'actual_source_owners': [keys[0], keys[1], key], 'actual_primitive_wedge_texts': list(map(str, wedge)), 'actual_wedge_workingunit_removed_text': str(wedgeunit), 'actual_scaled_determinant_text': str(raw), 'actual_AS_unit_removed_text': str(U), 'actual_primitive_parameter_necessity_text': str(value), 'total_degree': deg}
            records.append(rec)
            dets.append(value)
            print('L0_C3_PRIMITIVE_PLANE_MINOR', key, value.degrees(), len(value.to_dict()), 'total', deg, 'factors', [(f.degrees(), len(f.to_dict()), int(e)) for f, e in value.factor()[1]], 'native', a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
            if len(dets) > 1:
                g = dets[0].gcd(dets[-1])
                print('PAIR_GCD', g.degrees(), len(g.to_dict()), str(g) if len(g.to_dict()) < 50 else '', flush=True)
                rec['gcd_with_first_text'] = str(g)
        status = 'L0_C3_PRIMITIVE_PLANE_PARAMETER_MINORS_NATIVE_PASS'
    except Exception as e:
        status = 'STOP_RESOURCE_OR_ALGORITHM_GATE'
        error = {'type': type(e).__name__, 'message': str(e)}
    finally:
        signal.alarm(0)
        out = {'status': status, 'error': error, 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
        print('L0_C3_PRIMITIVE_MINOR_FINISH', status, error, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)

    assert out['status']=='L0_C3_PRIMITIVE_PLANE_PARAMETER_MINORS_NATIVE_PASS'
    H=2*p*p*k*k+2*p*p*k+(p-1)*(k*k+k+1);cof=[];frecs=[]
    for r in records[:2]:
     P=fmpq_mpoly(r['actual_primitive_parameter_necessity_text'],a.C);D=a.pmul(a.pmul(H,H),a.pmul(a.pmul(H,H),H));Q,R=divmod(P,D);assert not R and a.pmul(Q,D)==P;deg=int(max(sum(mo)for mo in Q.to_dict()));cof.append(Q);frecs.append({'actual_H2_power':5,'actual_cofactor_text':str(Q),'actual_total_degree':deg})
    assert cof[0].gcd(cof[1])==a.o;assert [r['actual_total_degree']for r in frecs]==[40,39]
    out.update(actual_H2_text=str(H),H2_unit_finite_cofactor_records=frecs,actual_two_cofactor_gcd_text='1',parameter_pair_bound=1560,normalized_AS_both_u_per_sign_bound_ON_H2_UNIT=9360)

    return finish(out,a,st)

def H2_p_source(Lsource):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'c', 'k'))
    p, c, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = Lsource
    extra = Lsource['extra']
    a.units = [fmpq_mpoly(t, a.C) for t in x['working_unit_texts']] + [k ** 3 + k * k + 2 * k + 1]
    H = 2 * p * p * k * k + 2 * p * p * k + (p - 1) * (k * k + k + 1)
    lc = 2 * k * (k + 1)
    a.unit(lc)
    monic = a.norm(H, lc)
    def co(P, j):
        return a.C.from_dict({(0, mo[1], mo[2]): v for mo, v in P.to_dict().items() if mo[0] == j})
    def reduce(v):
        ops = []
        old = v
        while v[0] and v[0].degrees()[0] >= 2:
            deg = int(v[0].degrees()[0])
            w = a.mul(a.norm(co(v[0], deg), v[1]), a.poly(p ** (deg - 2)))
            before = v
            v = a.sub(v, a.mul(w, monic))
            assert a.add(v, a.mul(w, monic)) == before
            ops.append(a.encode(w))
        a.unit(v[1])
        return (v, ops)
    units = list(a.units)
    unitrecords = []
    for f in list(a.units):
        image, ops = reduce(a.poly(f))
        assert image[0]
        sc, ff = image[0].factor()
        back = a.C.constant(sc)
        for u, e in ff:
            for j in range(e):
                back = a.pmul(back, u)
            u = u / u.leading_coefficient()
            if u not in units:
                units.append(u)
        assert back == image[0]
        unitrecords.append({'actual_old_unit_text': str(f), 'actual_H2_image': a.encode(image), 'operations': ops, 'actual_numerator_factorization': [(str(u), int(e)) for u, e in ff]})
    a.units = units
    polys = [fmpq_mpoly(r['actual_parameter_necessary_text'], a.C) for r in x['records']] + [fmpq_mpoly(extra['actual_additional_parameter_necessity_text'], a.C), fmpq_mpoly(extra['actual_derived_P_unit_target_text'], a.C)]
    records = []
    status = 'RUNNING'
    error = None
    try:
        for idx, P in enumerate(polys):
            v, ops = reduce(a.poly(P))
            old = v
            U = a.o
            for f in units:
                while v[0] and (not v[0].is_constant()) and (not v[0] % f):
                    v = a.norm(v[0] // f, v[1])
                    U = a.pmul(U, f)
            assert a.mul(v, a.poly(U)) == old
            a.unit(U)
            records.append({'source_index': idx, 'actual_old_text': str(P), 'operations': ops, 'actual_removed_AS_unit_text': str(U), 'actual_H2_reduced_fraction': a.encode(v)})
            print('L0_H2_P2_SOURCE', idx, v[0].degrees(), v[1].degrees(), len(v[0].to_dict()), 'factors', [(str(f) if len(f.to_dict()) < 20 else str(f.degrees()) + '_' + str(len(f.to_dict())), int(e)) for f, e in v[0].factor()[1]], 'native', a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        status = 'ALL_L0_H2_P_QUADRATIC_SOURCES_NATIVE_PASS'
    except Exception as e:
        status = 'STOP_RESOURCE_OR_ALGORITHM_GATE'
        error = {'type': type(e).__name__, 'message': str(e)}
    finally:
        signal.alarm(0)
        out = {'status': status, 'error': error, 'actual_H2_necessary_branch_text': str(H), 'actual_H2_p2_monic_relation': a.encode(monic), 'unit_records': unitrecords, 'working_unit_texts': list(map(str, units)), 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
        print('L0_H2_P_QUADRATIC_SOURCE_FINISH', status, error, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
    assert out['status']=='ALL_L0_H2_P_QUADRATIC_SOURCES_NATIVE_PASS'
    return finish(out,a,st)

def H2_p2_c3_module(Hsource):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'c', 'k'))
    p, c, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = Hsource
    A = k * k + k + 1
    B = 2 * k * (k + 1)
    a.units = [fmpq_mpoly(t, a.C) for t in x['working_unit_texts']] + [A]
    H = a.decode(x['actual_H2_p2_monic_relation'])
    Hraw = fmpq_mpoly(x['actual_H2_necessary_branch_text'], a.C)
    assert Hraw == a.bound(B * p * p + (p - 1) * A)
    def co(P, j, variable):
        return a.C.from_dict({tuple((0 if i == variable else v for i, v in enumerate(mo))): q for mo, q in P.to_dict().items() if mo[variable] == j})
    def rp(v):
        ops = []
        while v[0] and v[0].degrees()[0] >= 2:
            deg = int(v[0].degrees()[0])
            w = a.mul(a.norm(co(v[0], deg, 0), v[1]), a.poly(p ** (deg - 2)))
            before = v
            v = a.sub(v, a.mul(w, H))
            assert a.add(v, a.mul(w, H)) == before
            ops.append(a.encode(w))
        a.unit(v[1])
        return (v, ops)
    pinv = a.norm(-(B * (p + 1) + A), B)
    assert rp(a.mul(a.poly(p - 1), pinv))[0] == a.O
    F = a.decode(x['records'][0]['actual_H2_reduced_fraction'])
    LC = co(F[0], 3, 1)
    rest = LC // (p - 1)
    assert a.pmul(rest, p - 1) == LC
    a.unit(rest)
    monic, monicpops = rp(a.mul(a.poly(F[0]), a.mul(pinv, a.inv(a.poly(rest)))))
    assert a.norm(co(monic[0], 3, 1), monic[1]) == a.O
    records = []
    status = 'RUNNING'
    error = None
    def rc(v):
        ops = []
        while v[0] and v[0].degrees()[1] >= 3:
            deg = int(v[0].degrees()[1])
            w = a.mul(a.norm(co(v[0], deg, 1), v[1]), a.poly(c ** (deg - 3)))
            before = v
            v0 = a.sub(v, a.mul(w, monic))
            assert a.add(v0, a.mul(w, monic)) == before
            v, pops = rp(v0)
            ops.append({'actual_c3_weight': a.encode(w), 'actual_p2_weights': pops})
        return (v, ops)
    def add(v, idx, power):
        old = v
        v, pops = rp(v)
        v, cops = rc(v)
        v, pops2 = rp(v)
        U = a.o
        before = v
        for f in a.units:
            while v[0] and (not v[0].is_constant()) and (not v[0] % f):
                v = a.norm(v[0] // f, v[1])
                U = a.pmul(U, f)
        assert a.mul(v, a.poly(U)) == before
        a.unit(U)
        a.unit(v[1])
        assert v[0].degrees()[0] <= 1 and v[0].degrees()[1] <= 2
        records.append({'source_index': idx, 'p_power': power, 'kind': 'ASunit_target' if idx == 13 else 'ASnecessity', 'actual_starting_fraction': a.encode(old), 'actual_initial_p2_weights': pops, 'actual_c3_reductions': cops, 'actual_final_p2_weights': pops2, 'actual_workingunit_removed_text': str(U), 'actual_reduced_fraction': a.encode(v), 'actual_polynomial_text': str(v[0])})
        print('L0_H2_P2_C3_MODULE', idx, power, v[0].degrees(), v[1].degrees(), len(v[0].to_dict()), a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
        return v
    try:
        for idx in [2, 3, 4, 7, 12, 13]:
            old = a.decode(x['records'][idx]['actual_H2_reduced_fraction'])
            v = add(a.poly(old[0]), idx, 0)
            if idx != 13:
                add(a.mul(a.poly(p), a.poly(v[0])), idx, 1)
        status = 'ALL_L0_H2_P2_C3_FINITE_MODULE_NATIVE_PASS'
    except Exception as e:
        status = 'STOP_RESOURCE_OR_ALGORITHM_GATE'
        error = {'type': type(e).__name__, 'message': str(e)}
    finally:
        signal.alarm(0)
        out = {'status': status, 'error': error, 'actual_H2_relation_text': str(Hraw), 'actual_new_A_unit_ON_H2_text': str(A), 'actual_p_minus_one_inverse_mod_H2': a.encode(pinv), 'actual_reference_c3_leading_factor_text': str(LC), 'actual_reference_c3_leading_rest_unit_text': str(rest), 'actual_monic_c3_fraction': a.encode(monic), 'actual_monic_construction_p2_weights': monicpops, 'working_unit_texts': list(map(str, a.units)), 'records': records, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
        print('L0_H2_P2_C3_MODULE_FINISH', status, error, a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
    assert out['status']=='ALL_L0_H2_P2_C3_FINITE_MODULE_NATIVE_PASS'
    return finish(out,a,st)


def H2_two_row_P(fresh,owner):
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024 ** 3, 2 * 1024 ** 3))
    signal.alarm(120)
    st = time.monotonic()
    a = Arithmetic()
    a.C = fmpq_mpoly_ctx.get(('p', 'c', 'k'))
    p, c, k = a.C.gens()
    a.z = a.C.constant(0)
    a.o = a.C.constant(1)
    a.Z = (a.z, a.o)
    a.O = (a.o, a.o)
    a.maxdegrees = [0] * 3
    x = fresh
    a.units = [fmpq_mpoly(t, a.C) for t in x['working_unit_texts']]
    rows = {(r['source_index'], r['p_power']): fmpq_mpoly(r['actual_polynomial_text'], a.C) for r in x['records']}
    F = rows[owner, 0]
    G = rows[owner, 1]
    T = rows[13, 0]
    mons = list(itertools.product(range(2), range(3)))
    def co(P, mo):
        return a.C.from_dict({(0, 0, m[2]): v for m, v in P.to_dict().items() if m[:2] == mo})
    f = [co(F, m) for m in mons]
    g = [co(G, m) for m in mons]
    t = [co(T, m) for m in mons]
    choices = []
    for i, j in itertools.combinations(range(6), 2):
        D = a.bound(a.pmul(f[i], g[j]) - a.pmul(f[j], g[i]))
        if D:
            choices.append((int(D.degrees()[2]), len(D.to_dict()), i, j, D))
    assert choices
    _, _, i, j, D = min(choices, key=lambda r: r[:4])
    w1 = a.norm(a.bound(a.pmul(t[i], g[j]) - a.pmul(t[j], g[i])), D)
    w2 = a.norm(a.bound(a.pmul(f[i], t[j]) - a.pmul(f[j], t[i])), D)
    print('H2_TWO_ROW_WEIGHTS', i, j, [(v.degrees(), len(v.to_dict()), [(str(f), int(e)) for f, e in v.factor()[1]]) for w in [w1, w2] for v in w], a.products, a.maxdegrees, a.maxbits, time.monotonic() - st, flush=True)
    checks = []
    for ell in range(6):
        residual = a.sub(a.add(a.mul(w1, a.poly(f[ell])), a.mul(w2, a.poly(g[ell]))), a.poly(t[ell]))
        checks.append(not residual[0])
        print('H2_TWO_ROW_COMPONENT', mons[ell], checks[-1], residual[0].degrees(), flush=True)
    if all(checks):
        assert a.add(a.mul(w1, a.poly(F)), a.mul(w2, a.poly(G))) == a.poly(T)
        ann = a.pmul(w1[1], w2[1] // w1[1].gcd(w2[1]))
        W1 = a.pmul(w1[0], ann // w1[1])
        W2 = a.pmul(w2[0], ann // w2[1])
        assert a.bound(a.pmul(W1, F) + a.pmul(W2, G)) == a.pmul(ann, T)
        print('H2_ACTUAL_P_K_ANN', ann.degrees(), str(ann), ann.factor(), flush=True)
        out = {'status': 'H2_TWO_ROW_ACTUAL_P_POSITIVE_K_ANN_NATIVE_PASS', 'source_owners': [[owner, 0], [owner, 1]], 'actual_source_texts': list(map(str, [F, G])), 'actual_P_target_text': str(T), 'actual_rational_weights': list(map(a.encode, [w1, w2])), 'actual_annihilator_text': str(ann), 'actual_polynomial_weights': list(map(str, [W1, W2])), 'all_six_coefficients_and_full_polynomial_identity_exact': True, 'native_products': a.products, 'native_max_degrees': a.maxdegrees, 'native_max_coefficient_bits': a.maxbits, 'seconds': time.monotonic() - st}
    signal.alarm(0)
    assert all(checks)
    return finish(out,a,st)

def H2_all_closed_AS_exclusion(fresh):
    st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    first=H2_two_row_P(fresh,7);second=H2_two_row_P(fresh,2)
    a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('p','c','k'));a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3
    P=fmpq_mpoly(first['actual_annihilator_text'],a.C);Q=fmpq_mpoly(second['actual_annihilator_text'],a.C)
    def univariate(V):return fmpq_poly([V.to_dict().get((0,0,j),0)for j in range(int(V.degrees()[2])+1)])
    g,u,v=univariate(P).xgcd(univariate(Q));assert g==1
    U=a.C.from_dict({(0,0,j):c for j,c in enumerate(u.coeffs())});V=a.C.from_dict({(0,0,j):c for j,c in enumerate(v.coeffs())})
    assert a.bound(a.pmul(P,U)+a.pmul(Q,V))==a.o
    assert [int(P.degrees()[2]),int(Q.degrees()[2])]==[34,45]
    out={'status':'ALL_CLOSED_PROPER_L0_H2_ZERO_ORIGINAL_AS_EXCLUDED','actual_two_positive_actual_P_annihilators':[first,second],'actual_univariate_Bezout_weights':list(map(str,[U,V])),'all_full_char_zero_univariate_Bezout_coefficients_exact':True,'scope':'H2zeroONproperL0. EachpositivepolynomialidentityW1*F+W2*G=ann(k)*TwithactualASunitTforcesann(k)=0. Degree34and45annsgcd1andfullBezout=>ALLclosedκASempty. UnknownannNEVERassumedASunit/invertedinlogic. FractionsONLYformalQQ(k)weightconstruction,thenfullpolynomialclearing/nativeidentity.'}
    return finish(out,a,st)
