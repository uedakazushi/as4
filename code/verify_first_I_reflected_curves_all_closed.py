#!/usr/bin/env python3
"""Exhaustive gates for the two reflected curves, with accepted closed lemmas.

Fresh original source, coordinate determinants, positive pencil identities,
third kernel minor/weight poles, scalar inventory and C4 determinant. Old
closed AS lemmas are bound to their exact supports; they are dependencies,
not a claim that every historical numerical computation was rerun here.
"""
import argparse, hashlib, json, math, signal, subprocess, sys, time
from flint import fmpq_mpoly_ctx, fmpq_mpoly, fmpz_mpoly
from first_I_reflected_regular_points import ROOT, archive, prepare, coordinate_identities
from first_I_three_roots_unit_frames import inputs
from first_I_uniform_cubic_rank import Units, generate
from first_I_quadratic_minor_probe import determinant
from first_I_A0_scalar_factors import compute as scalar_inventory
from replay_first_I_single_flag_exceptions import replay
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

CERT = 'certificates/first_I_reflected_curves_all_closed.json.gz'
QC = fmpq_mpoly_ctx.get(('k', 'tau'))


def integer(q):
    D = math.lcm(*(int(c.denominator) for c in q.coeffs())) if q else 1
    return PC.from_dict({e: int(c*D) for e, c in q.to_dict().items()})


def reflected(p):
    d = int(p.degrees()[0])
    return PC.from_dict({(d-a, b): c for (a, b), c in p.to_dict().items()})


def compute():
    start = time.monotonic()
    scratch = ROOT/'work/first_I_reflected_curves_all_closed_verify'
    scratch.mkdir(parents=True, exist_ok=True)
    def expired(a, b):
        raise TimeoutError('600-second all-closed gluing stage')
    signal.signal(signal.SIGALRM, expired)
    signal.alarm(600)
    factors, gates, U = inputs(scratch)
    Stexts = generate(scratch/'S21')['S21_factors']
    S = Units(Stexts)
    assert all(S.test(reflected(fmpz_mpoly(s, PC))) is not None for s in Stexts)
    spec = prepare(scratch/'raw')
    raw = scratch/'raw/work'
    model = json.loads((raw/'5889_double_surface_conditional_model.json').read_text())
    source = json.loads((raw/'5894_double_surface_conditional_source_report.json').read_text())
    rows = json.loads((raw/'5900_conditional_parameter_module.json').read_text())['targets']
    geom = archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    eight = archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    literal = archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    fresh = replay(scratch/'positive_rows')
    fresh.pop('seconds')
    assert fresh == archive('certificates/first_I_reflected_curve_exclusion.json')['fresh_single_flag_identities']
    coord = coordinate_identities(model, rows, eight, geom, [])
    actual = (model['parameter_contents'] + source['extra_parameter_contents'] +
              [model['embedding_common_denominator'], geom['coordinate_D'], '12*k*(k-1)'] +
              [r['normalizer'] for r in coord['fresh_raw_normalizers']] +
              coord['A1_A2_images_only_m0_m1_coefficients'] +
              fresh['generic_structure']['cleared_relation_normalizers'])
    actual_units = []
    for s in actual:
        v = U.test(integer(fmpq_mpoly(s, QC)))
        assert v is not None, ('uncovered actual normalization', s)
        actual_units.append({'polynomial': s, 'unit_test': v})

    # Row-wise rational integer clears are nonzero constants in char0.
    dets = []
    for name, texts, variables, selected in [
        ('adapted8', geom['original_eight_images'], ('m0','m1')+tuple('s'+str(i) for i in range(6)), list(range(8))),
        ('A0_hyperplane', eight['images'], tuple('u'+str(i) for i in range(8)), list(range(1,9)))]:
        ctx = fmpq_mpoly_ctx.get(variables+('k','tau'))
        M, clears = [], []
        for text in texts:
            q = fmpq_mpoly(text, ctx)
            assert all(sum(e[:8]) == 1 for e in q.to_dict())
            D = math.lcm(*(int(c.denominator) for c in q.coeffs()))
            clears.append(D)
            M.append([PC.from_dict({e[-2:]:int(c*D) for e,c in q.to_dict().items()
                                   if e[:8] == tuple(int(i==j) for i in range(8))}) for j in range(8)])
        d = determinant([M[i] for i in selected])
        v = U.test(d)
        assert v is not None, ('coordinate map not proved invertible', name)
        dets.append({'map':name,'selected_rows':selected,'row_constant_clears':clears,
                     'determinant':str(d),'unit_test':v})

    supports = archive('research_inputs/first_I_remaining_curve_supports.json.gz')['records']
    assert [(r['role'],r['root_index']) for r in supports] == [
        ('kernel_frame',0),('kernel_frame',1),('kernel_frame',2),
        ('third_root_weight',2),('third_root_weight',2),('third_root_weight',2)]
    B3 = supports[2]['polynomial']
    V = Units(list(map(str,U.atoms))+[B3])
    rec = literal['records'][2]
    ctx = fmpq_mpoly_ctx.get(('v0','v1','v2','v3','k','tau'))
    images = [fmpq_mpoly(s,ctx) for s in rec['kernel_images']]
    N = [[QC.from_dict({e[-2:]:c for e,c in q.to_dict().items()
                      if e[:4] == tuple(int(i==j) for i in range(4))}) for j in range(4)] for q in images]
    # This actual minor was selected in discovery; recompute its full polynomial.
    def det(A):
        if len(A)==1:
            return A[0][0]
        return sum(((-1)**j*A[0][j]*det([r[:j]+r[j+1:] for r in A[1:]])
                    for j in range(len(A))), QC.constant(0))
    third_minor = det([N[i] for i in [3,4,5,6]])
    third_unit = V.test(integer(third_minor))
    assert third_unit is not None
    old = fresh['records'][2]
    texts = ([old['raw_P_normalizer'],old['raw_m1_normalizer']] +
             [r['parameter_content'] for r in old['used_quadric_contents']] +
             [r['d'] for r in rec['degree4_coefficients']])
    poles = set()
    for text in texts:
        p = integer(fmpq_mpoly(text,QC))
        assert p
        residue = U.strip(p)[1]
        _, ff = residue.factor()
        poles.update(str(f) for f,e in ff if e)
    assert poles == {r['polynomial'] for r in supports[3:]}, 'uncovered third-root pole'

    # Match every boundary to the exact polynomial support of a written lemma.
    inv = scalar_inventory(scratch/'scalar_inventory')
    assert inv == archive('research_inputs/first_I_A0_scalar_factors.json')
    T = [fmpz_mpoly(r['polynomial'],PC) for r in inv['factors']]
    k,t = PC.gens()
    F = [fmpz_mpoly(s,PC) for s in archive('certificates/first_I_A0_source_diagnostic.json')
         ['Pf_witness_denominator_after_S21']['factor_polynomials'][1:]]
    assert T[17:] == F
    def uni(coeffs):
        return sum((int(c)*k**i for i,c in enumerate(coeffs)),PC.constant(0))
    def associates_off_S21(a,b):
        a,b = S.strip(a)[1],S.strip(b)[1]
        assert a*b.leading_coefficient() == b*a.leading_coefficient(), 'boundary support mismatch'
    bindings=[]
    def bind(label, target, actual, path, reflection=False):
        original=actual
        if reflection:
            actual=reflected(actual)
        associates_off_S21(target,actual)
        bindings.append({'label':label,'target':str(target),'input_support':str(original),
                         'input':path,'reflect_input_k':reflection})
    assert T[0]==t-24 and T[16]==k*k+k+1
    for i,r in enumerate(inv['factors']):
        if r['S21_unit']:
            assert S.test(T[i]) is not None
    for r in archive('research_inputs/first_I_linear_scalar_pole_intersections.json'):
        i={'Q2':3,'L8':9,'L2':10}[r['pole']]
        bind(r['pole']+str(r['original_curve']),T[i],
             uni(r['reflected_tau_denominator'])*t-uni(r['reflected_tau_numerator']),
             'research_inputs/first_I_linear_scalar_pole_intersections.json')
    for r in archive('research_inputs/first_I_quadratic_scalar_pole_norms.json'):
        i={'C1':11,'C2':12}[r['pole']]
        bind(r['pole']+str(r['original_curve']),T[i],uni(r['a'])*t*t+uni(r['b'])*t+uni(r['c']),
             'research_inputs/first_I_quadratic_scalar_pole_norms.json')
    for name,i in [('G7',13),('G18',14),('G24',8)]:
        path='research_inputs/first_I_'+name+'_scalar_pole_intersections.json'
        bind(name,T[i],fmpz_mpoly(archive(path)['pole'],PC),path)
    af=[integer(a) for a,b in factors]
    deltas=[integer(a*d-b*c) for i,(a,b) in enumerate(factors) for c,d in factors[:i]]
    for r in archive('research_inputs/first_I_projective_infinity_intersections.json')['records']:
        i={'f2_infinity':1,'f3_infinity':2}[r['projective_root']]
        bind(r['projective_root']+str(r['curve']),af[i],uni(r['tau_denominator'])*t-uni(r['tau_numerator']),
             'research_inputs/first_I_projective_infinity_intersections.json',True)
    for r in archive('research_inputs/first_I_collision_intersections.json'):
        i={'collision12':0,'collision13':1}[r['collision']]
        bind(r['collision']+str(r['curve']),deltas[i],uni(r['tau_denominator'])*t-uni(r['tau_numerator']),
             'research_inputs/first_I_collision_intersections.json',True)
    for r in archive('research_inputs/first_I_collision23_intersections.json'):
        bind('collision23'+str(r['curve']),deltas[2],uni(r['a'])*t*t+uni(r['b'])*t+uni(r['c']),
             'research_inputs/first_I_collision23_intersections.json',True)
    assert S.test(af[0]) is not None
    D4 = fmpz_mpoly(archive('research_inputs/first_I_D4_intersections.json')['D4'],PC)
    associates_off_S21(D4,fmpz_mpoly(gates[-1],PC))
    for r in archive('research_inputs/first_I_pencil_gate_points_discovery.json')['records']:
        if r['label'] in ['H4','H6']:
            assert r['H'] in gates
    # Fresh4x4 integer Bareiss factorization, preserving its existing bounds.
    c4_path='work/first_I_curve_glue_C4_'+str(time.time_ns())
    subprocess.run([sys.executable,'-c',
        'from first_I_quartic_frame_determinant import run;run('+repr(c4_path)+')'],
        cwd=ROOT/'code',check=True,timeout=max(1,600-(time.monotonic()-start)))
    c4=json.loads((ROOT/c4_path/'factorization_complete.json').read_text())
    assert c4==archive('research_inputs/first_I_quartic_frame_determinant.json')
    H=[r for r in c4['residual_factorization']['factors']
       if S.test(fmpz_mpoly(r['polynomial'],PC)) is None]
    assert len(H)==1 and H[0]['degrees']==[27,17] and H[0]['exponent']==1
    # Exact dependencies, retained with their separate replay commands.
    deps=[
        'certificates/first_I_reflected_curve_exclusion.json',
        'certificates/first_I_Q2_reflected_uniform_rank.json.gz',
        'certificates/first_I_Q3_reflected_uniform_rank.json.gz',
        'certificates/first_I_pencil_exception_support.json.gz',
        'certificates/first_I_three_root_projective_uniform_ranks.json.gz',
        'certificates/first_I_two_root_closed_identity_atlas.json.gz',
        'certificates/first_I_second_root_common_fields.json.gz',
        'certificates/first_I_remaining_support_fields.json.gz',
        'certificates/first_I_projective_closed_points.json',
        'certificates/first_I_collision12_closed_points.json',
        'certificates/first_I_collision13_closed_points.json',
        'certificates/first_I_collision23_closed_points.json',
        'certificates/first_I_regular_quartic_frame.json',
        'certificates/first_I_G18_regular_quartic_frame.json',
        'certificates/first_I_G24_regular_cubic_frame.json',
        'certificates/first_I_C4_closed_exclusion.json',
        'certificates/first_I_H6_closed_exclusion.json',
        'certificates/first_I_H4_closed_exclusion.json',
        'certificates/first_I_D4_closed_exclusion.json.gz']
    # Certificate paths are checked, not used as a substitute for proofs.
    statuses={p:archive(p)['status'] for p in deps}
    paths=deps+['research_inputs/first_I_A0_scalar_factors.json',
                'research_inputs/first_I_quartic_frame_determinant.json',
                'research_inputs/first_I_remaining_curve_supports.json.gz']
    paths+=sorted({r['input'] for r in bindings})
    paths+=['code/first_I_three_roots_unit_frames.py','code/replay_first_I_single_flag_exceptions.py',
            'code/first_I_quartic_frame_determinant.py','code/first_I_A0_scalar_factors.py']
    report={'status':'BOTH_F15_F38_CURVES_ALL_S21_CLOSED_CANDIDATES_NON_AS',
        'fresh_original_source_sha256':spec['fresh_source_sha256'],
        'all_actual_normalizations':actual_units,'fresh_coordinate_determinants':dets,
        'fresh_coordinate_and_G6_identities':coord,
        'fresh_positive_pencil_and_all65_rows':fresh,
        'third_actual_kernel_minor':{'rows':[3,4,5,6],'minor':str(third_minor),'unit_test':third_unit},
        'all_third_identity_poles':sorted(poles),'exact_boundary_bindings':bindings,
        'S21_preserved_by_reflection':True,'scalar_inventory_all173_fresh':True,
        'fresh_C4_residual':H[0],'accepted_dependency_statuses':statuses,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
        'proof_logic':[
          'Every zero gate outside S21 maps to an accepted all-closed AS exclusion:19 scalar factors,C4 H27,ratio infinity/collisions,D4,H4,H6.',
          'On the complement,all original source and coordinate normalizations are actual units;uniform Q2/Q3 and the original positive identities force A0.',
          'The primitive pencil quotient has no additional projective roots. Rank6 forces both markers zero;otherwise one of the three known finite roots occurs.',
          'The firsttwo roots are excluded by the identity atlas,its348 common-pole fields and the new frame fields. The third root has an actual spanning minor off B3 and a positive quartic identity off exactly W1/W2/W3. All six remaining supports are excluded by the2823-field theorem.',
          'Thus every candidate has both markers zero,which is exactly the fixedG6 kernel and is already AS-excluded. Reflection is an actual original-generator isomorphism and preserves S21;the unreflected F curves follow as well.'],
        'limits':['Only the selected first-form double-root rank2/P-unit/S21 chart is covered.','Other scalar and semisimple strata and full AS4 classification remain open.','Accepted closed lemmas are dependencies;this command does not rerun every historical numerical certificate.']}
    signal.alarm(0)
    assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'seconds',time.monotonic()-start,flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args()
    result=compute()
    if args.generate:
        write_new_archive(ROOT/CERT,result)
    else:
        assert result==archive(CERT),'all-closed curve gluing replay mismatch'
