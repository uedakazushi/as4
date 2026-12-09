#!/usr/bin/env python3
"""Generic AS exclusion on F15/F38 by verified reflection regularity.

Combines accepted original generic A0 identities and the accepted all-closed
fixed-G6 exclusion with fresh exact coordinate/pencil/kernel/65-row checks.
Nonzero modular gates prove specialization regularity along rational
irreducible curves; they are not rank upper or AS tests on finite samples.
"""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

from flint import fmpz_mpoly_ctx, fmpz_mpoly, fmpq_mpoly_ctx, fmpq_mpoly
from first_I_reflected_regular_points import ROOT, archive, run, Point, pencil_gates
from replay_first_I_single_flag_exceptions import replay

CERTIFICATE=ROOT/'certificates/first_I_reflected_curve_exclusion.json'


def compute(scratch):
    started=time.monotonic()
    regular=run(scratch/'regularity');regular.pop('seconds')
    identities=replay(scratch/'exception_identities');identities.pop('seconds')
    pc=fmpz_mpoly_ctx.get(('k','tau'))
    curves=archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][1:3]
    curve_reports=[]
    for s,point_record in zip(curves,regular['records']):
        f=fmpz_mpoly(s,pc);content,factors=f.factor();factors=list(factors)
        assert int(content)==1 and len(factors)==1 and factors[0][1]==1 and factors[0][0]==f
        k,tau=point_record['original_point'];assert int(f(k,tau))%1009==0
        d=int(f.degrees()[0]);reflected=pc.from_dict({(d-a,b):c for (a,b),c in f.to_dict().items()})
        q,t=point_record['reflected_point'];assert int(reflected(q,t))%1009==0
        curve_reports.append({'bidegree':list(map(int,f.degrees())),'primitive_QQ_irreducible':True,
                              'polynomial':s,'reflected_polynomial':str(reflected),
                              'original_point':[k,tau],'reflected_point':[q,t]})
    # Primitive coefficient polynomials ensure the known linear factors
    # divide the integral maximal minors after every parameter base change.
    qc=fmpq_mpoly_ctx.get(('k','tau'));k,t=qc.gens()
    fs=[(k+1,-qc.constant(1)),(k**3-k*k*t+3*k*k-k*t-k-3,-k*k+3*k*t+1),
        (k*((k+1)*t-8*k-4),8*k-2)]
    assert all(a.gcd(b).degrees()==(0,0) for a,b in fs)
    transport_folder=scratch/'reflection';transport_folder.mkdir(parents=True,exist_ok=True)
    (transport_folder/'work').mkdir(exist_ok=True)
    for name in ('code','research_inputs'):
        path=transport_folder/name
        if not path.exists():path.symlink_to(ROOT/name,target_is_directory=True)
    transport_source=ROOT/'research/experiments/checkpoint_6683/6680_original_reflection_full_transport.py'
    with (transport_folder/'positive.out').open('w') as out:
        subprocess.run([sys.executable,str(transport_source)],cwd=transport_folder,stdout=out,
                       stderr=subprocess.STDOUT,check=True,timeout=120)
    transport=json.loads((transport_folder/'work/6680_original_reflection_full_transport.json').read_text())
    transport.pop('seconds')
    assert transport['rank6_and_selected_Punit_preserved_all_closed_coefficients']
    assert transport['all192_original_generator_frame_transport_components_equal']
    marker="assert transport==C,'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED'"
    source=transport_source.read_text();assert source.count(marker)==1
    negative=transport_folder/'work/negative_original_C.py'
    negative.write_text(source.replace(marker,'transport[6][7]+=one\n'+marker))
    negative_result=subprocess.run([sys.executable,str(negative)],cwd=transport_folder,
                                   capture_output=True,text=True,timeout=120)
    assert negative_result.returncode!=0 and 'GLOBAL_ORIGINAL_REFLECTION_C_CONGRUENCE_FAILED' in negative_result.stderr
    # An actual changed pencil entry must not retain the finite regularity
    # certificate for the specified three root factors.
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    exceptions=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    bad=copy.deepcopy(geom);bad['matrix_E6x8'][0][7]='('+bad['matrix_E6x8'][0][7]+')+1'
    try:pencil_gates(Point(299,981),eight,bad,exceptions)
    except AssertionError:pass
    else:raise AssertionError('changed actual pencil entry was accepted')
    # A denominator actually vanishing on the reflected curve is forbidden.
    try:Point(299,981).nonzero(curve_reports[0]['reflected_polynomial'],'negative_curve_pole')
    except AssertionError:pass
    else:raise AssertionError('curve-supported denominator accepted')
    inputs=['certificates/first_I_A0_source_diagnostic.json',
            'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json',
            'research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz',
            'research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz',
            'research/experiments/checkpoint_5972/5967_eight_ratio_kernel_and_binary_gcd.json.gz',
            'research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz',
            'research/experiments/checkpoint_5950/5906_conditional_six_free_model.json.gz',
            'research/experiments/checkpoint_6683/6680_original_reflection_full_transport.py',
            'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_GENERIC_ORIGINAL_EXCLUSION.tex',
            'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_CLOSED_FLAT_SIX_EXCLUSION.tex',
            'code/first_I_double_cubic_generic_exclusion.py','code/exact_parameter_fraction.py']
    spec=archive(inputs[1]);inputs.extend(r['archive'] for r in spec['archive_sources'])
    inputs.extend(['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json',
                   'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'])
    pins={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in sorted(set(inputs))}
    report={'status':'GENERIC_F15_F38_ORIGINAL_CANDIDATES_NON_AS_VIA_REFLECTION',
            'curve_data':curve_reports,'regularity':regular,'fresh_single_flag_identities':identities,
            'fresh_global_reflection':transport,'primitive_ratio_factors':True,
            'negative_controls':{'actual_original_C_plus_one':'REJECTED','actual_pencil_plus_one':'REJECTED',
                                 'curve_supported_denominator':'REJECTED','all_three_actual_targets_plus_one':'REJECTED'},
            'pinned_inputs':pins,
            'accepted_written_dependencies':['Original generic A0 positive identities and G41 membership proof, with every actual division checked regular on the reflected curves.',
                                             'All-closed fixed-G6 AS exclusion on k*tau*(k^2-1)*(tau-4)!=0.'],
            'scope':'All labelled roots and both Nakayama signs at geometric generic points of both curves; all closed coefficients outside finite curve subsets.',
            'limits':['Does not assert original unreflected A0 necessity on either curve.',
                      'Finite exceptional closed subsets are not yet enumerated or excluded.',
                      'Other semisimple AS coverage and full AS4 classification remain open.',
                      'Existing dependency independent-audit statuses remain unchanged.']}
    (scratch/'verification_report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS_GENERIC_F15_F38_AS_EXCLUSION_BY_REFLECTION',time.monotonic()-started,flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_reflected_curve_exclusion_verify')
    ap.add_argument('--write-certificate',action='store_true')
    args=ap.parse_args();result=compute(args.scratch.resolve())
    if args.write_certificate:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert json.loads(CERTIFICATE.read_text())==result,'certificate mismatch'
