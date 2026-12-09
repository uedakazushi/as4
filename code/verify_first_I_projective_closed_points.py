#!/usr/bin/env python3
"""All closed AS exclusion at the f2/f3-infinity intersections with F15/F38.

The135 coefficient pairs are four exact number-field embeddings. Prime
witnesses establish nonzero elements in each irreducible characteristic-zero
number field; the source/kernel/positive identities are checked in char0.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time

from flint import fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly
from sympy import isprime
from first_I_reflected_regular_points import ROOT,archive,Point,coordinate_identities,pencil_gates
from first_I_projective_infinity_points import run
from replay_first_I_single_flag_exceptions import replay

CERTIFICATE=ROOT/'certificates/first_I_projective_closed_points.json'


def compute(scratch,expected=None):
    start=time.monotonic()
    fields=run(scratch/'fields',expected['finite_fields']['records'] if expected else None)
    fields.pop('seconds');assert fields['all_have_regular_witness'] and fields['total_closed_coefficient_pairs']==135
    identities=replay(scratch/'char0_identities');identities.pop('seconds')
    model=json.loads((scratch/'fields/source/work/5889_double_surface_conditional_model.json').read_text())
    rows=json.loads((scratch/'fields/source/work/5900_conditional_parameter_module.json').read_text())['targets']
    eight=archive('research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz')
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    exceptions=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    points=[];polynomials=[];checks=[]
    z=fmpz_poly([0,1]);one=fmpz_poly([1])
    stored=archive('research_inputs/first_I_projective_infinity_intersections.json')['records']
    for r in fields['records']:
        previous=next(v for v in stored if v['projective_root']==r['projective_root'] and v['curve']==r['curve'])
        for key in ('tau_numerator','tau_denominator','raw_polynomial','remaining_polynomial'):assert r[key]==previous[key]
        g=fmpz_poly(r['factor']['polynomial']);c,fs=g.factor();fs=list(fs)
        assert int(c)==1 and len(fs)==1 and fs[0]==(g,1)
        assert g.gcd(g.derivative()).degree()==0
        assert all(g.gcd(h).degree()==0 for h in polynomials);polynomials.append(g)
        raw=fmpz_poly(r['raw_polynomial']);assert not raw%g
        A=fmpz_poly(r['tau_numerator']);B=fmpz_poly(r['tau_denominator']);assert g.gcd(B).degree()==0
        if r['root_index']==1:
            alpha=(one+2*z-3*z*z)*B-z*A
            damaged=(one+2*z-3*z*z)*B-z*(A+1)
        else:
            alpha=(one+z)*A-(8+4*z)*B
            damaged=(one+z)*(A+1)-(8+4*z)*B
        assert not alpha and damaged and damaged%g
        witness=r['regularity_witness'];assert isprime(witness['prime'])
        assert int(g(witness['original_point'][0]))%witness['prime']==0
        point=Point(*witness['reflected_point'],witness['prime']);points.append(point)
        for case in identities['records']:
            for q in case['used_quadric_contents']:
                point.nonzero(q['parameter_content'],'primitive_exception_Q_content')
        try:pencil_gates(point,eight,geom,exceptions,projective=False)
        except AssertionError:pass
        else:raise AssertionError('an affine-only chart accepted the intended infinite root')
        checks.append({'projective_root':r['projective_root'],'curve':r['curve'],'number_field_degree':g.degree(),
                       'primitive_irreducible_squarefree':True,'tau_denominator_unit':True,
                       'exact_infinity_equation':True,'affine_only_negative':'REJECTED',
                       'changed_tau_numerator_negative':'REJECTED','all_primitive_Q_contents_are_units':True})
    coordinates=coordinate_identities(model,rows,eight,geom,points)
    # The new projective step uses both actual markers as polynomial
    # multiples of normalized_m1; no inverse of either multiplier is used.
    for case,multiples in zip(exceptions['records'],fields['marker_multiples']):
        n=case['kernel_dimension'];wc=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(n))+('k','tau'))
        pc=fmpq_mpoly_ctx.get(('k','tau'));M=fmpq_mpoly(case['normalized_m1'],wc)
        assert M
        for j,key in enumerate(('m0_multiplier','m1_multiplier')):
            q=fmpq_mpoly(multiples[key],pc)
            embedded=wc.from_dict({(0,)*n+e:c for e,c in q.to_dict().items()})
            actual=fmpq_mpoly(case['kernel_images'][j],wc)
            assert actual==embedded*M and actual!=(embedded+1)*M
    pin_paths=['certificates/first_I_reflected_curve_exclusion.json',
               'research_inputs/first_I_projective_infinity_intersections.json',
               'research/experiments/checkpoint_5972/5954_one_flag_eight_Q_model.json.gz',
               'research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz',
               'research/experiments/checkpoint_5972/5967_eight_ratio_kernel_and_binary_gcd.json.gz',
               'research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz',
               'research/experiments/checkpoint_5950/5906_conditional_six_free_model.json.gz']
    pins={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in pin_paths}
    report={'status':'ALL_CLOSED_F15_F38_PROJECTIVE_INFINITY_INTERSECTIONS_NON_AS',
            'finite_fields':fields,'number_field_checks':checks,'fresh_char0_identities':identities,
            'fresh_original_coordinates_and_fixed_G6':coordinates,'pinned_inputs':pins,
            'all_135_distinct_coefficient_pairs_non_AS':True,
            'all_labelled_roots_and_both_Nakayama_signs':True,'marker_multiplier_plus_one_negative':'REJECTED',
            'proof_dependency':'Original A0 specialization and global generator reflection as in the accepted reflected-curve theorem; all-closed fixed-G6 exclusion.',
            'limits':['135 counts coefficient pairs, not graded isomorphism classes.',
                      'Other finite closed residual conditions on F15/F38 remain unresolved.',
                      'No global Q2/Q3 rank or full AS4 classification is asserted.']}
    (scratch/'verification_report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS_ALL135_CLOSED_PROJECTIVE_INFINITY_POINTS_NON_AS',time.monotonic()-start,flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_projective_closed_points_verify')
    ap.add_argument('--write-certificate',action='store_true');args=ap.parse_args()
    old=None if args.write_certificate else json.loads(CERTIFICATE.read_text())
    result=compute(args.scratch.resolve(),old)
    if args.write_certificate:CERTIFICATE.write_text(json.dumps(result,indent=2)+'\n')
    else:assert result==old,'closed-point certificate mismatch'
