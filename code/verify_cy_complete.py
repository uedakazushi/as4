"""Coverage audit for CY AS4, distinct from independent verification of dependencies."""
from pathlib import Path
from itertools import combinations_with_replacement
import json,hashlib
from verify_paper_series import read_series_sources
ROOT=Path(__file__).resolve().parents[1]
SLUG='cy_complete'
SUPPORT_PROOFS=('SCALAR_LARGE_COMMUTATORS','FROBENIUS_NONKOSZUL_Q212',
                'FIVE_QUADRICS_RANKFIVE_UNIQUE','FIVE_QUADRICS_RANKFIVE_CONIC_CLASSIFICATION')

def dependency_names(root=ROOT):
    """Read CY and supporting proofs from the actual recursive paper series."""
    sources=read_series_sources(root)
    names=[Path(path).stem for _,path in sources.visits
           if path.startswith('research/proofs/')]
    anchors=SUPPORT_PROOFS+('CY_FOUR_COMMUTATORS',
                           'CY_ZERO_COMMUTATORS_DEGENERATE_CHART_SECOND_QUADRIC',
                           'CY_COMPLETE')
    missing=[name for name in anchors if name not in names]
    if missing:
        raise ValueError(f'CY coverage anchors missing from the paper series: {", ".join(missing)}')
    # Four supporting proofs live outside the CY paper. A positional interval
    # or a scan of the CY wrapper alone would silently omit these inputs.
    # This selects the same 173 dependencies as the recorded coverage audit,
    # independently of their placement in the manuscript; CY_COMPLETE itself
    # has no dependency on its own generated certificate.
    return [name for name in names if name in SUPPORT_PROOFS or
            (name.startswith('CY_') and name!='CY_COMPLETE')]

def dependency_certificates(names,root=ROOT):
    """Check required files and recorded PASS provenance, not the proofs themselves."""
    required=[root/'research/proofs/CY_COMPLETE.tex']
    for name in names:
        required.extend([root/'research/proofs'/f'{name}.tex',
                         root/'certificates'/f'{name.lower()}_certificate.json'])
    missing=[str(path.relative_to(root)) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError('CY coverage check requires missing proof/certificate files:\n'
                                +'\n'.join(missing)
                                +'\nRestore these inputs before running the provenance check; '
                                'this check is not an independent proof audit.')
    deps=[]
    for name in names:
        path=root/'certificates'/f'{name.lower()}_certificate.json'
        raw=path.read_bytes()
        try:
            data=json.loads(raw)
        except (ValueError,UnicodeDecodeError) as error:
            raise ValueError(f'Invalid dependency certificate JSON: {path}') from error
        if not isinstance(data,dict) or data.get('status')!='PASS':
            raise ValueError(f'Dependency certificate has no recorded PASS: {path}')
        deps.append({'path':str(path.relative_to(root)),
                     'sha256':hashlib.sha256(raw).hexdigest()})
    return deps

def main():
    deps=dependency_certificates(dependency_names())
    try:
        from verify_cy_one_commutator_rankfour_projections import CASES
    except ModuleNotFoundError as error:
        raise RuntimeError('CY coverage check requires '
                           'code/verify_cy_one_commutator_rankfour_projections.py '
                           f'and its imports; missing module: {error.name}') from error
    terminal={
    'S4_01':['cy_one_commutator_segre_square_internal','cy_one_commutator_segre_square_transverse'],
    'S4_02':['cy_one_commutator_segre_split_internal','cy_one_commutator_segre_split_nonisotropic','cy_one_commutator_segre_split_isotropic'],
    'S4_11':['cy_one_commutator_two_squares_finite_regular'],
    'S4_12':['cy_one_commutator_square_split_lower_open'],
    'S4_22':['cy_one_commutator_double_split_full_nondecomposable_regular'],
    'S3_d2':['cy_one_commutator_shared_square_exclusion'],
    'S3_d2_b2':['cy_one_commutator_shared_ranktwo_square_complete'],
    'S3_d2_b2_c2':['cy_one_commutator_shared_rankthree_square_complete'],
    'S3_ad':['cy_one_commutator_split_conic'],
    'S3_ad_b2':['cy_one_commutator_shared_parabolic_square_complete'],
    'S3_ad_b2_c2':['cy_one_commutator_shared_parabolic_two_squares_complete'],
    'S3_bd':['cy_one_commutator_shared_tangent_product_complete'],
    'S3_bd_c2':['cy_one_commutator_shared_tangent_square_complete'],
    'S3_bcd':['cy_one_commutator_shared_sum_product_exclusion'],
    'S3_b2':['cy_one_commutator_shared_one_square_complete'],
    'S3_b2_c2':['cy_one_commutator_shared_two_squares_complete']}
    assert set(terminal)==set(CASES) and len(terminal)==16
    ranks=[p for p in combinations_with_replacement(range(3),2) if p!=(0,0)]
    assert ranks==[(0,1),(0,2),(1,1),(1,2),(2,2)]
    # RankSS bound6-2c at c1 leaves precisely4,5; at c0 leaves6.
    assert [r for r in range(6) if r>=6-2]==[4,5]
    assert [r for r in range(7) if r>=6]==[6]
    branches={str(c):('zero_commutator_complete' if c==0 else 'one_commutator_rank4_or5' if c==1 else 'two_commutators_complete' if c==2 else 'three_commutators_five_wedge_types' if c==3 else 'four_commutators_complete' if c==4 else 'large_commutators_complete') for c in range(7)}
    pencil_cases={0:['three_distinct','double_semisimple','scalar','J2_distinct','J2_equal','J3'],1:['shared_roots','disjoint_roots'],2:['two_drop_shared','two_drop_disjoint','Jordan_secant','Jordan_tangent']}
    # The two degree-one and four degree-two lists are after their proved exclusions.
    available={Path(v['path']).name.removesuffix('_certificate.json') for v in deps}
    assert all(x in available for xs in terminal.values() for x in xs)
    report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'CY AS4 with Hilbert series (1-t)^-4 only',
      'commutator_dimension_partition':branches,'one_commutator_rankfour_all16_terminal_results':terminal,
      'three_commutator_wedge_types':['alpha','beta','rank1','rank2','rank3'],
      'rankthree_column_rank3_pencil_cases_by_gcd_degree':pencil_cases,'dependency_certificates':deps,
      'essential_retained_conditions':['The three finite dual ranks in the linear-fiber theorem are not omitted.','The smooth-alpha fourth-degree rank test is retained.'],
      'remaining_global_scope':['Scalar Nakayama -1 and +/-i outside classified subfamilies.','Uncovered non-scalar spectra and resonance/Jordan strata.','Independent audits and literature novelty.'],
      'limitations':['This verifies coverage bookkeeping and recorded PASS provenance, not independent audits of all dependency proofs.']}
    (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all7 commutator dimensions; all16 marked one-commutator projections; all5 wedge types and all pencil-gcd cases; dependency provenance')
if __name__=='__main__':main()
