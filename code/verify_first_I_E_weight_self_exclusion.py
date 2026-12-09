#!/usr/bin/env python3
"""Fresh ten-cell replay:regular1420,C95/Pf48,and merged-root fibre2.

All native determinant gates remain unchanged. No native Groebner lift is
called;the small-fibre unit is multiplied using the actual original inputs.
"""
import argparse,hashlib,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context,replay_field
from first_I_E_C95_regular_field import replay_field_C95
from first_I_E_weight_self_regular import small_fibre
from first_I_E_minus2_collision import compute as collision
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

INPUT='research_inputs/first_I_E_weight_self_regular_discovery.json.gz'
CERT='certificates/first_I_E_weight_self_exclusion.json.gz'


def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_E_weight_self_exclusion_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second ten weight-self-cell replay')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);saved=archive(INPUT)
    for p,d in saved['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
    C=Context(scratch);records=[];polys=[];small_actual=0;regular_count=0;pf_count=0
    support=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=support['finite_residual_factored_polynomial']
    assert [r['index']for r in saved['records']]==[15,16,17,19,20,21,22,24,25,26]
    for record in saved['records']:
        index=record['index'];binding=next(r for r in support['squarefree_AS_necessary_support']if r['polynomial']==fs[index]);assert any('weight_den_'in s for s in binding['origins'])
        elimination=build(index,index);assert elimination==record['elimination'];signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
        H,R=[fmpz_mpoly(s,PC)for s in elimination['equations']];out={'index':index,'elimination':elimination,'regular_and_Pf_fields':[],'small_fibres':[]}
        for r in record['small_fibres']:
            g=fmpz_poly(r['field_polynomial']);q=small_fibre(H,R,g);assert q==r
            if q['status']=='ACTUAL_TAU_FIBRE_REQUIRES_SEPARATE_EXCLUSION':
                assert index==17 and list(map(int,g.coeffs()))==[1,0,1]and q['monic_common_tau_polynomial']==[['2'],['1']];small_actual+=2;polys.append(g)
            else:assert q['status']=='EXACT_EMPTY_FINITE_TAU_FIBRE'and q['monic_common_tau_polynomial']==[['1']]
            out['small_fibres'].append(q)
        for r in record['regular_fields']:
            g=fmpz_poly(r['field_polynomial']);folder=scratch/f'cell{index}_field{g.degree()}'
            if r['status']=='ALL_EMBEDDINGS_INTRINSIC_CUBIC_NON_AS':
                q=replay_field(H,R,g,folder,C,start+600);assert q==r,'fresh regular coefficient-field replay';regular_count+=g.degree()
            else:
                assert index==20 and g.degree()in[20,28]and r['status']=='UNRESOLVED_FINITE_WITNESS_SEARCH'
                q=replay_field_C95(H,R,g,folder,C,start+600);assert q['status']=='ALL_EMBEDDINGS_SECOND_ROOT_PF_AND_OTHER_CUBIC_NON_AS';pf_count+=g.degree()
            out['regular_and_Pf_fields'].append(q);polys.append(g)
            print('PASS_WEIGHT_SELF_ALL_EMBEDDINGS',index,g.degree(),q['status'],'seconds',time.monotonic()-start,flush=True)
        records.append(out)
    assert regular_count==1420 and pf_count==48 and small_actual==2 and len(polys)==12
    fresh=C.finish();small=collision();assert small==archive('certificates/first_I_E_minus2_collision.json.gz')
    old=archive('certificates/first_I_E_kernel_grid.json.gz');all_polys=polys+[fmpz_poly(r['field_polynomial'])for r in old['nine_ordered_cells']]
    assert len(all_polys)==21
    for at,g in enumerate(all_polys):
        for h in all_polys[:at]:assert g.gcd(h).degree()==0
    assert sum(g.degree()for g in polys)==1470 and sum(g.degree()for g in all_polys)==2166
    pins=[INPUT,'research_inputs/first_I_E_minus2_collision_discovery.json.gz','certificates/first_I_E_minus2_collision.json.gz','certificates/first_I_E_kernel_grid.json.gz',
      'certificates/first_I_global_AS_coefficient_support.json.gz','code/first_I_E_regular_field.py','code/first_I_E_C95_regular_field.py','code/first_I_E_weight_self_regular.py',
      'code/first_I_E_minus2_collision.py','code/first_I_number_field_affine_marker_flags.py','code/first_I_second_root_pf_point.py','code/first_I_number_field_source_pf.py']
    result={'status':'ALL_TEN_WEIGHT_SELF_E_CELLS_ALL1470_DISTINCT_PAIRS_NON_AS','records':records,'fresh_original_identities':fresh,
      'small_merged_root_fibre':small,'ordinary_cubic_pairs':1420,'necessary_point_Pf_pairs':48,'small_collision_pairs':2,'distinct_pairs_this_result':1470,
      'disjoint_from_kernel_grid_by_all_polynomial_gcds':True,'combined_distinct_excluded_E_pairs':2166,
      'remaining_possible_E_coefficient_pairs_upper_bound':84208-2166,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
      'proof_logic':['Each of the ten factors is bound to an actual old quartic-weight denominator. Every original resultant is fully factored,with both highest tau coefficients checked at every major field. Exact integer Sylvester cofactors and both original cleared equations recover all major fibres.',
        'Nine ordinary fields1420 pairs use actual original A0 gates and local intrinsic cubic9/9/16. Two fields20/28 use the first/third cubic bounds and a second-kernel positive necessary point with an actual nonzero original Pfaffian.',
        'Every extra degree2 resultant factor is evaluated in the exact original tau-polynomial gcd. Three gcds are1(empty finite fibre). The other is tau+2 over k2+1;its merged first/third ratio kernel has a positive actual Q/P/Pf unit identity and the other roots are excluded by exact affine flags.',
        'The twelve new irreducible k polynomials and the nine accepted kernel-grid polynomials are pairwise coprime. Their2166 coefficient pairs are distinct and lie in E. Subtracting these proved excluded points from the84208 Bezout bound leaves at most82042 possible selected-chart AS coefficient pairs.'],
      'limits':['Other E cells,other charts,AS sufficiency,isomorphisms and fullAS4 remain open. This is a bound on coefficient pairs,not on algebras or isomorphism classes.','No change to the older39-field7906 census is claimed. The bivariate sharp quartic bound is still unproved.']}
    signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'weight-self-cell fixed replay mismatch'
