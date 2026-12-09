#!/usr/bin/env python3
"""All45 weight pairs,full169 post-factor cells,and residual support bound."""
import argparse,hashlib,itertools,json,signal,time
from flint import fmpz_poly,fmpz_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context,replay_field
from first_I_E_C95_regular_field import replay_field_C95
from first_I_E_weight_self_regular import small_fibre
from verify_first_I_E_kernel_weight_cross_exclusion import reciprocal
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

INPUT='research_inputs/first_I_E_weight_cross_discovery.json.gz'
CERT='certificates/first_I_E_weight_cross_exclusion.json.gz'


def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_E_weight_cross_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second45-weight-cell replay')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);saved=archive(INPUT)
    for p,d in saved['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
    C=Context(scratch);records=[];polys=[];weight_indices=[15,16,17,19,20,21,22,24,25,26]
    assert [r['pair']for r in saved['records']]==[list(p)for p in itertools.combinations(weight_indices,2)]
    for record in saved['records']:
        left,right=record['pair'];elimination=build(left,right);assert elimination==record['elimination'];signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
        H,R=[fmpz_mpoly(s,PC)for s in elimination['equations']];out={'pair':[left,right],'elimination':elimination,'actual_fields':[],'small_fibres':[],'S21_linear_fibres':[]}
        for a in elimination['factors']:
            g=fmpz_poly(a['field_polynomial'])
            if g.degree()==1:
                gate=None
                for text in C.S21:
                    p=fmpz_mpoly(text,PC)
                    if p.degrees()[1]>0:continue
                    h=fmpz_poly([int(p.to_dict().get((i,0),0))for i in range(int(p.degrees()[0])+1)])
                    if h.gcd(g).degree()>0:gate=text;break
                assert gate;out['S21_linear_fibres'].append({'polynomial':a['field_polynomial'],'actual_S21_unit':gate})
            elif g.degree()<=2:
                q=small_fibre(H,R,g);assert q in record['small_fibres']and q['status']=='EXACT_EMPTY_FINITE_TAU_FIBRE'and q['monic_common_tau_polynomial']==[['1']];out['small_fibres'].append(q)
            else:
                r=next(r for r in record['fields']if r['field_polynomial']==a['field_polynomial'])
                if r['status']=='ALL_EMBEDDINGS_INTRINSIC_CUBIC_NON_AS':
                    q=replay_field(H,R,g,scratch/f'cell{left}_{right}_field{g.degree()}',C,start+600);expected='ALL_EMBEDDINGS_INTRINSIC_CUBIC_NON_AS'
                else:
                    assert left==20 and right in[21,22,24,25,26]and r['status']=='ALL_EMBEDDINGS_SECOND_ROOT_PF_AND_OTHER_CUBIC_NON_AS'
                    q=replay_field_C95(H,R,g,scratch/f'cell{left}_{right}_field{g.degree()}_Pf',C,start+600);expected='ALL_EMBEDDINGS_SECOND_ROOT_PF_AND_OTHER_CUBIC_NON_AS'
                assert q==r and q['status']==expected;out['actual_fields'].append(q);polys.extend([g,reciprocal(g)])
        assert len(out['actual_fields'])==1 and len(out['small_fibres'])==len(record['small_fibres']);records.append(out)
        print('PASS_WEIGHT_CROSS_CELL',left,right,out['actual_fields'][0]['degree'],'seconds',time.monotonic()-start,flush=True)
    assert len(records)==45 and len(polys)==90 and sum(g.degree()for g in polys)==12244
    grid=archive('certificates/first_I_E_kernel_grid.json.gz');selfs=archive('certificates/first_I_E_weight_self_exclusion.json.gz');cross=archive('certificates/first_I_E_kernel_weight_cross_exclusion.json.gz')
    prior=[fmpz_poly(r['field_polynomial'])for r in grid['nine_ordered_cells']]+[fmpz_poly(a['field_polynomial'])for r in selfs['records']for a in r['regular_and_Pf_fields']]+[fmpz_poly([1,0,1])]+[fmpz_poly(g)for g in cross['sixty_distinct_irreducible_k_polynomials']]
    assert len(prior)==81;all_polys=prior+polys;assert len(all_polys)==171
    for at,g in enumerate(all_polys):
        for h in all_polys[:at]:assert g.gcd(h).degree()==0,'post-grid census overlap requires separate tau comparison'
    assert sum(g.degree()for g in all_polys)==20658
    support=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=support['finite_residual_factored_polynomial'];post=list(range(14,27));critical=list(range(14))+[27]
    assert sorted(weight_indices+[14,18,23])==post
    deg={s:list(map(int,fmpz_mpoly(s,PC).degrees()))for s in fs};bidegree=lambda ids:[sum(deg[fs[i]][j]for i in ids)for j in range(2)]
    assert bidegree(post)==[172,86]and bidegree(critical)==[105,66]
    refs={r['polynomial']:r['reciprocal_primitive_factor']for r in support['primitive_reciprocal_factors']};assert not set(fs)&{refs[s]for s in fs}
    for s in fs:assert list(map(int,fmpz_mpoly(refs[s],PC).degrees()))==deg[s]
    bound_CC=2*105*66;bound_CW=105*86+66*172;bound=bound_CC+2*bound_CW;assert bound==54624
    fresh=C.finish();pins=[INPUT,'certificates/first_I_E_kernel_grid.json.gz','certificates/first_I_E_weight_self_exclusion.json.gz','certificates/first_I_E_kernel_weight_cross_exclusion.json.gz',
      'certificates/first_I_global_AS_coefficient_support.json.gz','code/first_I_E_regular_field.py','code/first_I_E_C95_regular_field.py','code/first_I_second_root_pf_point.py','code/first_I_E_weight_self_regular.py','code/first_I_E_weight_cross_batch.py','code/verify_first_I_E_kernel_weight_cross_exclusion.py']
    result={'status':'ALL169_POST_FACTOR_E_CELLS_ALL20658_DISTINCT_PAIRS_NON_AS_AND_CRITICAL_SUPPORT_BOUND54624',
      'fortyfive_fresh_original_cell_replays':records,'fresh_original_source_and_G6_identities':fresh,'ninety_new_irreducible_k_polynomials':[list(map(int,g.coeffs()))for g in polys],
      'all171_k_polynomials_pairwise_coprime':True,'new_distinct_excluded_pairs':12244,'complete_post_grid_distinct_excluded_pairs':20658,
      'post_factor_indices':post,'post_product_bidegree':[172,86],'critical_factor_indices':critical,'critical_product_bidegree':[105,66],
      'remaining_necessary_support':'V(C,rhoC) union V(C,rhoW) union V(W,rhoC),intersectS21;W is the product of the13 post factors,C the other15 factors',
      'component_Bezout_bounds':{'CC':bound_CC,'C_rhoW':bound_CW,'W_rhoC':bound_CW},'remaining_possible_AS_coefficient_pair_bound':bound,
      'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
      'proof_logic':['Every remaining45 unordered weight cell has a fresh complete resultant and exact integer cofactor/original-equation/A0 replay. Forty cases use all three intrinsic cubic bounds;five recorded C95 cases use first/third cubic bounds and second-root positive necessary points with actual nonzero original Pfaffians. The sole extra degree2 factor has original tau-gcd1,so its finite fibre is empty.',
        'Actual generator reflection supplies90 ordered weight-cross cells. Combined with9 kernel cells,10 weight self cells and60 kernel/weight cells,this covers all13x13 post-factor cells. The171 minimal k polynomials have all14535 pairwise gcds constant;their20658 E coefficient pairs are all AS-excluded.',
        'Partition the28 factors as C(15 factors,bidegree105/66) times W(13 factors,bidegree172/86). Since V(W,rhoW) is entirely AS-excluded,the necessary E support lies on CC,C-rhoW or W-rhoC. There is no common factor in any pair. Bihomogeneous Bezout bounds these by13860,20382,20382,so at most54624 coefficient pairs remain. This component bound is stronger than merely subtracting20658 points from84208.'],
      'limits':['Mixed critical/post cells and critical/critical cells,other charts,AS sufficiency,isomorphisms and fullAS4 remain open. The bound counts coefficient pairs only.','The original genericPA0 positive proof and universal kernel upper bounds remain explicit accepted dependencies;no full new audit of the huge genericPf residual is claimed.']}
    signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'weight cross/post-grid fixed replay mismatch'
