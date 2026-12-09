#!/usr/bin/env python3
"""Fresh thirty base cells,their thirty reflections,and disjointness census."""
import argparse,hashlib,json,math,signal,time
from flint import fmpz_poly,fmpz_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context,replay_field
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_E_kernel_weight_cross_exclusion.json.gz'


def reciprocal(g):
    a=list(reversed(list(map(int,g.coeffs()))));c=math.gcd(*a);c=c if a[-1]>0 else-c
    return fmpz_poly([v//c for v in a])


def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_E_kernel_weight_cross_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second thirty-cell kernel/weight replay')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);C=Context(scratch);records=[];polys=[];inputs=[]
    support=archive('certificates/first_I_global_AS_coefficient_support.json.gz');fs=support['finite_residual_factored_polynomial'];weights=[15,16,17,19,20,21,22,24,25,26]
    for root,row in enumerate([14,18,23]):
        name=f'research_inputs/first_I_E_post_cross_row{row}_'+('completed_discovery.json.gz'if row==23 else'discovery.json.gz');saved=archive(name);inputs.append(name)
        for p,d in saved['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
        binding=next(r for r in support['squarefree_AS_necessary_support']if r['polynomial']==fs[row]);assert 'actual_old_kernel_minor_'+str(root)in binding['origins']
        assert len(saved['records'])==10 and[s['pair']for s in saved['records']]==[[row,j]for j in weights]
        for r in saved['records']:
            column=r['pair'][1];binding=next(a for a in support['squarefree_AS_necessary_support']if a['polynomial']==fs[column]);assert any('weight_den_'in s for s in binding['origins'])
            elimination=build(row,column);assert elimination==r['elimination'];signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
            H,R=[fmpz_mpoly(s,PC)for s in elimination['equations']];linear=[];major=[]
            assert not r['small_fibres']and len(r['fields'])==1
            for a in elimination['factors']:
                g=fmpz_poly(a['field_polynomial'])
                if g.degree()==1:
                    gate=None
                    for text in C.S21:
                        p=fmpz_mpoly(text,PC)
                        if p.degrees()[1]>0:continue
                        h=fmpz_poly([int(p.to_dict().get((i,0),0))for i in range(int(p.degrees()[0])+1)])
                        if h.gcd(g).degree()>0:gate=text;break
                    assert gate,('uncovered actual linear fibre',row,column,a);linear.append({'polynomial':a['field_polynomial'],'actual_S21_unit':gate})
                else:major.append(g)
            assert len(major)==1;g=major[0];assert r['fields'][0]['field_polynomial']==list(map(int,g.coeffs()))
            q=replay_field(H,R,g,scratch/f'cell{row}_{column}',C,start+600);assert q==r['fields'][0]and q['status']=='ALL_EMBEDDINGS_INTRINSIC_CUBIC_NON_AS'
            out={'pair':[row,column],'elimination':elimination,'all_discarded_linear_fibres_are_actual_S21_units':linear,'actual_field_replay':q};records.append(out);polys.extend([g,reciprocal(g)])
            print('PASS_KERNEL_WEIGHT_CROSS_CELL',row,column,g.degree(),'seconds',time.monotonic()-start,flush=True)
    assert len(records)==30 and len(polys)==60 and sum(g.degree()for g in polys)==6248
    old=archive('certificates/first_I_E_kernel_grid.json.gz');weights_saved=archive('certificates/first_I_E_weight_self_exclusion.json.gz')
    prior=[fmpz_poly(r['field_polynomial'])for r in old['nine_ordered_cells']]+[fmpz_poly(a['field_polynomial'])for r in weights_saved['records']for a in r['regular_and_Pf_fields']]+[fmpz_poly([1,0,1])]
    assert len(prior)==21;all_polys=prior+polys;assert len(all_polys)==81
    for at,g in enumerate(all_polys):
        for h in all_polys[:at]:assert g.gcd(h).degree()==0,'cross-cell census overlap requires a separate tau comparison'
    assert sum(g.degree()for g in all_polys)==8414
    fresh=C.finish();pins=inputs+['certificates/first_I_E_kernel_grid.json.gz','certificates/first_I_E_weight_self_exclusion.json.gz','certificates/first_I_global_AS_coefficient_support.json.gz',
      'code/first_I_E_pair_intersection.py','code/first_I_E_regular_field.py','code/first_I_E_post_cross_batch.py','code/first_I_E_post_cross_row23_tail.py']
    result={'status':'ALL_SIXTY_KERNEL_WEIGHT_CROSS_E_CELLS_ALL6248_DISTINCT_PAIRS_NON_AS','thirty_original_cell_replays':records,
      'fresh_original_source_and_G6_identities':fresh,'reflection_uses_accepted_actual_generator_transport':True,
      'sixty_distinct_irreducible_k_polynomials':[list(map(int,g.coeffs()))for g in polys],
      'all81_field_polynomials_pairwise_coprime':True,'new_distinct_excluded_E_pairs':6248,'combined_distinct_excluded_E_pairs':8414,
      'remaining_possible_E_coefficient_pairs_upper_bound':84208-8414,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
      'proof_logic':['All thirty actual kernel/weight equation pairs have a fresh complete resultant. Every linear k fibre divides an actual tau-independent S21 unit,including k2,so none is silently dropped. Each remaining irreducible field has unique tau from actual integer cofactors and both original equations.',
        'The original A0/source gates and the three local intrinsic cubic9/9/16 minors are nonzero in each field. Accepted positive original identities and common-point/line upper bounds exclude all candidates. Original coordinates,fixedG6 and all projective ratios are retained.',
        'Actual generator reflection supplies the thirty opposite ordered cells. The sixty new irreducible k polynomials and twenty-one prior ones have all3240 pairwise gcds constant. The8414 distinct E points are AS-excluded,leaving at most75794 possible selected-chart AS coefficient pairs.'],
      'limits':['Other E cells,other charts,AS sufficiency,isomorphisms and fullAS4 remain open. No old7906 census addition or global sharp quartic bound is claimed.']}
    signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'kernel/weight cross fixed replay mismatch'
