#!/usr/bin/env python3
"""Compose13 separately replayed row proofs and the explicit critical support.

This command checks certificate/source bindings and the complete390-cell
cover. Fresh determinant replays are the13 separately registered row commands.
"""
import argparse,hashlib,json,time
from flint import fmpz_mpoly
from first_I_reflected_regular_points import ROOT,archive
from exact_parameter_fraction import PC
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_E_all_mixed_support.json.gz'


def compute():
    start=time.monotonic();support_name='certificates/first_I_global_AS_coefficient_support.json.gz';support=archive(support_name);fs=support['finite_residual_factored_polynomial'];post=list(range(14,27));critical=list(range(14))+[27]
    post_name='certificates/first_I_E_weight_cross_exclusion.json.gz';closed=archive(post_name);assert closed['post_factor_indices']==post and closed['critical_factor_indices']==critical
    cells=set();rows=[];kinds={};small=[];pins=[support_name,post_name,'code/verify_first_I_E_mixed_critical_row.py','certificates/first_I_E_22_27_linear_subresultant.json.gz','certificates/first_I_E_B3_critical2_small_field.json.gz']
    for row in post:
        name=f'certificates/first_I_E_mixed_row{row}.json.gz';r=archive(name);pins.append(name)
        assert r['status']=='ALL_FIFTEEN_MIXED_ROW_CELLS_AND_THEIR_FIFTEEN_REFLECTIONS_NON_AS'and r['all_actual_fibres_covered']and r['post_factor_index']==row and r['post_factor']==fs[row]
        assert r['critical_factor_indices']==critical
        for p,d in r['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
        pairs=[tuple(a['pair'])for a in r['fifteen_fresh_original_cell_replays']];assert pairs==[(row,j)for j in critical]
        local={}
        for a in r['fifteen_fresh_original_cell_replays']:
            pair=tuple(a['pair']);cells.add(pair);cells.add(tuple(reversed(pair)))
            for q in a['major_fields']:
                local[q['status']]=local.get(q['status'],0)+1;kinds[q['status']]=kinds.get(q['status'],0)+1
            for q in a['small_fibres']:
                if q['status']=='EXACT_EMPTY_FINITE_TAU_FIBRE':assert q['monic_common_tau_polynomial']==[['1']]
                else:
                    assert q['accepted_exact_small_field_proof']in r['accepted_exact_small_field_proofs'];small.append({'pair':list(pair),'field_polynomial':q['field_polynomial'],'tau_gcd':q['monic_common_tau_polynomial'],'certificate':q['accepted_exact_small_field_proof']})
        rows.append({'post_index':row,'major_field_proof_counts':local,'accepted_small_field_proofs':r['accepted_exact_small_field_proofs'],'certificate':name})
    expected={(i,j)for i in post for j in critical}|{(j,i)for i in post for j in critical};assert cells==expected and len(cells)==390
    assert sum(kinds.values())==195 and len(small)==2
    factors=[fs[i]for i in critical];refmap={r['polynomial']:r['reciprocal_primitive_factor']for r in support['primitive_reciprocal_factors']};rho=[refmap[s]for s in factors]
    assert not set(factors)&set(rho)
    d=[sum(int(fmpz_mpoly(s,PC).degrees()[j])for s in factors)for j in range(2)];dr=[sum(int(fmpz_mpoly(s,PC).degrees()[j])for s in rho)for j in range(2)];assert d==dr==[105,66]
    result={'status':'ALL390_MIXED_CELLS_NON_AS_AND_EXPLICIT_CRITICAL_ONLY_SUPPORT_BOUND13860','thirteen_row_proofs':rows,'all390_ordered_cells':sorted(map(list,cells)),
      'major_field_proof_counts':kinds,'all_actual_small_fibres':small,'post_product_nonzero_for_any_remaining_AS_pair':True,
      'remaining_critical_factor_indices':critical,'critical_product_factored':factors,'critical_reflected_product_factored':rho,'critical_product_bidegree':d,
      'remaining_support':'V(C,rhoC) intersect S21 intersect D(W*rhoW)','remaining_AS_coefficient_pair_upper_bound':2*d[0]*d[1],
      'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
      'verification_scope':'This composition checks all source/certificate pins and exact cell coverage/degrees. The13 separately registered validators replay every original resultant,integer cofactor,original equation,A0 gate,kernel minor or originalPf point.',
      'proof_logic':['The13 complete post rows,with15 critical columns each,and their actual generator reflections cover390 ordered mixed cells. Every major field is covered by its exact source proof;the two actual quadratic fibres have explicit positive affine flag proofs.',
        'The accepted169-cell theorem excludes V(W,rhoW). The new mixed proofs exclude V(C,rhoW)and V(W,rhoC). Thus every remaining AS pair in E must have both W and rhoW nonzero and C=rhoC=0.',
        'The explicit15-factor products C,rhoC are coprime and have bidegrees105/66 each. Bihomogeneous Bezout bounds their finite intersection by2*105*66=13860.'],
      'limits':['The critical/critical finite set is still not classified. Other charts,AS sufficiency,isomorphisms and fullAS4 remain open.','No count of algebras or isomorphism classes follows from the finite coefficient-pair bound.']}
    assert result['remaining_AS_coefficient_pair_upper_bound']==13860;(ROOT/'work/first_I_E_all_mixed_support_report.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result['status'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'all-mixed support fixed composition mismatch'
