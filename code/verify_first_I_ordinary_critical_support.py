#!/usr/bin/env python3
"""UNADOPTED WIP: rows9/10 are collision curves;this8-row composition is not ready.
Composition only:8 separately replayed rows cover all160 ordered cells.
No claim to reexecute those8 native determinant drivers inside this command.
"""
import argparse,hashlib,json,time
from flint import fmpz_mpoly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_ordinary_critical_support.json.gz'


def compute():
    start=time.monotonic();ordinary=list(range(3,11));allcols=list(range(14));genuine=[0,1,2,11,12,13];covered=set();rows=[];pins=['certificates/first_I_C4_all_critical_cross_all_closed.json.gz','certificates/first_I_global_AS_coefficient_support.json.gz','certificates/first_I_critical_Q2_reflected_L8_all_closed.json.gz','code/verify_first_I_ordinary_critical_row.py','code/verify_first_I_ordinary_projective_critical_row.py']
    kinds={}
    for i in ordinary:
        path=(f'certificates/first_I_ordinary_critical_row{i}.json.gz'if i<7 else f'certificates/first_I_ordinary_projective_critical_row{i}.json.gz');row=archive(path);pins.append(path)
        assert row['status']=='ALL14_ORDINARY_CRITICAL_ROW_CELLS_AND_ACTUAL_REFLECTION_NON_AS'and row['row']==i and row['critical_columns']==allcols and row['all_original_tau_fibres_covered']
        for p,digest in row['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==digest
        assert [r['pair']for r in row['records']]==[[i,j]for j in allcols]
        fields=small=0
        for rec in row['records']:
            pair=tuple(rec['pair']);covered.add(pair);covered.add(pair[::-1])
            for field in rec['fields']:
                assert field['status']=='ALL_EMBEDDINGS_NEW_SPECIFIC_FRAME_INTRINSIC_CUBIC_NON_AS';fields+=1
                kind=field['witness']['A0_gates']['status'];kinds[kind]=kinds.get(kind,0)+1
            for q in rec['small_fibres']:
                small+=1;status=q['status']
                if status=='EXACT_EMPTY_FINITE_TAU_FIBRE':assert q['monic_common_tau_polynomial']==[['1']]
                elif status=='EXACT_FIBRE_OUTSIDE_S21':assert q['zero_S21_atoms']
                elif status=='ACCEPTED_K2P1_TAU_MINUS2_ALL_CLOSED_EXCLUSION':assert hashlib.sha256((ROOT/q['accepted_certificate']).read_bytes()).hexdigest()==q['accepted_sha256']
                else:assert any(f['field_polynomial']==q['field_polynomial']for f in rec['fields'])
        rows.append({'row':i,'certificate':path,'fresh_source_fields':fields,'all_original_small_fibres':small})
    expected={(i,j)for i in allcols for j in allcols if i in ordinary or j in ordinary};assert covered==expected and len(covered)==160
    atlas=archive(pins[1]);fs=atlas['finite_residual_factored_polynomial'];ref={r['polynomial']:r['reciprocal_primitive_factor']for r in atlas['primitive_reciprocal_factors']};J=PC.constant(1);rho=PC.constant(1)
    for i in genuine:J*=fmpz_mpoly(fs[i],PC);rho*=fmpz_mpoly(ref[fs[i]],PC)
    assert J.degrees()==rho.degrees()==(41,25)and J.gcd(rho).degrees()==(0,0)
    result={'status':'ALL160_ORDINARY_RELATED_CRITICAL_CELLS_NON_AS_SIX_FACTOR_SUPPORT_BOUND2046','eight_separately_replayed_rows':rows,'all160_ordered_cells':sorted(map(list,covered)),'positive_frame_field_kinds':kinds,'remaining_genuine_factor_indices':genuine,'remaining_product':str(J),'remaining_reflected_product':str(rho),'remaining_product_bidegree':[41,25],'remaining_products_coprime':True,'remaining_support':'V(J,rhoJ) intersect S21 intersect D(W*rhoW)','bezout_upper_bound':2050,'already_excluded_Q2_reflected_L8_points':4,'remaining_AS_coefficient_pair_upper_bound':2046,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'verification_scope':'Composition/source bindings/complete160-cell cover only;the8 row validators remain separate necessary commands.','limits':['The six-factor critical intersection,other charts,AS sufficiency,isomorphisms and fullAS4 remain open.','No all-plane sharpQ4 upper bound is used.']}
    (ROOT/'work/first_I_ordinary_critical_support_report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'ordinary critical support composition mismatch'
