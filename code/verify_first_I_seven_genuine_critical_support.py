#!/usr/bin/env python3
"""Compose separately replayed6 regular rows and the G24 polynomial-frame row.
147 of the196 ordered cells disappear;7 genuine factors remain.
"""
import argparse,hashlib,json,time
from flint import fmpz_mpoly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_seven_genuine_critical_support.json.gz'


def compute():
    start=time.monotonic();regular='certificates/first_I_six_regular_critical_support.json.gz';r=archive(regular);assert r['status']=='ALL132_REGULAR_RELATED_CRITICAL_CELLS_NON_AS_EIGHT_FACTOR_SUPPORT_BOUND2372';cells={tuple(q)for q in r['all132_ordered_cells']};pins=[regular,'certificates/first_I_G24_critical_self_polynomial_frame.json.gz','certificates/first_I_G24_genuine_critical_cross.json.gz','certificates/first_I_G24_collision_curve_cross.json.gz','certificates/first_I_global_AS_coefficient_support.json.gz','certificates/first_I_critical_Q2_reflected_L8_all_closed.json.gz']
    for p,d in r['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
    s=archive(pins[1]);assert s['status']=='ALL392_G24_CRITICAL_SELF_PAIRS_NON_AS_BY_POLYNOMIAL_CUBIC433_FRAME';cells.add((1,1))
    for path,expected in [(pins[2],[0,2,11,12,13]),(pins[3],[9,10])]:
        c=archive(path);assert c['critical_columns']==expected and c['all_original_tau_fibres_covered'];assert [q['pair']for q in c['records']]==[[1,j]for j in expected]
        for p,d in c['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
        for q in c['records']:
            cells.add(tuple(q['pair']));cells.add(tuple(reversed(q['pair'])))
            for f in q['fields']:assert f['status']=='ALL_EMBEDDINGS_NEW_SPECIFIC_FRAME_INTRINSIC_CUBIC_NON_AS'
            for f in q['small_fibres']:
                if f['status']=='EXACT_EMPTY_FINITE_TAU_FIBRE':assert f['monic_common_tau_polynomial']==[['1']]
                elif f['status']=='EXACT_FIBRE_OUTSIDE_S21':assert f['zero_S21_atoms']
                else:assert any(g['field_polynomial']==f['field_polynomial']for g in q['fields'])
    for p,d in s['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
    eliminated=[1]+list(range(3,9));remaining=[0,2,9,10,11,12,13];expected={(i,j)for i in range(14)for j in range(14)if i in eliminated or j in eliminated};assert cells==expected and len(cells)==147
    atlas=archive(pins[4]);fs=atlas['finite_residual_factored_polynomial'];refs={q['polynomial']:q['reciprocal_primitive_factor']for q in atlas['primitive_reciprocal_factors']};J=PC.constant(1);rho=PC.constant(1)
    for i in remaining:J*=fmpz_mpoly(fs[i],PC);rho*=fmpz_mpoly(refs[fs[i]],PC)
    assert J.degrees()==rho.degrees()==(20,13)and J.gcd(rho).degrees()==(0,0)
    result={'status':'ALL147_CELLS_REMOVED_SEVEN_GENUINE_FACTOR_SUPPORT_BOUND516','all147_ordered_cells':sorted(map(list,cells)),'eliminated_factor_indices':eliminated,'remaining_factor_indices':remaining,'remaining_product':str(J),'remaining_reflected_product':str(rho),'remaining_bidegree':[20,13],'remaining_products_coprime':True,'remaining_support':'V(J,rhoJ) intersect S21 intersect D(W*rhoW)','bezout_upper_bound':520,'already_excluded_Q2_reflected_L8_points':4,'remaining_AS_coefficient_pair_upper_bound':516,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'verification_scope':'Composition and source bindings;all6 row drivers,G24 self and both G24 cross drivers remain separate necessary commands.','limits':['Indices9/10 are genuine collision curves and remain in support. No ordinary-kernel proof is claimed there.','Remaining seven-factor cells,other charts,AS sufficiency,isomorphisms and fullAS4 remain open.']}
    (ROOT/'work/first_I_seven_genuine_critical_support_report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'seven-genuine support composition mismatch'
