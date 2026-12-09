#!/usr/bin/env python3
"""Compose complete49 final cells into NO AS on the SELECTED S21/P chart.
This is not a completeAS4 claim or a new global sharpQ4 rank assertion.
"""
import argparse,hashlib,json,time
from flint import fmpz_poly,fmpz_mpoly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from first_I_E_pair_intersection import build
from first_I_low_degree_tau_field import record as tau_record
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_selected_double_chart_exclusion.json.gz'


def compute():
    start=time.monotonic();support='certificates/first_I_seven_genuine_critical_support.json.gz';S=archive(support);assert S['status']=='ALL147_CELLS_REMOVED_SEVEN_GENUINE_FACTOR_SUPPORT_BOUND516';indices=[0,2,9,10,11,12,13];assert S['remaining_factor_indices']==indices
    pins=[support,'certificates/first_I_seven_critical_tau_census.json.gz','certificates/first_I_critical_Q2_reflected_L8_all_closed.json.gz','certificates/first_I_E_minus2_collision.json.gz','code/verify_first_I_final_seven_critical_row.py','code/first_I_E_minus2_collision.py','code/first_I_E_pair_intersection.py','code/first_I_low_degree_tau_field.py'];atlas=archive(pins[1]);assert atlas['status']=='ALL_SEVEN_FACTOR_ORIGINAL_TAU_FIBRES_REPLAYED_SUPPORT_UPPER308_REMAINING304';cells=set();rows=[]
    expectedcols={9:[0,2,10,11,12,13],10:[0,2,11,12,13],11:[0,2,11,12,13],12:[0,2,12,13],13:[0,2,13]}
    for row,cols in expectedcols.items():
        path=f'certificates/first_I_final_seven_row{row}.json.gz';r=archive(path);pins.append(path);assert r['status']=='ALL_FINAL_SEVEN_ROW_CELLS_AND_REFLECTION_NON_AS'and r['row']==row and r['columns']==cols and r['all_original_coefficient_fibres_covered'];assert [q['pair']for q in r['records']]==[[row,j]for j in cols]
        for p,d in r['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
        nf=roots=units=0
        for cell in r['records']:
            pair=tuple(cell['pair']);cells.add(pair);cells.add(pair[::-1])
            for f in cell['fields']:
                if f['status']=='EXACT_FIELD_OUTSIDE_S21':assert f['zero_S21_atoms'];continue
                assert f['status']=='ALL_ORIGINAL_PROJECTIVE_KERNELS_NON_AS';nf+=1;roots+=len(f['fresh_exact_pencil']['all_projective_roots']);units+=len(f['fresh_exact_pencil']['all_unit_replayed_root_indices'])
        rows.append({'row':row,'columns':cols,'coefficient_fields':nf,'actual_projective_kernels':roots,'fresh_original_unit_identities':units,'certificate':path})
    assert len(cells)==43
    empty=[]
    for i in[0,2,9]:
        e=build(i,i);assert all(fmpz_poly(f['field_polynomial'])in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]for f in e['factors']);empty.append(e);cells.add((i,i))
    e=build(10,10);H,R=[fmpz_mpoly(s,PC)for s in e['equations']];main=[fmpz_poly(f['field_polynomial'])for f in e['factors']if f['field_polynomial']not in[[0,1],[-1,1],[1,1]]];assert main==[fmpz_poly([1,0,1])];r=tau_record(H,R,main[0]);assert fmpz_poly(r['tau_numerator'])+2*fmpz_poly(r['tau_denominator'])==fmpz_poly([])
    collision=archive(pins[3]);assert collision['status']=='BOTH_K2_PLUS1_TAU_MINUS2_COEFFICIENT_PAIRS_ALL_PROJECTIVE_KERNELS_NON_AS'and collision['field_polynomial']==[1,0,1]and collision['tau']==-2;cells.add((10,10))
    e02=build(0,2);H,R=[fmpz_mpoly(s,PC)for s in e02['equations']];main=[fmpz_poly(f['field_polynomial'])for f in e02['factors']if f['field_polynomial']not in[[0,1],[-1,1],[1,1]]];assert main==[fmpz_poly([-1,4,3])];r02=tau_record(H,R,main[0]);assert fmpz_poly(r02['tau_numerator'])==fmpz_poly([4,12])and fmpz_poly(r02['tau_denominator'])==fmpz_poly([1]);q=archive(pins[2]);assert q['status']=='ALL_FOUR_Q2_RECIPROCAL_L8_AND_REFLECTED_CRITICAL_PAIRS_NON_AS_BY_ORIGINAL710_PA0_IDENTITY'and q['distinct_excluded_critical_coefficient_pairs']==4;cells.update([(0,2),(2,0)])
    expected={(i,j)for i in indices for j in indices};assert cells==expected and len(cells)==49
    for path in [support,pins[1],pins[2]]:
        for p,d in archive(path)['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
    result={'status':'SELECTED_S21_P_UNIT_SCALAR_FORM_I_DOUBLE_RANK2_CYCLIC_CHART_NO_AS_CANDIDATES','remaining_factor_indices':indices,'all49_final_ordered_cells':sorted(map(list,cells)),'five_fresh_original_row_replays':rows,'three_exact_empty_self_cells':empty,'old_k2plus1_tau_minus2_self_cell':{'certificate':pins[3],'fresh_original_tau_gcd':r},'old_original710_Q2_reflected_L8_cells':{'certificate':pins[2],'fresh_original_resultant':e02,'fresh_original_tau_gcd':r02},'all_final_finite_coefficient_fibres_excluded':True,'selected_chart_possible_AS_coefficient_pairs':0,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'verification_scope':'This checks source bindings and the complete49-cell cover. The5 final-row validators,old collision and original710 proofs,and the full preceding support chain remain separate necessary commands.','limits':['Only the explicitly selected S21/P-invertible scalarFormI double-rank2 cyclic-kernel chart is closed. P=0,other charts,boundaries and fullAS4 remain separate.','No new AS sufficiency,isomorphism classification,blanket audit or global sharpQ4 upper bound is claimed.']}
    (ROOT/'work/first_I_selected_double_chart_exclusion_report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'selected double chart complete-cell replay mismatch'
