"""Freeze/reload bounded exact quotient DISCOVERY inputs, never membership evidence."""
import argparse,hashlib,json
from pathlib import Path
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive

FIXED='research_inputs/first_I_Pf_433_quotient_columns_discovery.json.gz'
NAMES=[f'old_{i:02d}.json'for i in range(33)]+[f'extra_{i:02d}.json'for i in range(2)]

def load_columns():
    path=ROOT/FIXED
    if path.exists():
        r=archive(FIXED);assert r['status']=='FROZEN35_EXACT_FIXED_FRAME_QUOTIENTS_DISCOVERY_ONLY_NOT_MEMBERSHIP'
        for p,h in r['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('discovery input changed',p)
        return r['columns'],r['column_file_sha256']
    base=ROOT/'work/first_I_Pf_quotient_columns_vf';s=json.loads((base/'stage_report.json').read_text());assert s['status']=='ALL35_FIXED_FRAME_QUOTIENTS_DISCOVERY_ONLY'
    return {n:json.loads((base/'columns'/n).read_text())for n in NAMES},{n:hashlib.sha256((base/'columns'/n).read_bytes()).hexdigest()for n in NAMES}

def freeze():
    assert not(ROOT/FIXED).exists(),'do not overwrite fixed discovery inputs'
    columns,hashes=load_columns();base=ROOT/'work/first_I_Pf_quotient_columns_vf';stage=json.loads((base/'stage_report.json').read_text())
    assert len(columns)==35 and all(c['status']=='EXACT_FIXED_TRIANGULAR_SUBSPACE_REMAINDER_DISCOVERY_ONLY'for c in columns.values())
    pins=['research_inputs/first_I_A0_scalar_factors.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_original_exclusion.json',
          'code/first_I_double_cubic_generic_exclusion.py','code/first_I_factored_parameter_fraction.py','code/first_I_valuation_parameter_fraction.py','code/first_I_Pf_quotient_columns.py','code/first_I_other_curves_rank_bound.py']
    spec=archive(pins[1]);pins.append(spec['archive_sources'][4]['archive'])
    r={'status':'FROZEN35_EXACT_FIXED_FRAME_QUOTIENTS_DISCOVERY_ONLY_NOT_MEMBERSHIP','columns':columns,'column_file_sha256':hashes,'bounded_stage_report':stage,
       'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
       'limits':['These are exact arithmetic quotient computations,not positive source membership certificates.','No whole-Q ideal nonmembership follows from a nonzero remainder.','Extra-Pf membership requires solving33 source coefficients and checking every quotient row.']}
    paths=write_new_archive(ROOT/FIXED,r);assert archive(FIXED)==r;print('FROZEN35_QUOTIENT_DISCOVERY_INPUTS',paths,flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--freeze',action='store_true');a=ap.parse_args()
    if a.freeze:freeze()
    else:columns,hashes=load_columns();assert set(columns)==set(NAMES);print('PASS35_DISCOVERY_INPUT_HASH_BINDINGS_NOT_MEMBERSHIP')
