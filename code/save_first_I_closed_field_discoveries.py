#!/usr/bin/env python3
"""Save completed NF flags/native proposals as NEW immutable discovery archives."""
import hashlib,json
from first_I_reflected_regular_points import ROOT
from fixed_certificate_archive import write_new_archive


def save(kind,row,col):
    prefix='first_I_collision_curve'if kind=='collision'else'first_I_remaining_boundary';probe=ROOT/f'work/{prefix}_{row}_{col}_probe/report.json';unit=ROOT/f'work/{prefix}_{row}_{col}_original_unit/report.json'
    if not probe.exists():return 'PENDING'
    r=json.loads(probe.read_text())
    if r['status']not in['ALL_GRAPH_FIELDS_EXACT_FLAGS_EXCLUDED_DISCOVERY','EXACT_A0_AND_PENCIL_WITH_UNRESOLVED_AFFINE_ROOTS']:return 'STOPPED_WIP'
    u=json.loads(unit.read_text())if unit.exists()else{'status':'NO_EXTRA_NATIVE_IDENTITY_NEEDED','roots':[]}
    needed={(fi,ri)for fi,f in enumerate(r['fields'])for ri,q in enumerate(f['roots'])if q['positive_affine_flags']['status']=='UNRESOLVED_POSITIVE_AFFINE_FLAG_STALL'}
    actual={(q['field_index'],q['root_index'])for q in u['roots']if q['actual_Q_P_Pf_unit_identity']['status']=='EXACT_AFFINE_UNIT_IDENTITY'}
    if needed!=actual:return 'UNIT_PENDING_OR_UNRESOLVED'
    dest=ROOT/f'research_inputs/first_I_{kind}_cell_{row}_{col}_discovery.json.gz'
    if dest.exists():return 'ALREADY_SAVED'
    sources=[f'code/{prefix}_field_probe.py',f'code/{prefix}_original_unit_probe.py']
    if kind=='boundary':sources.append('code/first_I_low_degree_tau_field.py')
    payload={'status':'EXACT_DISCOVERY_PROPOSALS_AWAITING_FRESH_FIXED_REPLAY','source_sha256':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in sources},'pencil':r,'original_unit':u}
    write_new_archive(dest,payload);return 'SAVED'

if __name__=='__main__':
    for row,cols in [(9,[0,2,10,11,12,13]),(10,[0,11,12,13])]:
        for col in cols:print('collision',row,col,save('collision',row,col),flush=True)
    for row,cols in [(11,[0,2,11,12,13]),(12,[0,2,12,13]),(13,[0,2,13])]:
        for col in cols:print('boundary',row,col,save('boundary',row,col),flush=True)
