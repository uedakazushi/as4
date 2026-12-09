"""Dependency and exact-input audit for the whole balanced rank-one extra-quadric atlas."""
import json,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_full_q_complete'
slugs=['rankone_full_projection_atlas','rankone_diagonal_complete','rankone_diagonal_one_excluded','rankone_scalar_binary_complete','rankone_jordan_zero_complete','rankone_jordan_one_excluded','rankone_traceful_scalar_squared_excluded','two_point_balanced_rankone_complete','two_point_rankone_tracezero_residual_excluded'];records=[];cas=[]
def check(obj):
 if isinstance(obj,dict):
  if 'script' in obj and 'script_sha256' in obj:
   p=ROOT/obj['script'];assert p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==obj['script_sha256'];cas.append(obj['script'])
  for value in obj.values():check(value)
 elif isinstance(obj,list):
  for value in obj:check(value)
for slug in slugs:
 p=ROOT/'certificates'/('scalar_quarter_'+slug+'_certificate.json');obj=json.loads(p.read_text());assert obj['status']=='PASS';check(obj);records.append({'certificate':str(p.relative_to(ROOT)),'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
atlas=json.loads((ROOT/records[0]['certificate']).read_text());assert len(atlas['full_families'])==9 and atlas['AS_classification_complete']
report={'status':'PASS','scope':'All q over U0=<ab,ad,b²-a²,bc,bd-ac> for which U=U0+<q> has exactly two reduced basepoints; scalar +/-i,c0. Not other Kronecker configurations.',
 'classification':{'D0':'main three-parameter and boundary two-parameter AS4 families, fulliso/Aut','S0':'one-parameter AS4 family,fulliso/Aut','J0':'two-parameter AS4 family,fulliso/Aut','T0':'B_[p:q:k],DH!=0,fulliso/Aut','D1':'excluded','S1':'excluded','J1':'excluded','T1':'excluded','T2':'excluded'},
 'nine_type_full_geometric_cover':True,'all_cross_type_isomorphisms_excluded_by_projection_atlas':True,'dependency_certificates':records,'verified_CAS_input_hashes':cas,
 'verification_scope':'This aggregator audits the exact input hashes and PASS dependencies. New D0/D1 necessity proofs are separately reconstructed and replayed by their full verifiers; this registry is not an independent mathematical audit.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','global_classification':'OPEN;otherpencils/rankdrops/onepoint/fatdouble/empty and independent audits remain'}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ALL_NINE_BALANCED_RANKONE_PROJECTION_TYPES_CLASSIFIED',len(cas),'exactCASinputs',flush=True)
