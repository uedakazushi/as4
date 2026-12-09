from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_global_orbit_surface';parent='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_global_candidate_intersection';old=json.load(open('research_inputs/'+parent+'.json'));pins=old['pinned_sha256'].copy()
for p in ['research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','research/proofs/'+parent.upper()+'.tex','code/verify_'+parent+'.py','code/first_I_tzero_global_orbit_surface.py','research/proofs/'+slug.upper()+'.tex']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
d={'schema_version':1,'scope':'On firstI t0 coefficient open U, Sunit Punit candidates have alpha=-4u+3v-1 nonzero and explicit quadratic orbit surface F(u,v,z)=0. Actual all12/all256 D/J actions, four complete graded isomorphism invariants FOR AS MEMBERS, full Aut Gm or Gm x mu2, separation from Szero K-family and opposite Nak. No allclosed AS sufficiency or full AS4 classification.','pinned_sha256':pins,'parents':{'certificates/'+parent+'_certificate.json':json.load(open('certificates/'+parent+'_certificate.json'))['status']},'limitations':['The surface gives candidate D-orbits; complete full-isomorphism necessity is asserted only when both members are AS regular.','The full closed AS parameter subset of this surface remains undetermined.','No original candidate-scheme/moduli-scheme equality or fullAS4/audit/novelty completion.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""Source-bound Sunit Punit criterion and complete invariants restricted to AS members."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_global_orbit_surface import verify_global_orbit_surface
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for p,h in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in inp['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 report=verify_global_orbit_surface(ROOT);report.update(scope=inp['scope'],input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),pinned_files=len(inp['pinned_sha256']),limitations=inp['limitations'],seconds=time.monotonic()-st)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
''');print('INPUT746_READY',len(pins))
