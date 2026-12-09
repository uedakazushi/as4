from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_global_candidate_intersection';parent='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Sunit_global_Laurent_normal_form';old=json.load(open('research_inputs/'+parent+'.json'));pins=old['pinned_sha256'].copy()
for p in ['research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','research/proofs/'+parent.upper()+'.tex','code/verify_'+parent+'.py','code/first_I_tzero_global_candidate_intersection.py','research/proofs/'+slug.upper()+'.tex']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
parents=[parent,'scalar_quarter_two_point_balanced_nondeg_form_I_tzero_fixed_Sunit_global_complete','scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_K_all_closed_AS_complete','scalar_quarter_two_point_balanced_nondeg_form_I_resonant_all_closed_AS_complete']
d={'schema_version':1,'scope':'FirstI t0 coefficient open xy!=1,x³!=y³,Delta!=0: homogeneous two-conic model finite flat4 over marked cubic root cover, hence finite flat12 over coefficient base. Its Punit geometric points biject ALL original rank6 candidates; no original candidate-scheme equality. Boundary S0 exactly two known Koszul AS K-family points. No allclosed Sunit AS sufficiency/full AS4 classification.','pinned_sha256':pins,'parents':{'certificates/'+s+'_certificate.json':json.load(open('certificates/'+s+'_certificate.json'))['status']for s in parents},'limitations':['Finite-flat length12 is the constructed projective model, not an asserted equality with the original candidate scheme.','Geometric Punit candidate bijection only; original nilpotent structure/moduli scheme not classified.','Allclosed Sunit Koszul/AS sufficiency and full AS4/audit/novelty remain open.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""Source-bound global two-conic geometric candidate model and the existing K-family boundary."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_global_candidate_intersection import verify_global_candidate_intersection
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for p,h in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in inp['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 report=verify_global_candidate_intersection(ROOT);report.update(scope=inp['scope'],input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),pinned_files=len(inp['pinned_sha256']),limitations=inp['limitations'],seconds=time.monotonic()-st)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
''');print('INPUT745_READY',len(pins))
