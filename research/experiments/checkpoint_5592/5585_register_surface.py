from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_K_deformation_all_closed_AS';parent='scalar_quarter_two_point_balanced_nondeg_form_I_K_deformation_Gaussian_vertical_all_closed_AS'
wrapper='''"""Source-bound all-closed two-parameter K-surface AS criterion."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_K_deformation_all_closed import verify_all_closed_K_surface
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for p,h in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in inp['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 report=verify_all_closed_K_surface(ROOT,inp['surface_literals']);report.update(scope=inp['scope'],input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),pinned_files=len(inp['pinned_sha256']),limitations=inp['limitations'],seconds=time.monotonic()-st)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
'''
Path('code/verify_'+slug+'.py').write_text(wrapper)
old=json.load(open('research_inputs/'+parent+'.json'));pins=dict(old['pinned_sha256'])
for fn in ['research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','code/verify_'+parent+'.py','code/exact_number_field_polynomial.py','code/finite_extension_product.py','code/first_I_K_deformation_all_closed.py','research/proofs/'+slug.upper()+'.tex']:
 pins[fn]=hashlib.sha256(Path(fn).read_bytes()).hexdigest()
for fn,h in pins.items():assert hashlib.sha256(Path(fn).read_bytes()).hexdigest()==h,fn
parents=dict(old['parents']);parents['certificates/'+parent+'_certificate.json']=json.load(open('certificates/'+parent+'_certificate.json'))['status']
obj={'schema_version':1,'scope':'Entire two-parameter firstI K-deformation on hunit,u=h³!=±1,Z!=3,Z²!=8: ALLclosed AS iff Dmodel!=0; all Koszul, full classes (Z,u+uinv) on explicitly punctured open surface, AutGm per Nak sign. Does not exhaust firstI or allAS4.','parents':parents,'pinned_sha256':pins,'surface_literals':json.load(open('work/5583_surface_literal.json')),'limitations':['Only the K-deformation surface; full firstI t!=0 exhaustion and full AS4 classification remain open.','Independent audit, novelty and formalization remain pending.','Positive finite-field full norms establish local units; all rank upper bounds are exact characteristic-zero identities.']}
Path('research_inputs/'+slug+'.json').write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n');print('REGISTERED_SURFACE',len(pins),'pins')
