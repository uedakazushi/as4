from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Sunit_global_Laurent_normal_form';parent='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Sunit_global_marked_root_necessity';old=json.load(open('research_inputs/'+parent+'.json'));pins=old['pinned_sha256'].copy()
for p in ['research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','research/proofs/'+parent.upper()+'.tex','code/verify_'+parent+'.py','code/first_I_tzero_Sunit_global_Laurent_normal_form.py','research/proofs/'+slug.upper()+'.tex']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
d={'schema_version':1,'scope':'All original firstI t0 geometric Punit rank6 Sunit candidates on xy!=1,x³!=y³,Delta!=0 have the global Laurent normal form Hroot,D=-HC,j=f/H²,p=2f/H,A/w determined. All15necessaryQ equivalent one monic-C quadratic. No all-Pfaffian converse/AS sufficient locus or full AS4 classification.','pinned_sha256':pins,'parents':{'certificates/'+parent+'_certificate.json':json.load(open('certificates/'+parent+'_certificate.json'))['status']},'limitations':['Coefficient open excludes prior classified xy1/diagonals and AS-empty discriminant.','Original15borderPfaffians and Punit condition remain to impose; singleQ is not candidate or AS sufficiency.','Allclosed Sunit AS existence/isomorphism/exhaustion and fullAS4/audit/novelty remain open.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""Source-bound global Sunit Laurent necessity and equivalence of all fifteen quadrics."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_Sunit_global_Laurent_normal_form import verify_Sunit_global_Laurent_normal_form
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for p,h in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in inp['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 report=verify_Sunit_global_Laurent_normal_form(ROOT);report.update(scope=inp['scope'],input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),pinned_files=len(inp['pinned_sha256']),limitations=inp['limitations'],seconds=time.monotonic()-st)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
''');print('INPUT744_READY',len(pins))
