from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_fixed_locus_global_complete';parent='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_fixed_Sunit_global_complete';old=json.load(open('research_inputs/'+parent+'.json'));pins=old['pinned_sha256'].copy()
for p in ['research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','code/verify_'+parent+'.py','research/proofs/'+parent.upper()+'.tex','code/first_I_tzero_fixed_Szero_exclusion.py','research/proofs/'+slug.upper()+'.tex']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
d={'schema_version':1,'scope':'Entire first-I t=0 xy plane: all projectively g=D(-1) fixed original principal-Pfaffian-unit candidates have negative eigenvalue and v4 nonzero; therefore all AS algebras admitting this actual g are exactly F_u, full class and Aut list. No nonfixed or full AS4 classification.','pinned_sha256':pins,'parents':{'certificates/'+parent+'_certificate.json':json.load(open('certificates/'+parent+'_certificate.json'))['status']},'limitations':['Fixed means this actual diagonal generator involution g, not any abstract finite automorphism.','No classification of the nonfixed first-I locus or full AS4.','Geometric arguments H0 uses A²0=>A0 at field points; no separate moduli-scheme theorem.','Independent audit pending, novelty unsearched.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""Original entire-plane fixed Szero exclusion and complete fixed AS locus."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_fixed_Szero_exclusion import verify_fixed_Szero_exclusion
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');d=json.loads(ip.read_text())
 for p,h in d['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in d['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 out=verify_fixed_Szero_exclusion(ROOT);out.update(input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),scope=d['scope'],limitations=d['limitations'],pinned_files=len(d['pinned_sha256']),seconds=time.monotonic()-st)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
''');print('INPUT738_READY',len(pins))
