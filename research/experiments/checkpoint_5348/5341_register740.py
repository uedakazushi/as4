from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_open_normal_form';parent='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_Hunit_open_exclusion';d=json.load(open('research_inputs/'+parent+'.json'));pins=d['pinned_sha256'].copy()
for p in ['research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','research/proofs/'+parent.upper()+'.tex','code/verify_'+parent+'.py','code/first_I_tzero_Szero_open_normal_form.py','research/proofs/'+slug.upper()+'.tex','research_inputs/'+slug+'_literals.json.gz']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
d={'schema_version':1,'scope':'All original geometric first-I t=0 Punit rank6 v4zero candidates on xy!=1 and x^3!=y^3: complete explicit h,r normal form with necessary coefficient curve K. Both necessity and original candidate sufficiency, but no AS sufficiency or full isomorphism/global AS4 theorem.','literal_bundle':'research_inputs/'+slug+'_literals.json.gz','pinned_sha256':pins,'parents':{'certificates/'+parent+'_certificate.json':json.load(open('certificates/'+parent+'_certificate.json'))['status']},'limitations':['Open coefficients xy!=1 and x^3!=y^3 only; both exceptional coefficient sets have separate prior classifications.','Geometric rank-six candidates, not the full candidate scheme or AS sufficient locus.','No full isomorphism or all closed AS classification of the new rational family.','Independent audit pending, novelty unsearched, global AS4 incomplete.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""Source-bound all-closed original Szero geometric candidate normal form."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_Szero_open_normal_form import verify_Szero_open_normal_form
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');d=json.loads(ip.read_text())
 for p,h in d['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in d['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 with gzip.open(ROOT/d['literal_bundle'],'rt')as f:literal=json.load(f)
 out=verify_Szero_open_normal_form(ROOT,literal);out.update(input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),scope=d['scope'],limitations=d['limitations'],pinned_files=len(d['pinned_sha256']),seconds=time.monotonic()-st)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
''');print('INPUT740_READY',len(pins))
