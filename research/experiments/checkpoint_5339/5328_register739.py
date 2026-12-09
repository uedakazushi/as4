from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_Hunit_open_exclusion';parent='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_fixed_locus_global_complete';d=json.load(open('research_inputs/'+parent+'.json'));pins=d['pinned_sha256'].copy()
for p in ['research_inputs/'+parent+'.json','certificates/'+parent+'_certificate.json','research/proofs/'+parent.upper()+'.tex','code/verify_'+parent+'.py','code/first_I_tzero_Szero_Hunit_exclusion.py','research/proofs/'+slug.upper()+'.tex']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
d={'schema_version':1,'scope':'Entire first-I t=0 coefficient plane, original Punit rank6 v4zero candidates on xy!=1 and x^3!=y^3: H=(2v6-v3)/2 must vanish. Necessary reduction only; exceptional coefficient sets already classified by prior results.','pinned_sha256':pins,'parents':{'certificates/'+parent+'_certificate.json':json.load(open('certificates/'+parent+'_certificate.json'))['status']},'limitations':['Requires v4zero and the two explicitly stated coefficient opens.','No AS sufficiency or candidate count on the remaining Hzero chart.','Independent audit pending, novelty unsearched, global AS4 incomplete.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""Original full-plane Szero Hunit open exclusion, with fresh polynomial arithmetic."""
from pathlib import Path
import sys,json,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_Szero_Hunit_exclusion import verify_Szero_Hunit_open_exclusion
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');d=json.loads(ip.read_text())
 for p,h in d['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in d['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 out=verify_Szero_Hunit_open_exclusion(ROOT);out.update(input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),scope=d['scope'],limitations=d['limitations'],pinned_files=len(d['pinned_sha256']),seconds=time.monotonic()-st)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
''');print('INPUT739_READY',len(pins))
