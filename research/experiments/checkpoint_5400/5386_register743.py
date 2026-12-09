from pathlib import Path
import json,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Sunit_global_marked_root_necessity';parent='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_K_all_closed_AS_complete';fixed='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_fixed_Sunit_global_complete';old=json.load(open('research_inputs/'+parent+'.json'));pins=old['pinned_sha256'].copy()
for s in [parent,fixed]:
 for p in ['research_inputs/'+s+'.json','certificates/'+s+'_certificate.json','research/proofs/'+s.upper()+'.tex','code/verify_'+s+'.py']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
shutil.copy2('work/5382_alternate_Q_R3_identity.json.gz','research_inputs/'+slug+'_literals.json.gz')
for p in ['code/first_I_tzero_Sunit_global_marked_root.py','research/proofs/'+slug.upper()+'.tex','research_inputs/'+slug+'_literals.json.gz']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
d={'schema_version':1,'scope':'All original firstI t0 Punit rank6 geometric Sunit candidates with xy!=1, x³!=y³ and Delta!=0 satisfy the marked H cubic WITHOUT Gamma assumption. All remaining Sunit AS candidates can use this necessity; no D=-HC, global Sunit normal form or all-closed AS sufficiency/full AS4 classification claimed.','literal_bundle':'research_inputs/'+slug+'_literals.json.gz','pinned_sha256':pins,'parents':{'certificates/'+s+'_certificate.json':json.load(open('certificates/'+s+'_certificate.json'))['status']for s in [parent,fixed]},'limitations':['Coefficient open excludes already-classified xy1/diagonals and AS-empty cubic discriminant.','Geometric candidate necessity only; no scheme theoretic relation or D=-HC proved.','Global Sunit AS sufficiency/exhaustion and full AS4/audit/novelty remain open.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""Source-bound global Sunit marked-root necessity on the coefficient open."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_Sunit_global_marked_root import verify_Sunit_global_marked_root
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for p,h in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in inp['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 with gzip.open(ROOT/inp['literal_bundle'],'rt')as f:lit=json.load(f)
 report=verify_Sunit_global_marked_root(ROOT,lit);report.update(scope=inp['scope'],input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),limitations=inp['limitations'],pinned_files=len(inp['pinned_sha256']),seconds=time.monotonic()-st)
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
''');print('INPUT743_READY',len(pins))
