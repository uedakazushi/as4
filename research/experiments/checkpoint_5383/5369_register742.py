from pathlib import Path
import json,gzip,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_K_all_closed_AS_complete';parent='scalar_quarter_two_point_balanced_nondeg_form_I_tzero_Szero_K_generic_AS_and_isomorphism';disc='scalar_quarter_two_point_balanced_nondeg_form_I_discriminant_all_closed_AS_exclusion';old=json.load(open('research_inputs/'+parent+'.json'));pins=old['pinned_sha256'].copy();dd=json.load(open('research_inputs/'+disc+'.json'))
for key in dd['pinned_paths']:
 p=dd[key];pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
for s in [parent,disc]:
 for p in ['research_inputs/'+s+'.json','certificates/'+s+'_certificate.json','research/proofs/'+s.upper()+'.tex','code/verify_'+s+'.py']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
bundle={'generic':json.load(open('work/5357_K_generic_filtration.json')),'local_quartic':json.load(open('work/5364_K_quartic_local_unit_cover.json'))}
with gzip.GzipFile('research_inputs/'+slug+'_literals.json.gz','wb',mtime=0)as f:f.write((json.dumps(bundle,indent=2)+'\n').encode())
for p in ['code/first_I_tzero_Szero_K_all_closed.py','research/proofs/'+slug.upper()+'.tex','research_inputs/'+slug+'_literals.json.gz']:pins[p]=hashlib.sha256(Path(p).read_bytes()).hexdigest()
d={'schema_version':1,'scope':'ALL CLOSED Szero K-family parameters h!=0,u=h³!=+-1: Koszul AS iff u²-34u+1 nonzero. Complete graded class set per Nak sign A1 minus{-2,2,34}, v=u+1/u, all AutGm. All original Szero geometric candidates on xy!=1,x³!=y³ exhausted. No nonfixed Sunit/global AS4 completion or candidate-scheme/moduli-scheme claim.','literal_bundle':'research_inputs/'+slug+'_literals.json.gz','pinned_sha256':pins,'parents':{'certificates/'+s+'_certificate.json':json.load(open('certificates/'+s+'_certificate.json'))['status']for s in [parent,disc]},'limitations':['Original Szero exhaustion is on xy!=1 and x^3!=y^3; those two coefficient exceptions have prior separate classifications.','Geometric points and algebra isomorphism classes only, no reduced candidate scheme or moduli scheme.','Remaining nonfixed Sunit candidates and other coefficient/Nak strata, full AS4/audit/novelty remain open.']};Path('research_inputs/'+slug+'.json').write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""All closed Szero K-family AS criterion: source-bound generic ranks and positive local norms."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_tzero_Szero_K_all_closed import construct_K_filtration,verify_K_generic_all_closed_open,verify_K_quartic_local_unit_cover
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for p,h in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==h,('PIN_MISMATCH',p)
 for p,status in inp['parents'].items():assert json.loads((ROOT/p).read_text())['status']==status
 with gzip.open(ROOT/inp['literal_bundle'],'rt')as f:lit=json.load(f)
 model=construct_K_filtration(ROOT);generic=verify_K_generic_all_closed_open(ROOT,model,lit['generic']);local=verify_K_quartic_local_unit_cover(ROOT,model,lit['local_quartic'],generic)
 report={'status':'PASS_COMPLETE_ALL_CLOSED_SZERO_K_AS_IFF_U2_MINUS34U_PLUS1_NONZERO_AND_FULL_CLASSES','scope':inp['scope'],'generic_exact_finite_Koszul_and_localization':generic,'quartic_complete_fiber_local_unit_cover':local,'nonAS_values_use_pinned_all_closed_cubic_discriminant_exclusion':True,'AS_criterion':'h!=0,u=h³!=+-1 and u²-34u+1!=0','complete_class_set_per_Nak_sign':'A1(k) minus {-2,2,34}, v=u+1/u','Aut_gr_each_AS':'Gm','opposite_Nak_signs_nonisomorphic':True,'all_original_Szero_on_open_exhausted_by_pinned_normal_form':True,'finite_field_zero_used_for_charzero_rank_upper_bound':False,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'pinned_files':len(inp['pinned_sha256']),'limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
if __name__=='__main__':main()
''')
print('INPUT742_READY',len(pins))
