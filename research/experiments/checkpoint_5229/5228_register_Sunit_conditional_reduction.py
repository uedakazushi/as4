from pathlib import Path
import json,gzip,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Sunit_marked_root_necessity';parent='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Szero_all_closed_classification'
p=Path('code/first_I_resonant_Sunit_marked_root_necessity.py');s=p.read_text();s=s.replace("fresh,P=sources_from_original(root,ctx)\n    def parse", "fresh,P=sources_from_original(root,ctx)\n    assert fresh[10]==-8*A*H-4*A*y-8*D*y+8*w+24\n    def parse");p.write_text(s)
lit={}
for key,name in [('DHC','work/5211_Sunit_DHC_exact_literals.json.gz'),('AD_cubic','work/5221_AD_Hcubic_exact_literals.json.gz')]:
 with gzip.open(name,'rt')as f:lit[key]=json.load(f)
with gzip.GzipFile('research_inputs/'+slug+'_literals.json.gz','wb',mtime=0)as f:f.write((json.dumps(lit,indent=2)+'\n').encode())
inp=json.load(open('research_inputs/'+parent+'.json'));inp['scope']='All closed original resonant Gamma P-unit Sunit candidates: unconditional D=-HC. Conditional on A=2H(y-2H-C), H satisfies original cubic; if xy!=1,17 then j=f/H²,p=2f/H and Laurent-H-only coordinate/necessary-quadric model. A relation is an explicit unresolved hypothesis, not proved globally.';inp.pop('fiber_literals');inp['reduction_literals']='research_inputs/'+slug+'_literals.json.gz'
inp['parents']['certificates/'+parent+'_certificate.json']='PASS_RESONANT_ORIGINAL_SZERO_ALL_CLOSED_AS_CLASSIFICATION_UNIQUE_CLASS_PER_NAK_AUT_GM'
for q in ['code/first_I_resonant_Szero_all_closed_classification.py','code/verify_'+parent+'.py','research_inputs/'+parent+'.json','research_inputs/'+parent+'_literals.json.gz','certificates/'+parent+'_certificate.json','research/proofs/'+parent.upper()+'.tex','code/first_I_resonant_Sunit_marked_root_necessity.py','research/proofs/'+slug.upper()+'.tex',inp['reduction_literals']]:inp['pinned_sha256'][q]=hashlib.sha256(Path(q).read_bytes()).hexdigest()
inp['limitations']=['A=2H(y-2H-C) remains an unproved global hypothesis for the cubic and odd-coordinate conclusions.','Only D=-HC is unconditional; no full Sunit exhaustion/AS sufficiency/global AS4 classification.','Independent critical audit and novelty search pending; not a Lean formalization.']
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
Path('code/verify_'+slug+'.py').write_text('''"""Fresh characteristic-zero Sunit necessity and explicitly conditional reductions."""
from pathlib import Path
import sys,json,gzip,hashlib,time
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from first_I_resonant_Sunit_marked_root_necessity import verify_DHC_necessity,verify_AD_conditional_cubic,verify_conditional_odd_recovery,verify_conditional_Laurent_quadric
SLUG='''+repr(slug)+'''
def main():
 st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
 for path,expected in inp['pinned_sha256'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==expected,('PIN_MISMATCH',path)
 for path,expected in inp['parents'].items():assert json.loads((ROOT/path).read_text())['status']==expected
 with gzip.open(ROOT/inp['reduction_literals'],'rt')as f:literal=json.load(f)
 a=verify_DHC_necessity(ROOT,literal['DHC']);b=verify_AD_conditional_cubic(ROOT,literal['AD_cubic']);c=verify_conditional_odd_recovery(ROOT);d=verify_conditional_Laurent_quadric(ROOT)
 out={'status':'PASS_RESONANT_SUNIT_UNCONDITIONAL_DHC_AND_EXPLICITLY_CONDITIONAL_MARKED_ROOT_LAURENT_REDUCTION',
  'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],
  'unconditional_D_equals_minus_HC':a,'AD_conditional_cubic':b,'AD_cubic_conditional_odd_recovery':c,'conditional_Laurent_quadric':d,
  'global_A_relation_proved':False,'both_Nakayama_signs':True,'full_Sunit_exhaustion_or_full_AS4':False,
  'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':inp['limitations'],'seconds':time.monotonic()-st}
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\\n');print(out['status'],out['seconds'],flush=True)
if __name__=='__main__':main()
''')
print('INPUT_VERIFIER_READY',len(inp['pinned_sha256']))
