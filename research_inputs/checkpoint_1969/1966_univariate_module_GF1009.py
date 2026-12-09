import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
p=Path('work/1962_univariate_module_source.sing');src=p.read_text();assert src.startswith('ring r=0,(t),(c,dp);');src=src.replace('ring r=0,(t),(c,dp);','ring r=1009,(t),(c,dp);',1).replace('UNIVARIATE_LOCALIZED_MODULE_CAS_PASS','UNIVARIATE_LOCALIZED_MODULE_GF1009_DISCOVERY_PASS')
try:
 rec=replay(src,'traceful_chi1_univariate_module_GF1009','scalar_quarter_Kronecker_samples_discovery','UNIVARIATE_LOCALIZED_MODULE_GF1009_DISCOVERY_PASS',timeout=90,return_stdout=True);out=rec.pop('stdout');print(out,flush=True);rec['stdout']=out
except Exception as e:rec={'unresolved':type(e).__name__+':'+str(e)[-500:]};print('GF_MODULE_UNRESOLVED',rec,flush=True)
rec['scope']='ONLY GF1009 polynomialmodule discovery. No characteristiczero theorem.';Path('work/1966_univariate_module_GF1009.json').write_text(json.dumps(rec,indent=2)+'\n')
