import sys,json,re
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
base=Path('work/2241_balanced_nondeg_qzero_quadratic.sing').read_text();old=','.join(['v'+str(j)for j in range(12)]+['h']);new=','.join(['v'+str(j)for j in range(11)]+['h']);assert old in base;base=base.replace(old,new,1);script=re.sub(r'\bv11\b','1',base).replace('BALANCED_NONDEG_QZERO_ORIGINAL_QUADRATICS_QQ_PASS','BALANCED_NONDEG_QZERO_NORMALIZED_QQ_PASS');Path('work/2242_balanced_nondeg_qzero_normalized.sing').write_text(script);rr=replay(script,'balanced_nondeg_qzero_v11one_QQ','scalar_quarter_Kronecker_samples_discovery','BALANCED_NONDEG_QZERO_NORMALIZED_QQ_PASS',timeout=60,return_stdout=True);txt=rr.pop('stdout');rr['output']=txt;print(txt,flush=True);Path('work/2242_balanced_nondeg_qzero_normalized.json').write_text(json.dumps(rr,indent=2)+'\n')
