from pathlib import Path
import json,gzip
r=json.load(open('work/5238_Laurent_fzero_R_module.json'));lines=[s.split(' ',2)for s in Path('work/5238_Laurent_fzero_R_module.stdout').read_text().splitlines()if s.startswith('COEF ')];assert len(lines)==19;r['coefficients']=[p for _,i,p in lines];r['status']='EXACT_QQ_FZERO_P0R0_MEMBERSHIP_AFTER_LAURENT_C_QUADRIC_REDUCTION'
with gzip.GzipFile('work/5241_fzero_R_exact_literals.json.gz','wb',mtime=0)as f:f.write((json.dumps(r,indent=2)+'\n').encode())
