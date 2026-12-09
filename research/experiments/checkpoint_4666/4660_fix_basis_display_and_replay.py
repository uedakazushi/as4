from pathlib import Path
import json,hashlib,shutil
slug='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_special_finite_Koszul';p=Path('research/proofs/'+slug.upper()+'.tex');s=p.read_text();old='$1,U,\\ldots,U^{m-1},i,iU,\\ldots,iU^{m-1}$ の全有理数係数行列の可逆性を確認し、';new='基底列\n\\[\n 1,U,\\ldots,U^{m-1},\\qquad i,iU,\\ldots,iU^{m-1}\n\\]\nの全有理数係数行列の可逆性を確認し、';assert old in s;p.write_text(s.replace(old,new));p=Path('research_inputs/'+slug+'.json');d=json.loads(p.read_text());d['proof_sha256']=hashlib.sha256(Path(d['proof']).read_bytes()).hexdigest();p.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
for name in ['work/4659_701_702_PDF_QA.json','work/4659_701_702_PDF_QA.txt']:
 shutil.copy2(name,name.replace('4659_','4660_preserved_'))
print('Fix only new701 overfull inline Krylov basis display; pinned proof hash updated, full native701/702 replay required. PriorPDFQA 0,4,4 rejected vs0,3,3 baseline; notmatchingfinal deliverable.')
