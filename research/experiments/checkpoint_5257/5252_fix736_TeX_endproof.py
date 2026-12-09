from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_resonant_all_closed_AS_complete';p=Path('research/proofs/'+slug.upper()+'.tex');s=p.read_text();assert s.endswith('end{proof}\n')and not s.endswith(chr(92)+'end{proof}\n');s=s[:-len('end{proof}\n')]+chr(92)+'end{proof}\n';p.write_text(s)
ip=Path('research_inputs/'+slug+'.json');d=json.loads(ip.read_text());d['pinned_sha256'][str(p)]=hashlib.sha256(p.read_bytes()).hexdigest();ip.write_text(json.dumps(d,ensure_ascii=False,indent=2)+'\n')
Path('work/5252_TeX_endproof_correction.txt').write_text('First736PDFbuildfailedbecausefinalendprooflinewasmissingitsbackslash. Allmath/sourceidentitiesunchanged. Proofstilluncommitted/unpublished; fixedownnewproof, updatedownnewinputproofhash, rerannewnative. Lastverified735notesPDFrestoredfromHEADwhileall3matching736PDFrebuild. Buildfailurelog5250preserved; noPDFPASSclaimed.\n')
