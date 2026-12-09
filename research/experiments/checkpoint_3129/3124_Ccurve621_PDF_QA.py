from pathlib import Path
import json,subprocess,re
names=['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1'];out=[]
for name,expected in zip(names,[0,3,3]):
 txt=(Path('build')/(name+'.log')).read_text(errors='replace');bad=[p for p in ['There were undefined references','Rerun to get cross-references right','Label(s) may have changed','multiply defined']if p in txt];info=subprocess.run(['pdfinfo',name+'.pdf'],check=True,text=True,capture_output=True).stdout;author=next((l.partition(':')[2].strip()for l in info.splitlines()if l.startswith('Author:')),'');assert not bad and not author;assert txt.count('Overfull \\hbox')==expected
 out.append({'document':name,'undefined_or_rerun_or_multiply_defined':bad,'overfull_hbox':expected,'author':author,'pdfinfo':info})
Path('work/3124_Ccurve621_PDF_QA.json').write_text(json.dumps({'status':'PASS_ALL3_PDFS_REFS_AUTHOR_OLD_OVERFULL_ONLY','results':out},indent=2)+'\n');print('PASS_ALL3_PDFS_REFS_AUTHOR_OLD_OVERFULL_ONLY')
