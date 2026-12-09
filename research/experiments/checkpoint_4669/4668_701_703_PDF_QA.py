from pathlib import Path
import re,json,subprocess
rows=[];tags=['QBGIDSA'+str(j) for j in range(1,7)]+['QBGIDSI'+str(j) for j in range(1,7)]+['QBGIDQC'+str(j) for j in range(1,7)]
for stem in ['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1']:
 log=Path('build/'+stem+'.log').read_text(errors='replace');assert not any(s in log for s in ['There were undefined references','multiply defined','Rerun to get','Label(s) may have changed']);info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);author=re.search(r'^Author:(.*)$',info,re.M);assert author and not author.group(1).strip();r={'document':stem,'pages':int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1)),'overfull_hboxes':log.count('Overfull \\hbox'),'references_stable':True,'author_blank':True}
 if 'plan' not in stem:
  txt=subprocess.check_output(['pdftotext','-layout','-f','1145','-l','1190',stem+'.pdf','-'],text=True);pages=txt.split('\f');r['proof_pages']={tag:next(j+1145 for j,p in enumerate(pages) if tag in re.sub(r'\s+','',p)) for tag in tags}
  if 'notes' in stem:
   for pg in sorted(set(r['proof_pages'].values())):subprocess.run(['pdftoppm','-f',str(pg),'-l',str(pg),'-scale-to','1450','-png','-singlefile',stem+'.pdf','work/4668_701_703_page_'+str(pg)],check=True)
 rows.append(r)
Path('work/4668_701_703_PDF_QA.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows,flush=True);assert [r['overfull_hboxes'] for r in rows]==[0,3,3]
