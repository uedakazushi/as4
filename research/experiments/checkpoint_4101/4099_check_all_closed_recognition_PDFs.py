from pathlib import Path
import re,json,subprocess
rows=[]
for stem in ['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1']:
 log=Path('build/'+stem+'.log').read_text(errors='replace');assert not any(x in log for x in ['There were undefined references','multiply defined','Rerun to get','Label(s) may have changed']);info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);assert not re.search(r'^Author:(.*)$',info,re.M).group(1).strip();r={'document':stem,'pages':int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1)),'overfull_hboxes':log.count('Overfull \\hbox'),'references_stable':True,'author_blank':True}
 if 'plan'not in stem:
  txt=subprocess.check_output(['pdftotext','-layout',stem+'.pdf','-'],text=True);norm=re.sub(r'\s+','',txt);assert all('QBGITR'+str(j)in norm for j in range(1,9));pages=txt.split('\f');pp=[next(j+1 for j,p in enumerate(pages)if tag in re.sub(r'\s+','',p))for tag in ['QBGITR1','QBGITR5','QBGITR8']];r['proof_pages']=pp
  if 'notes'in stem:
   for tag,pg in zip(['theorem','denominators','closed'],pp):subprocess.run(['pdftoppm','-f',str(pg),'-l',str(pg),'-scale-to','1450','-png','-singlefile',stem+'.pdf','work/4099_all_closed_recognition_'+tag],check=True)
 rows.append(r)
assert [r['overfull_hboxes']for r in rows]==[0,3,3];Path('work/4099_all_closed_recognition_PDF_diagnostics.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows)
