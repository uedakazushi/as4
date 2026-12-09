from pathlib import Path
import re,json,subprocess
rows=[]
for stem in ['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1']:
 log=Path('build/'+stem+'.log').read_text(errors='replace');bad=[m for m in ['There were undefined references','multiply defined','Rerun to get','Label(s) may have changed']if m in log];info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);author=re.search(r'^Author:.*$',info,re.M).group();pages=int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1));assert not bad and not author.split(':',1)[1].strip();r={'document':stem,'bad_reference_markers':bad,'overfull_hboxes':log.count('Overfull \\hbox'),'author':author,'pages':pages};rows.append(r)
 txt=subprocess.check_output(['pdftotext','-layout',stem+'.pdf','-'],text=True);norm=re.sub(r'\s+','',txt)
 if 'plan'in stem:assert 'チャート仮定なしに三線形条件が必要' in norm
 else:
  assert all(m in norm for m in ['QBGIAB1','QBGIAB2','QBGIAB4','QBGIAB5']);n=next(j+1 for j,p in enumerate(txt.split('\f'))if 'QBGIAB4'in re.sub(r'\s+','',p));r['new_proof_page']=n
  if 'notes'in stem:subprocess.run(['pdftoppm','-f',str(n),'-l',str(n),'-scale-to','1450','-png','-singlefile',stem+'.pdf','work/3862_axis_uncharted_boundary_table'],check=True)
assert[r['overfull_hboxes']for r in rows]==[0,3,3];Path('work/3862_axis_uncharted_PDF_diagnostics.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows)
