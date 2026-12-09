from pathlib import Path
import re,json,subprocess
rows=[]
for stem in ['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1']:
 log=Path('build/'+stem+'.log').read_text(errors='replace');bad=[m for m in ['There were undefined references','multiply defined','Rerun to get','Label(s) may have changed']if m in log];info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);author=re.search(r'^Author:.*$',info,re.M).group();pages=int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1));assert not bad and not author.split(':',1)[1].strip();r={'document':stem,'bad_reference_markers':bad,'overfull_hboxes':log.count('Overfull \\hbox'),'author':author,'pages':pages};rows.append(r)
 txt=subprocess.check_output(['pdftotext','-layout',stem+'.pdf','-'],text=True);norm=re.sub(r'\s+','',txt)
 if 'plan'in stem:assert '正則十点・非正則二点'in norm
 else:
  assert all(m in norm for m in ['QBGIC16a','QBGIC16b','QBGIC16c','QBGIC16d']);n=next(j+1 for j,p in enumerate(txt.split('\f'))if 'QBGIC16b'in re.sub(r'\s+','',p));r['new_proof_page']=n
  if 'notes'in stem:subprocess.run(['pdftoppm','-f',str(n),'-l',str(n),'-scale-to','1450','-png','-singlefile',stem+'.pdf','work/3792_closed_Pzero_table'],check=True)
assert[r['overfull_hboxes']for r in rows]==[0,3,3];Path('work/3792_closed_Pzero_PDF_diagnostics.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows)
