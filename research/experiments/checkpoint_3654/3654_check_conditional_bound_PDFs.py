from pathlib import Path
import subprocess,json,re
rows=[]
for s in ['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1']:
 log=Path('build/'+s+'.log').read_text(errors='replace');bad=[q for q in ['undefined references','multiply defined','Rerun to get','Label(s) may have changed']if q in log];info=subprocess.check_output(['pdfinfo',s+'.pdf'],text=True);a=re.search('^Author:.*$',info,re.M).group();pages=re.search('^Pages:.*$',info,re.M).group();assert not bad and not a.split(':',1)[1].strip();r={'document':s,'bad_reference_markers':bad,'overfull_hboxes':log.count('Overfull \\hbox'),'author':a,'pages':pages};rows.append(r)
 if 'notes' in s:
  text=subprocess.check_output(['pdftotext','-layout',s+'.pdf','-'],text=True);inds=[i+1 for i,p in enumerate(text.split('\f'))if '三一次条件付き一般有限性と二十四上界' in p];print('NEW_PROOF_PAGES',inds)
assert [r['overfull_hboxes']for r in rows]==[0,3,3];Path('work/3654_conditional_bound_PDF_diagnostics.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows)
