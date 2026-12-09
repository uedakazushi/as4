from pathlib import Path
import re,json,subprocess
rows=[]
for stem in ['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1']:
 log=Path('build/'+stem+'.log').read_text(errors='replace');bad=[m for m in ['There were undefined references','multiply defined','Rerun to get','Label(s) may have changed']if m in log];info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);a=re.search(r'^Author:.*$',info,re.M).group();pages=int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1));assert not bad and not a.split(':',1)[1].strip();r={'document':stem,'bad_reference_markers':bad,'overfull_hboxes':log.count('Overfull \\hbox'),'author':a,'pages':pages};rows.append(r)
 txt=subprocess.check_output(['pdftotext','-layout',stem+'.pdf','-'],text=True);norm=re.sub(r'\s+','',txt)
 if 'plan'in stem:assert '次数二の二因子'in norm
 else:
  assert 'QBGIP2h'in norm and 'QBGIP2g'in norm and '[s:r]'in norm
  indices=[j+1 for j,p in enumerate(txt.split('\f'))if 'QBGIP2b'in re.sub(r'\s+','',p)];assert indices;r['homogeneous_V_physical_page']=indices[0]
assert[r['overfull_hboxes']for r in rows]==[0,3,3]
Path('work/3779_projective_PDF_diagnostics.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows)
