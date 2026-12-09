from pathlib import Path
import subprocess,re,json
rows=[]
for stem in ['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1']:
 log=Path('build/'+stem+'.log').read_text(errors='replace');bad=[x for x in['undefined references','multiply defined','Rerun to get','Label(s) may have changed']if x in log];info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);a=re.search(r'^Author:.*$',info,re.M).group();pages=re.search(r'^Pages:.*$',info,re.M).group();assert not bad and not a.split(':',1)[1].strip();r={'document':stem,'bad_reference_markers':bad,'overfull_hboxes':log.count('Overfull \\hbox'),'author':a,'pages':pages};rows.append(r)
 if'plan'not in stem:
  text=subprocess.check_output(['pdftotext','-layout',stem+'.pdf','-'],text=True);compact=re.sub(r'\s+','',text);assert '表示極の閉射影における直接点計算と不変例外次数五'in compact and '全二百五十六成分'in compact;inds=[i+1 for i,page in enumerate(text.split('\f'))if'表示極の閉射影における直接点計算と不変例外次数五'in re.sub(r'\s+','',page)];r['closed_chart_degree5_section_pages']=inds;print(stem,inds,flush=True)
  if'notes'in stem:
   pg=next(i for i in inds if i>100);subprocess.run(['pdftoppm','-f',str(pg),'-l',str(pg),'-scale-to','1300','-png','-singlefile',stem+'.pdf','work/3752_closed_chart_degree5_page'],check=True);r['rendered_page']=pg
assert[r['overfull_hboxes']for r in rows]==[0,3,3];Path('work/3752_closed_chart_degree5_PDF_diagnostics.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows,flush=True)
