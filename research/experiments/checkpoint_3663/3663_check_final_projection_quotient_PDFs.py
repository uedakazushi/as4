from pathlib import Path
import subprocess,re,json
rows=[]
for stem in ['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1']:
 log=Path('build/'+stem+'.log').read_text(errors='replace');bad=[x for x in['undefined references','multiply defined','Rerun to get','Label(s) may have changed']if x in log];info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);a=re.search(r'^Author:.*$',info,re.M).group();p=re.search(r'^Pages:.*$',info,re.M).group();assert not bad and not a.split(':',1)[1].strip();r={'document':stem,'bad_reference_markers':bad,'overfull_hboxes':log.count('Overfull \\hbox'),'author':a,'pages':p};rows.append(r)
 if 'plan'not in stem:
  text=subprocess.check_output(['pdftotext','-layout',stem+'.pdf','-'],text=True);compact=re.sub(r'\s+','',text);assert 'この三次中間体には明示的な生成元もある' in compact;assert '正則三次元スキーム間のこの有限写像は平坦である' in compact
  inds=[i+1 for i,page in enumerate(text.split('\f'))if'射影パラメータの多項式商と一般同型類被覆'in page];r['quotient_section_pages']=inds;print(stem,inds,flush=True)
assert [r['overfull_hboxes']for r in rows]==[0,3,3];Path('work/3663_final_projection_quotient_PDF_diagnostics.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows,flush=True)
