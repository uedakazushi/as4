from pathlib import Path
import json,re,subprocess
names=['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1'];tags=['QBGICS'+str(j) for j in range(1,8)];rows=[]
for tag in tags:
 matches=[p.name for p in Path('research/proofs').glob('*.tex') if ('\\tag{'+tag+'}') in p.read_text()];assert len(matches)==1,(tag,matches)
for stem in names:
 log=Path('build/'+stem+'.log').read_text(errors='replace');assert not any(s in log for s in ['There were undefined references','multiply defined','Rerun to get','Label(s) may have changed']);info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);author=re.search(r'^Author:(.*)$',info,re.M);assert author and not author.group(1).strip();r={'document':stem,'pages':int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1)),'overfull_hboxes':log.count('Overfull \\hbox'),'references_stable':True,'author_blank':True}
 if 'plan' not in stem:
  txt=subprocess.check_output(['pdftotext','-layout','-f','1165','-l','1205',stem+'.pdf','-'],text=True);pages=txt.split('\f');norm=[re.sub(r'\s+','',p) for p in pages];r['new_proof_tag_pages']={tag:next(j+1165 for j,p in enumerate(norm) if tag in p) for tag in tags};needle='有限体で零の小行列式を標数零の零へ移したものではない';end=next(j+1165 for j,p in enumerate(norm) if needle in p);r['proof_final_page']=end
  if 'notes' in stem:
   first=min(r['new_proof_tag_pages'].values());r['rendered_pages']=list(range(first,end+1))
   for pg in r['rendered_pages']:subprocess.run(['pdftoppm','-f',str(pg),'-l',str(pg),'-scale-to','1450','-png','-singlefile',stem+'.pdf','work/4757_cubic_708_notes_page_'+str(pg)],check=True)
 rows.append(r)
assert [r['overfull_hboxes'] for r in rows]==[0,3,3];Path('work/4757_cubic_708_PDF_QA.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows,flush=True)
