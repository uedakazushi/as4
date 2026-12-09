from pathlib import Path
import json,re,subprocess
names=['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1'];tags=['QBGIG'+str(j) for j in range(1,9)]+['QBGIDC'+str(j) for j in range(1,7)];rows=[]
for tag in tags:
 matches=[]
 for p in Path('research/proofs').glob('*.tex'):
  if ('\\tag{'+tag+'}') in p.read_text():matches.append(p.name)
 assert len(matches)==1,(tag,matches)
for stem in names:
 log=Path('build/'+stem+'.log').read_text(errors='replace');assert not any(s in log for s in ['There were undefined references','multiply defined','Rerun to get','Label(s) may have changed']);info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);author=re.search(r'^Author:(.*)$',info,re.M);assert author and not author.group(1).strip();r={'document':stem,'pages':int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1)),'overfull_hboxes':log.count('Overfull \\hbox'),'references_stable':True,'author_blank':True}
 if 'plan' not in stem:
  txt=subprocess.check_output(['pdftotext','-layout','-f','1160','-l','1210',stem+'.pdf','-'],text=True);pages=txt.split('\f');normalized=[re.sub(r'\s+','',p) for p in pages];r['new_proof_tag_pages']={tag:next(j+1160 for j,p in enumerate(normalized) if tag in p) for tag in tags};needle='全閉係数における存在、候補の網羅性、局所長さ、全同型類および全自己同型群が従う';end=next(j+1160 for j,p in enumerate(normalized) if needle in p);r['allclosed_proof_final_page']=end
  if 'notes' in stem:
   first=min(r['new_proof_tag_pages'].values())-1;r['rendered_pages']=list(range(first,end+2))
   for pg in r['rendered_pages']:subprocess.run(['pdftoppm','-f',str(pg),'-l',str(pg),'-scale-to','1450','-png','-singlefile',stem+'.pdf','work/4725_706_707_notes_page_'+str(pg)],check=True)
 rows.append(r)
Path('work/4725_706_707_PDF_QA.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows,flush=True);assert [r['overfull_hboxes'] for r in rows]==[0,3,3]
