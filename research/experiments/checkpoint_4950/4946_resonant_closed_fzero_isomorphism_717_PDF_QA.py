from pathlib import Path
import json,re,subprocess,hashlib
names=['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1'];tags=['QBGIRF'+str(i)for i in range(1,5)];rows=[]
for tag in tags:assert len([p for p in Path('research/proofs').glob('*.tex')if('\\tag{'+tag+'}')in p.read_text()])==1
for stem in names:
 log=Path('build',stem+'.log').read_text(errors='replace');assert not any(s in log for s in ['There were undefined references','multiply defined','Rerun to get','Label(s) may have changed']);info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);author=re.search(r'^Author:(.*)$',info,re.M);assert author and not author.group(1).strip();pages=int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1));row={'document':stem,'pages':pages,'overfull_hboxes':log.count('Overfull \\hbox'),'references_stable':True,'author_blank':True,'pdf_sha256':hashlib.sha256(Path(stem+'.pdf').read_bytes()).hexdigest()}
 if 'plan'in stem:
  texts=subprocess.check_output(['pdftotext','-layout',stem+'.pdf','-'],text=True).split('\f');normal=[re.sub(r'\s+','',p)for p in texts];selected=[i+1 for i,p in enumerate(normal)if'完全パラメータ'in p];assert selected;row['new_summary_pages']=selected
  for pg in selected:subprocess.run(['pdftoppm','-f',str(pg),'-l',str(pg),'-scale-to','1450','-png','-singlefile',stem+'.pdf','work/4946_resonant_closed_fzero_isomorphism_717_plan_page_'+str(pg)],check=True)
 else:
  first=1170;texts=subprocess.check_output(['pdftotext','-layout','-f',str(first),'-l',str(min(1220,pages)),stem+'.pdf','-'],text=True).split('\f');normal=[re.sub(r'\s+','',p)for p in texts];tag_pages={tag:next(i+first for i,p in enumerate(normal)if tag in p)for tag in tags};row['new_proof_tag_pages']=tag_pages
  if 'notes'in stem:
   selected=list(range(min(tag_pages.values())-1,max(tag_pages.values())+2));row['rendered_notes_pages_covering_entire_new_proof_and_adjacent_pages']=selected
   for pg in selected:subprocess.run(['pdftoppm','-f',str(pg),'-l',str(pg),'-scale-to','1450','-png','-singlefile',stem+'.pdf','work/4946_resonant_closed_fzero_isomorphism_717_notes_page_'+str(pg)],check=True)
 rows.append(row)
assert [r['overfull_hboxes']for r in rows]==[0,3,3];Path('work/4946_resonant_closed_fzero_isomorphism_717_PDF_QA.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(rows,indent=2),flush=True)
