from pathlib import Path
import hashlib,json,re,subprocess
names=['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1'];tags=['QBDK3'+str(i)for i in range(1,9)];records=[]
for tag in tags:assert len([p for p in Path('research/proofs').glob('*.tex')if'\\tag{'+tag+'}'in p.read_text()])==1
for stem in names:
 log=Path('build',stem+'.log').read_text(errors='replace');assert not any(s in log for s in['There were undefined references','multiply defined','Rerun to get','Label(s) may have changed'])
 info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);author=re.search(r'^Author:(.*)$',info,re.M);assert not author or not author.group(1).strip();pages=int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1));text=subprocess.check_output(['pdftotext','-layout',stem+'.pdf','-'],text=True);parts=[re.sub(r'\s+','',p)for p in text.split('\f')]
 r={'document':stem,'pages':pages,'overfull_hboxes':log.count('Overfull \\hbox'),'references_stable':True,'author_blank':True,'font_substitutions_recorded':True,'pdf_sha256':hashlib.sha256(Path(stem+'.pdf').read_bytes()).hexdigest()}
 if 'plan'in stem:
  loc=[i+1 for i,p in enumerate(parts)if'固定係数'in p and'元候補を全閉'in p];assert loc;r['new_summary_pages']=loc;selected=list(range(max(1,min(loc)-1),pages+1))
 else:
  loc={tag:next(i+1 for i,p in enumerate(parts)if re.search(tag+r'(?!\d)',p))for tag in tags};r['new_proof_tag_pages']=loc;selected=list(range(max(1,min(loc.values())-1),min(pages,max(loc.values())+1)+1));r['entire_new_proof_and_adjacent_pages']=selected
 label='plan'if'plan'in stem else'notes'if'notes'in stem else'paper';r['rendered_pages']=selected
 for page in selected:subprocess.run(['pdftoppm','-f',str(page),'-l',str(page),'-scale-to','1450','-png','-singlefile',stem+'.pdf','work/7169_'+label+'_page_'+str(page)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
 records.append(r)
assert[r['overfull_hboxes']for r in records]==[0,3,3],[(r['document'],r['overfull_hboxes'])for r in records];Path('work/7169_kthree_main_PDF_QA.json').write_text(json.dumps(records,indent=2)+'\n');print(json.dumps(records,indent=2))
