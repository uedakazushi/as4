from pathlib import Path
import re,json,subprocess,hashlib
names=['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1'];tags=['QBDOR'+str(i)for i in range(1,7)];records=[]
for tag in tags:assert len([p for p in Path('research/proofs').glob('*.tex')if'\\tag{'+tag+'}'in p.read_text()])==1
for stem in names:
 log=Path('build',stem+'.log').read_text(errors='replace');assert not any(t in log for t in ['There were undefined references','multiply defined','Rerun to get','Label(s) may have changed'])
 info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);assert not re.search(r'^Author:(.*)$',info,re.M).group(1).strip();pages=int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1));r={'document':stem,'pages':pages,'overfull_hboxes':log.count('Overfull \\hbox'),'references_stable':True,'author_blank':True,'pdf_sha256':hashlib.sha256(Path(stem+'.pdf').read_bytes()).hexdigest()}
 text=subprocess.check_output(['pdftotext','-layout',stem+'.pdf','-'],text=True);parts=[re.sub(r'\s+','',s)for s in text.split('\f')]
 if 'plan'in stem:
  selected=[i+1 for i,p in enumerate(parts)if'二重根の幾何学的一般点で元候補を四点に確定'in p];assert selected;r['new_summary_pages']=selected;selected=sorted(set(selected+[i-1 for i in selected if i>1]))
 else:
  loc={tag:next(i+1 for i,p in enumerate(parts)if tag in p)for tag in tags};r['new_proof_tag_pages']=loc
  selected=[]
  if 'notes'in stem:
   end=next(i+1 for i,p in enumerate(parts)if i+1>=max(loc.values())and'第一形式の十五二次必要式と所属式の次数上限'in p);selected=list(range(min(loc.values())-1,end+2));r['entire_new_proof_and_adjacent_pages']=selected
 for pg in selected:subprocess.run(['pdftoppm','-f',str(pg),'-l',str(pg),'-scale-to','1450','-png','-singlefile',stem+'.pdf','work/6065_'+('plan'if'plan'in stem else'notes')+'_page_'+str(pg)],check=True)
 records.append(r)
assert [r['overfull_hboxes']for r in records]==[0,3,3];Path('work/6065_generic_original_PDF_QA.json').write_text(json.dumps(records,indent=2)+'\n');print(json.dumps(records,indent=2),flush=True)
