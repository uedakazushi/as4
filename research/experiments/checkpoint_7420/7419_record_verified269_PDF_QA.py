from pathlib import Path
import hashlib,re,json,subprocess
records=[]
for p,pages,viewed in [('as4_plan_ja_20261024_v1.pdf',51,[50,51]),('work/7418_verified269_and_further_cubic_methods.pdf',14,[13,14])]:
 log=Path(p.replace('.pdf','.log')).read_text();assert not re.search('Overfull|There were undefined references|Please rerun|Missing character',log);info=subprocess.check_output(['pdfinfo',p],text=True);assert re.search(r'Author:\s*\n',info)and int(re.search(r'Pages:\s+(\d+)',info).group(1))==pages;records.append(dict(document=p,pages=pages,viewed_pages=viewed,sha256=hashlib.file_digest(open(p,'rb'),'sha256').hexdigest(),overfull_boxes=0,author_blank=True))
Path('work/7419_verified269_plan_method_PDF_QA.json').write_text(json.dumps(dict(status='PASS_CURRENT_PLAN_AND_METHOD_NEW_ADJACENT_PAGES_VISUALLY_REVIEWED',documents=records,notes_paper_unchanged=True),indent=2)+'\n')
