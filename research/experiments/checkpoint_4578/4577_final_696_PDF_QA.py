from pathlib import Path
import re,json,subprocess,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_discriminant_all_closed_AS_exclusion';cert=json.load(open('certificates/'+slug+'_certificate.json'));assert cert['status']=='PASS_ALLCLOSED_CUBIC_DISCRIMINANT_NO_TARGET_AS_REGULAR_ALGEBRAS';assert cert['input_sha256']==hashlib.sha256(Path('research_inputs/'+slug+'.json').read_bytes()).hexdigest();assert '二次以上の斉次式で生成され' in Path('research/proofs/'+slug.upper()+'.tex').read_text();assert Path('work/4572_changed_PDFs.txt').read_text().count('BUILT_WITH_EXPLICIT_LEMMA_HYPOTHESIS')==2
rows=[]
for stem in ['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1']:
 log=Path('build/'+stem+'.log').read_text(errors='replace');assert not any(x in log for x in ['There were undefined references','multiply defined','Rerun to get','Label(s) may have changed']);info=subprocess.check_output(['pdfinfo',stem+'.pdf'],text=True);author=re.search(r'^Author:(.*)$',info,re.M);assert author and not author.group(1).strip();r={'document':stem,'pages':int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1)),'overfull_hboxes':log.count('Overfull \\hbox'),'references_stable':True,'author_blank':True,'pdf_sha256':hashlib.sha256(Path(stem+'.pdf').read_bytes()).hexdigest()}
 if 'plan'not in stem:
  txt=subprocess.check_output(['pdftotext','-layout','-f','1140','-l','1180',stem+'.pdf','-'],text=True);pages=txt.split('\f');r['proof_pages']={tag:next(j+1140 for j,p in enumerate(pages)if tag in re.sub(r'\s+','',p))for tag in ['QBGIDACX'+str(j)for j in range(1,9)]}
  if 'notes'in stem:
   assert '二次以上' in txt.replace(' ','')
   for pg in [1155,1156,1157,1158]:subprocess.run(['pdftoppm','-f',str(pg),'-l',str(pg),'-scale-to','1450','-png','-singlefile',stem+'.pdf','work/4577_final_696_page_'+str(pg)],check=True)
 rows.append(r)
assert [r['pages']for r in rows]==[43,1240,1237];assert [r['overfull_hboxes']for r in rows]==[0,3,3];Path('work/4577_final_696_PDF_QA.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows)
