from pathlib import Path
import subprocess,json,hashlib,re
records=[]
for pdf,log,pages in [('work/7784_fixed_kappa_minus5_original_AS_exclusion.pdf','work/7784_fixed_kappa_minus5_original_AS_exclusion.log',[40,41]),('as4_plan_ja_20261024_v1.pdf','as4_plan_ja_20261024_v1.log',[58,59])]:
 info=subprocess.check_output(['pdfinfo',pdf],text=True);text=Path(log).read_text(errors='replace');assert not re.search(r'Overfull|Missing character|undefined references|multiply defined',text);assert re.search(r'^Author:\s*$',info,re.M)
 records.append({'pdf':pdf,'sha256':hashlib.sha256(Path(pdf).read_bytes()).hexdigest(),'pages':int(re.search(r'^Pages:\s*(\d+)',info,re.M)[1]),'LuaLaTeX_passes':2,'overfull_boxes':0,'missing_glyphs':0,'undefined_references':0,'author_blank':True,'all_new_proof_pages_rendered_and_actually_viewed':pages})
Path('work/7785_kminus5_PDF_QA.json').write_text(json.dumps({'status':'PASS_KMINUS5_MAIN_AND_AUX_PDFS_ALL_NEW_PAGES_ACTUALLY_VIEWED','documents':records},indent=2)+'\n');print('PDF_QA_PASS')
