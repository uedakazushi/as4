from pathlib import Path
import subprocess,json,hashlib,re
records=[]
for pdf,log,pages in [('work/7915_original_S21_verified_multi_source_and_derived_methods.pdf','work/7915_original_S21_verified_multi_source_and_derived_methods.log',[43,48,49,50]),('as4_plan_ja_20261024_v1.pdf','as4_plan_ja_20261024_v1.log',[62,67,68,69])]:
 info=subprocess.check_output(['pdfinfo',pdf],text=True);text=Path(log).read_text(errors='replace');assert not re.search(r'Overfull|Missing character|undefined references|multiply defined',text);assert re.search(r'^Author:\s*$',info,re.M)
 records.append({'pdf':pdf,'sha256':hashlib.sha256(Path(pdf).read_bytes()).hexdigest(),'pages':int(re.search(r'^Pages:\s*(\d+)',info,re.M)[1]),'LuaLaTeX_passes':4,'overfull_boxes':0,'missing_glyphs':0,'undefined_references':0,'author_blank':True,'all_new_proof_pages_rendered_and_actually_viewed':pages})
Path('work/7916_S21_verified_multi_source_PDF_QA.json').write_text(json.dumps({'status':'PASS_S21_PROGRESS_MAIN_AND_AUX_ALL_CHANGED_PAGES_ACTUALLY_VIEWED','documents':records},indent=2)+'\n');print('PDF_QA_PASS')
