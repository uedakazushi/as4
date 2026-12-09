from pathlib import Path
import subprocess,json,re
R=[]
for file,pages in [('work/7617_global_degree6_complete22_and_small_coefficient208_methods.pdf',[25,26]),('as4_plan_ja_20261024_v1.pdf',[51,52])]:
 info=subprocess.run(['pdfinfo',file],check=True,stdout=subprocess.PIPE,text=True).stdout;count=int(re.search(r'^Pages:[ \t]+(\d+)',info,re.M)[1]);author=re.search(r'^Author:[ \t]*(.*)$',info,re.M);assert author is None or not author[1].strip();prefix=f'/tmp/as4-research/7617_final_QA_{Path(file).stem}'
 subprocess.run(['pdftoppm','-f',str(pages[0]),'-l',str(pages[-1]),'-scale-to','1400','-png',file,prefix],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE);R.append(dict(file=file,pages=count,blank_author=True,rendered=pages,prefix=prefix))
for file in ['work/7617_global_degree6_complete22_and_small_coefficient208_methods.log','as4_plan_ja_20261024_v1.log']:
 s=Path(file).read_text();assert not any(a in s for a in ['Overfull','Undefined control sequence','LaTeX Error','Missing character','undefined references'])
Path('work/7617_PDF_render_and_log_QA.json').write_text(json.dumps(dict(status='PASS_TWO_PASS_LUALATEX_BLANK_AUTHOR_NO_OVERFULL_UNDEFINED_OR_MISSING_GLYPH_FINAL_ADJACENT_PAGES_RENDERED',documents=R,main_plan_first_layout_orphan_last_line_corrected_by_shortening_repeated_historical_details=True),indent=2)+'\n');print(R)
