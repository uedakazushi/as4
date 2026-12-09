from pathlib import Path
import sys,json,hashlib,datetime
assert all('BUILT: '+name+'.pdf' in Path('work/4901_resonant_full_isomorphism_713_PDF_build.txt').read_text()for name in ['as4_plan_ja_20261024_v1','as4_notes_ja_20261024_v1','as4_paper_ja_20261024_v1'])
p=Path('as4_plan_ja_20261024_v1.tex');source=p.read_text();bad=chr(9)+'imes';assert source.count(bad)==1;before=hashlib.sha256(p.read_bytes()).hexdigest();p.write_text(source.replace(bad,chr(92)+'times',1));assert bad not in p.read_text()
others=['as4_notes_ja_20261024_v1.pdf','as4_paper_ja_20261024_v1.pdf'];pinned={name:hashlib.sha256(Path(name).read_bytes()).hexdigest()for name in others};sys.path.insert(0,str(Path('code').resolve()));import build_pdfs
build_pdfs.DOCUMENTS=('as4_plan_ja_20261024_v1',);build_pdfs.main()
assert all(hashlib.sha256(Path(name).read_bytes()).hexdigest()==sha for name,sha in pinned.items())
report={'status':'PASS_PLAN_ONLY_LATEX_TIMES_ESCAPE_CORRECTED_AND_REBUILT_AFTER_FULL_PIPELINE_COMPLETE','timestamp':datetime.datetime.now(datetime.timezone.utc).isoformat(),'plan_source_before_sha256':before,'plan_source_after_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'notes_and_paper_PDFs_unchanged':pinned,'proof_or_native_input_changed':False};Path('work/4902_plan_only_escape_rebuild_verified.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)
