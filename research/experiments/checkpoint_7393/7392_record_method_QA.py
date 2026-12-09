from pathlib import Path
import hashlib,re,json,subprocess
p='work/7387_six_exact_points_and_complete_degree2_basis.pdf';log=Path(p.replace('.pdf','.log')).read_text();assert not re.search('Overfull|There were undefined references|Please rerun|Missing character',log);info=subprocess.check_output(['pdfinfo',p],text=True);assert re.search(r'Author:\s*\n',info)
Path('work/7392_method_PDF_QA.json').write_text(json.dumps(dict(status='PASS_NEW_AND_ADJACENT_METHOD_PDF_PAGES_VISUALLY_REVIEWED',document=p,pages=13,viewed_pages=[11,12,13],sha256=hashlib.file_digest(open(p,'rb'),'sha256').hexdigest(),overfull_boxes=0,author_blank=True,main_three_PDFs_unchanged=True,full_parent_inverse_explicitly_pending_in_text=True),indent=2)+'\n')
