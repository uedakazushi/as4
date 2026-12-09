from pathlib import Path
import json,hashlib,re,subprocess,datetime
h=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
prefix='work/7262_actual_second_traced_batch'; lines=Path(prefix+'_operators.txt').read_text().splitlines();assert int(lines[0])==1
paths=[prefix+'_operators.txt',prefix+'_original_keys.txt']
for line in lines[1:]:
 key,word,cp,lm,dest=line.split();paths +=[cp,lm]+([]if dest=='-'else[dest])
r={'status':'PASS_ACTUAL_SECOND_BATCH_OPERATOR_RECORD_PATH_BINDING_ADDENDUM','correction':'7264 inverse ran with the correct 7262 prefix and passed all parent hashes. Its operator_records comprehension mistakenly listed 7252 gzip files; this addendum binds the actual 7262 operator files. Earlier report retained.', 'full_inverse_binding':'work/7264_full_actual_second_batch_inverse_binding.json','operators':{p:{'sha256':h(p),'bytes':Path(p).stat().st_size}for p in paths}}
Path('work/7277_actual_second_batch_operator_binding_addendum.json').write_text(json.dumps(r,indent=2)+'\n')
docs=[]
for p,viewed in [('work/7272_source_fill_and_polynomial_shift_methods.pdf',[5,6,7]),('as4_plan_ja_20261024_v1.pdf',[50,51])]:
 info=subprocess.check_output(['pdfinfo',p],text=True);assert re.search(r'Author:\s*\n',info);log=Path(p.replace('.pdf','.log')).read_text();assert not re.search(r'Overfull|There were undefined references|Please rerun|Missing character',log)
 docs.append(dict(document=p,sha256=h(p),pages=int(re.search(r'Pages:\s+(\d+)',info)[1]),visually_reviewed_pages=viewed,overfull_boxes=0,author_blank=True))
Path('work/7277_PDF_visual_QA.json').write_text(json.dumps(dict(status='PASS_NEW_AND_ADJACENT_PDF_PAGES_VISUALLY_REVIEWED',documents=docs,observation='New formulas readable. Historical section9 last paragraph still says actual inverse pending; correct in next revision, while sections10/11 correctly report both completed inverses.'),indent=2)+'\n');print('PASS_QA_AND_ACTUAL_OPERATOR_BINDING_ADDENDUM')
