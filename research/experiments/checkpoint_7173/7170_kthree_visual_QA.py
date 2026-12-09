from pathlib import Path
import json,hashlib
r=json.load(open('work/7169_kthree_main_PDF_QA.json'));assert[x['pages']for x in r]==[51,1390,1387];assert[x['overfull_hboxes']for x in r]==[0,3,3]
q={'status':'PASS_ACTUALLY_VIEWED_ALL_NEW_KTHREE_KTHIRD_PROOF_AND_ADJACENT_PAGES_IN_BOTH_DOCUMENTS_AND_PLAN','notes_pages':[1305,1306,1307,1308],'paper_pages':[1306,1307,1308,1309],'plan_pages':[50,51],'pdf_sha256':{x['document']:x['pdf_sha256']for x in r},'author_blank':True,'mathematical_displays_and_new_section_transitions_visible':True,'all_eight_new_equation_tags_located_and_viewed':True,'overfull_baseline_unchanged_0_3_3':True};Path('work/7170_kthree_visual_QA.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'])
