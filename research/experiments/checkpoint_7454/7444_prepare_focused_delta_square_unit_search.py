from pathlib import Path
import json,hashlib
D=json.load(open('work/7430_actual262_source_ideal_pool.json'));selected=[x for x in D['pools']if x['row']==8858374144];assert len(selected)==1;D['pools']=selected;D['selection_view']=True;D['source_pool_sha256']=hashlib.file_digest(open('work/7430_actual262_source_ideal_pool.json','rb'),'sha256').hexdigest();Path('work/7444_delta_square_selected_pool.json').write_text(json.dumps(D,indent=2)+'\n')
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);Path('work/7444_delta_square_target.json').write_text(json.dumps([str(sf[4]**2)],indent=2)+'\n')
s=Path('work/7442_expanded_known_unit_product_Macaulay_search.py').read_text().replace('for degree in range(4):', 'for degree in range(int(sys.argv[5])+1 if len(sys.argv)>5 else 4):');Path('work/7444_focused_known_unit_target_Macaulay_search.py').write_text(s)
