from pathlib import Path
import json,hashlib
slug='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_effective_closed_constructed_AS_open';parent='scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_constructed_Koszul';pins={'parent_input':'research_inputs/'+parent+'.json','parent_verifier':'code/verify_'+parent+'.py','parent_certificate':'certificates/'+parent+'_certificate.json','parent_proof':'research/proofs/'+parent.upper()+'.tex','inventory_helper':'code/xy_one_closed_Koszul_inventory.py','n_factor_data':'research_inputs/'+slug+'_n_factors.json','q_factor_data':'research_inputs/'+slug+'_q_factors.json'}
Path(pins['n_factor_data']).write_bytes(Path('work/4238_xy_one_closed_open_n_inventory.json').read_bytes());Path(pins['q_factor_data']).write_bytes(Path('work/4240_xy_one_closed_open_q_inventory.json').read_bytes());inp={'scope':'All closed xy=1,t=0 with explicit Omega(x^3)!=0: constructed Punit locus eight reduced Koszul AS points, four constructed classes per fixed projection/Nak sign, AutGm. No ambient candidate exhaustion.','expected_n_factor_counts':[16,19],'expected_n_squarefree_degrees':[172,223],'expected_q_factor_count':27,'expected_Omega_degree':128,'nonzero_test_point':2,'pinned_paths':list(pins)}
for k,p in pins.items():inp[k]=p;inp[k+'_sha256']=hashlib.sha256(Path(p).read_bytes()).hexdigest()
Path('research_inputs/'+slug+'.json').write_text(json.dumps(inp,ensure_ascii=False,indent=2)+'\n')
# Reuse the exact resultant descent algorithm without experiment file reads/writes.
s=Path('work/4240_xy_one_closed_open_q_inventory.py').read_text();s=s[s.index('n,m,Z,q='):s.index("Path('work/4240_xy_one_closed_open_q_inventory.json')")];s=s.replace("data=json.load(open('work/4238_xy_one_closed_open_n_inventory.json'))","data=actual");s=s[:s.index("out={'status'")];s+='\nreturn {\'factors\':factors,\'maps\':records,\'degree\':degree,\'point\':point,\'value\':str(Omega(point))}\n'
import textwrap
head='''"""Exact finite closed coefficient open from 394 original filtration inverse norms."""
from pathlib import Path
import json,hashlib,time,sys,math,functools
import sympy as sp
from flint import fmpq_poly,fmpq
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from xy_one_closed_Koszul_inventory import derive_n_inventory
SLUG='''+repr(slug)+'''
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
assert json.loads((ROOT/inp['parent_certificate']).read_text())['status']=='PASS_GENERIC_XY_ONE_EIGHT_CONSTRUCTED_KOSZUL_AS_POINTS'
actual=derive_n_inventory(ROOT/inp['parent_verifier']);expected=json.loads((ROOT/inp['n_factor_data']).read_text())
assert [r['factor_count']for r in actual['records']]==[16,19]
assert [r['total_squarefree_degree']for r in actual['records']]==[172,223]
for a,b in zip(actual['records'],expected['records']):
 assert a['branch']==b['branch'] and a['inverse_norms_checked']==b['inverse_norms_checked']==197
 assert sorted(v['polynomial']for v in a['factors'])==sorted(v['polynomial']for v in b['factors'])
def descend():
 st=time.monotonic()
'''
end='''
r=descend();expectedq=json.loads((ROOT/inp['q_factor_data']).read_text());assert r['factors']==expectedq['factors'] and r['maps']==expectedq['n_to_q_factor_maps'];assert len(r['factors'])==27 and r['degree']==128 and r['point']==2 and r['value']==expectedq['nonzero_test_value']
report={'status':'PASS_EFFECTIVE_ALL_CLOSED_XY_ONE_CONSTRUCTED_AS_OPEN','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'n_factor_counts':[16,19],'n_squarefree_degrees':[172,223],'inverse_norms_checked':394,'all_source_and_point_coefficients_regular_on_declared_open':True,'q_factor_count':27,'Omega_degree':128,'Omega_nonzero_at':2,'Omega_value_at_2':r['value'],'all_resultant_maps_verified':35,'constructed_Punit_points':8,'constructed_classes_per_Nak_sign':4,'graded_automorphism_group':'Gm','auxiliary_quadratic_discriminant_not_inverted':True,'ambient_exhaustion_proved':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
'''
Path('code/verify_'+slug+'.py').write_text(head+textwrap.indent(s,' ')+end)
