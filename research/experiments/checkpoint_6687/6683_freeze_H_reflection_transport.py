from pathlib import Path
import hashlib,json,shutil
def sha(p):
 with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
base='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_H_all_closed_AS_exclusion';slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_H_reflection_transport'
ip=Path('research_inputs',base+'.json');cp=Path('certificates',base+'_certificate.json');parent=json.load(open(cp));assert parent['status']=='PASS_ALL_CLOSED_ORIGINAL_H_CURVE_PUNIT_RANK6_CANDIDATES_NON_AS_WITHOUT_L_OR_FLAT_SIX_ASSUMPTIONS'and parent['input_sha256']==sha(ip)
inp=json.load(open(ip));pins=dict(inp['pinned_sha256']);pins[str(ip)]=sha(ip);pins[str(cp)]=sha(cp)
dest=Path('research/experiments/checkpoint_6683');dest.mkdir(exist_ok=True)
source=dest/'6680_original_reflection_full_transport.py';shutil.copy2('work/6680_original_reflection_full_transport.py',source);pins[str(source)]=sha(source)
wrapper='code/verify_'+slug+'.py';pins[wrapper]=sha(wrapper)
for p,h in pins.items():assert sha(p)==h,('PIN_MISMATCH',p)
r={'schema_version':1,'scope':'All original first-I double-root globalN/selectedPunit/rank6 AS candidates excluded on BOTH coefficient curves (k+5)*tau-6*k+6=0 and (5*k+1)*tau+6*k-6=0, for every closed S=k*tau*(k^2-1)*(tau-4) nonzero, all r/T roots and both Nakayama signs. L and flat-six containment are proved, not assumed. The H theorem is transported by the actual generator reversal and full original frame/C/P identities.','H_input':str(ip),'H_certificate':str(cp),'transport_source':str(source),'pinned_sha256':pins,'limitations':['Only the two specified coefficient curves and original selected-Punit/rank6 chart are covered.','Other coefficients and Pzero charts, full AS4, independent audit and novelty remain open.','The completed original H proof is a frozen parent theorem; this verifier checks its binding and independently replays exact original generator transport and a real nonselected-C-component negative.']}
Path('research_inputs',slug+'.json').write_text(json.dumps(r,ensure_ascii=False,indent=2)+'\n');print('FROZEN_ORIGINAL_H_REFLECTION_INPUT',len(pins),flush=True)
