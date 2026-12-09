from pathlib import Path
from flint import fmpq
import json,hashlib,datetime
base='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_'
slugs=['tau2_all_closed_AS_exclusion','kplusone_curve_all_closed_exclusion','H_reflection_transport','ktwo_all_closed_AS_exclusion','ktwo_reflection_transport','r2_all_closed_AS_exclusion'];parents={};pins={}
def sha(p):
 with Path(p).open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
for suffix in slugs:
 ip=Path('research_inputs')/(base+suffix+'.json');cp=Path('certificates')/(base+suffix+'_certificate.json');i=json.loads(ip.read_text());c=json.loads(cp.read_text());assert c['input_sha256']==sha(ip)
 for path,h in i['pinned_sha256'].items():assert sha(path)==h,('PARENT_PIN_CHANGED',path);pins[path]=h
 parents[suffix]=dict(input=str(ip),input_sha256=sha(ip),certificate=str(cp),certificate_sha256=sha(cp),status=c['status'],pinned_files=c['pinned_files'])
r2=json.load(open(parents['r2_all_closed_AS_exclusion']['certificate']));assert r2['all_closed_x5_y17over4_curve_AS_absence']and r2['actual_normalizer_orbit_six_coefficient_curves_AS_absence']and r2['both_Nakayama_signs']
invariants=[]
for k in [fmpq(8),fmpq(1,8)]:
 x3=(k+2)**3/k;y3=(2*k+1)**3/k**2;xy=(k+2)*(2*k+1)/k
 assert xy==fmpq(85,4)and{x3,y3}=={fmpq(125),fmpq(4913,64)}
 invariants.append(dict(kappa=str(k),x_cubed=str(x3),y_cubed=str(y3),xy=str(xy),all_three_r_roots_have_same_invariants=True))
factors=['k','tau','tau-2','tau-4','k^2-k*tau+2*k+1','k-1','k+1','(k+5)*tau-6*k+6','(5*k+1)*tau+6*k-6','k-2','2*k-1','k-8','8*k-1']
r=dict(status='PASS_EXACT_KNOWN_AS_UNIT_INVENTORY_PARENT_BINDINGS_AND_R2_NORMALIZER_ORBIT_INVARIANTS',time_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),declared_base='k*tau*(k^2-1)*(tau-4)!=0',scope='Necessary coefficient units ONLY under a hypothetical AS candidate in the original double-root selected-Punit/rank6 chart on the declared base. No L/flat-six assumption. No full coefficient-plane exclusion.',unit_factors=factors,parent_bindings=parents,unique_parent_pin_paths_checked=len(pins),additional_r2_orbit_invariants=invariants,additional_units_from_formal765=['k-8','8*k-1'],tau4_handling='Formal765 assumes tau!=4, already part of declared base; formal777 also excludes tau4.',kappa_two_and_half_units_from_formal783_787=['k-2','2*k-1'],unknown_examples_not_inverted=['k+5','k+2','2*k+1'],no_parent_wrapper_rerun_or_certificate_overwritten=True,formal_claim_count_unchanged=787,full_AS4_complete=False)
Path('work/6796_known_AS_coefficient_unit_inventory.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],len(factors),'units',len(pins),'bound parent pin paths')
