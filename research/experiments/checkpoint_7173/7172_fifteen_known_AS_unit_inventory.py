from pathlib import Path
from zoneinfo import ZoneInfo
import json,hashlib,datetime
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
sha=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest();old=json.load(open('work/6796_known_AS_coefficient_unit_inventory.json'));parents={};pins={}
for key,prior in old['parent_bindings'].items():
 ip=prior['input'];cp=prior['certificate'];assert sha(ip)==prior['input_sha256']and sha(cp)==prior['certificate_sha256'];i=json.load(open(ip));c=json.load(open(cp));assert c['input_sha256']==sha(ip)
 for path,h in i['pinned_sha256'].items():assert sha(path)==h;assert path not in pins or pins[path]==h;pins[path]=h
 parents[key]=prior
slug='scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_kthree_all_closed_AS_exclusion';ip='research_inputs/'+slug+'.json';cp='certificates/'+slug+'_certificate.json';i=json.load(open(ip));c=json.load(open(cp));assert c['status']=='PASS_ALL_CLOSED_ORIGINAL_KAPPA3_AND_RECIPROCAL_KAPPA_THIRD_PUNIT_RANK6_CANDIDATES_NON_AS'and c['input_sha256']==sha(ip)
assert len(json.load(open('research/CLAIMS.json'))['claims'])==788
for path,h in i['pinned_sha256'].items():assert sha(path)==h;assert path not in pins or pins[path]==h;pins[path]=h
parents['kthree_and_kthird_all_closed']={'input':ip,'input_sha256':sha(ip),'certificate':cp,'certificate_sha256':sha(cp),'status':c['status'],'pinned_files':c['pinned_files']};factors=old['unit_factors']+['k-3','3*k-1'];pc=fmpq_mpoly_ctx.get(('k','tau'));parsed=[fmpq_mpoly(x,pc)for x in factors];monic=[]
for p in parsed:
 coeff,fs=p.factor();assert len(fs)==1 and fs[0][1]==1;monic.append(str(p/p.leading_coefficient()))
assert len(set(monic))==len(monic)==15
for k in[fmpq(8),fmpq(1,8)]:assert(k+2)*(2*k+1)/k==fmpq(85,4)and{(k+2)**3/k,(2*k+1)**3/k**2}=={fmpq(125),fmpq(4913,64)}
r={'status':'PASS_FIFTEEN_EXACT_KNOWN_AS_UNITS_FROZEN_PARENTS_AND_FORMAL788_ALL_CLOSED_KTHREE_RECIPROCAL_THEOREM_BOUND','at_jst':datetime.datetime.now(datetime.timezone.utc).astimezone(ZoneInfo('Asia/Tokyo')).isoformat(),'formal_claim_count':788,'declared_base':old['declared_base'],'scope':'Only under hypothetical AS in SAME original firstI double-root globalN/selectedPunit/rank6 chart on declaredbase. No L/B/flat6 assumed. Not an exclusion of the remaining plane or otherPzero charts.','unit_factors':factors,'each_factor_QQ_primitive_irreducible_up_to_nonzero_QQ_scalar_and_pairwise_nonassociate':True,'parent_bindings':parents,'unique_parent_pin_paths_checked':len(pins),'additional_units_from_formal788':['k-3','3*k-1'],'old_r2_orbit_invariants_rechecked':True,'unknown_examples_not_inverted':['k+5','k+2','2*k+1'],'no_parent_wrapper_rerun_or_certificate_overwritten':True,'full_AS4_complete':False};Path('work/7172_fifteen_known_AS_unit_inventory.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],len(pins))
