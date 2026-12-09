from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('k',));records=[];original=json.load(open('work/6075_resonant_double_curve_model.json'))
items=[('construction_L_parent767_D'+str(r['target']),r['specialized_denominator_nonzero'])for r in original['parent767_two_denominators_specialize_nonzero']]
five=json.load(open('work/6085_five_resonant_curve_linear_necessities.json'))
for r in five['five_linear_forms']:items.append(('five_linear_pivot_'+str(r['dependent_w_index']),r['primitive_polynomial_linear_coefficients'][r['dependent_w_index']]))
for i,r in enumerate(json.load(open('work/6087_native_further_linear_memberships.json'))['identities']):items.append(('further_P_linear_D'+str(i),r['denominator']))
for name,text in items:
 p=fmpq_mpoly(text,pc);c,fs=p.factor();q=pc.constant(c)
 for f,e in fs:q*=f**e
 assert q==p;row={'name':name,'factors':[[str(f),e]for f,e in fs],'coefficient':str(c)};records.append(row);print(name,[(int(f.degrees()[0]),e)for f,e in fs],'seconds',time.monotonic()-start,flush=True)
report={'status':'EXACT_PARTIAL_COEFFICIENT_EXCEPTION_FACTOR_INVENTORY_NOT_ALL_PROOF_DENOMINATORS_OR_EXCEPTION_CLASSIFICATION','coefficient_field':'QQ(k)','records':records,'seconds':time.monotonic()-start,'scope':'Partialinventoryonly; notallinvertedfactors. Noallclosedextension oractualASexceptionclaim.'};Path('work/6092_kplusone_closed_exception_factor_inventory.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
