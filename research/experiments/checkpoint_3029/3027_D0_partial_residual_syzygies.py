from pathlib import Path
prefix=Path('work/3025_D0_univariate_unit_module.py').read_text().split("with gzip.open('work/2979_native_basis609.binary.gz'")[0]
exec(compile(prefix,'D0_univariate_arithmetic','exec'))
import hashlib
ip=Path('work/3025_D0_exact_P_linear_targets.json');data=json.loads(ip.read_text());residuals=[decode(r['residual'])for r in data['targets']];forms=[fmpq_mpoly(r['form'],ctx)for r in data['targets']];base=next((i for i,r in enumerate(residuals)if r),None);relations=[]
if base is not None:
 R=residuals[base];m=next(iter(R.groups()));c0=R.coefficient(m)
 for i,r in enumerate(residuals):
  if i==base:continue
  ci=r.coefficient(m);cross=c0*r-ci*R
  if cross:
   print('D0_RESIDUAL_NOT_PROPORTIONAL',base,i,len(cross.p),flush=True);continue
  x=min(c0.x,ci.x);loc=min(c0.loc[0],ci.loc[0]);A=c0.p*g[-2]**(c0.x-x)*(g[-2]-2)**(c0.loc[0]-loc);B=ci.p*g[-2]**(ci.x-x)*(g[-2]-2)**(ci.loc[0]-loc);h=A.gcd(B);AA=A//h;BB=B//h;assert not(Laurent(AA)*r-Laurent(BB)*R);L=AA*forms[i]-BB*forms[base];assert L and all(sum(mm[:12])==1 for mm in L.monoms());co=L.leading_coefficient();L=L/co;AA=AA/co;BB=BB/co;relations.append({'target_indices':[i,base],'polynomial_coefficients':[str(AA),str(-BB)],'linear_form':str(L),'parameter_gcd_removed_after_exact_residual_kernel_identity':str(h),'residual_kernel_identity':True});print('EXACT_D0_PARTIAL_MODULE_LINEAR_NECESSITY',i,base,'terms',len(L),'form',str(L),flush=True)
else:
 for i,L in enumerate(forms):relations.append({'target_indices':[i],'polynomial_coefficients':['1'],'linear_form':str(L),'residual_kernel_identity':True})
report={'status':'EXACT_D0_PARTIAL_UNIT_MODULE_RESIDUAL_LINEAR_RELATIONS','scope':'These are exact syzygies of previously computed residuals; complete original necessity replay remains to be done before a permanent theorem.','base_units':['xi','xi-2'],'target_input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'basis_count':data['basis_count'],'relations':relations};Path('work/3027_D0_partial_residual_syzygies.json').write_text(json.dumps(report,indent=2)+'\n')
