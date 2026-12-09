from pathlib import Path
import json,hashlib,shutil,datetime
slug='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_auxiliary_ramification_AS_open';base='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_';parent=base+'finite_open_and_closed_constructed_geometry';d=json.load(open('research_inputs/'+parent+'.json'));old=[tuple(x)for x in d['expected_n_factor_coefficients']]
req=json.load(open('work/4047_t_axis_required_norms.json'))
from flint import fmpq
import math
required={tuple(cs)for cs in req['irreducible_factors'].values()};removed=set(old)-required;assert len(removed)==1;idx=old.index(next(iter(removed)));keys=d['n_factor_to_u_factor_keys'][idx];assert len(keys)==1;auxidx=d['u_factor_keys'].index(keys[0]);g=d['u_factor_coefficients'][auxidx];assert len(g)==9
co=[fmpq(c)for c in g];den=1
for c in co:den=math.lcm(den,int(c.denominator))
zz=[int(c.numerator)*(den//int(c.denominator))for c in co];content=math.gcd(*zz);zz=[c//content for c in zz]
if zz[-1]<0:zz=[-c for c in zz]
inp={'scope':'Improved common closed AS open with15u exclusion factors, plus complete AS classification at all roots of removed irreducibledegree8u factor; otherfiniteASsufficiencyopen','auxiliary_u_polynomial_coefficients':g,'auxiliary_u_primitive_integer_coefficients':zz}
paths={'parent_verifier':'code/verify_'+parent+'.py','parent_input':'research_inputs/'+parent+'.json','parent_certificate':'certificates/'+parent+'_certificate.json','parent_literal':'certificates/'+parent+'_literal.json.gz','parent_proof':'research/proofs/'+parent.upper()+'.tex','recognition_proof':'research/proofs/'+(base+'all_closed_AS_model_recognition').upper()+'.tex','recognition_certificate':'certificates/'+base+'all_closed_AS_model_recognition_certificate.json','arithmetic_helper':'code/exact_gaussian_multivariate_function.py','filtration_helper':'code/apolar_native_quadratic_filtration.py'}
inp['pinned_paths']=list(paths)
for key,path in paths.items():inp[key]=path;inp[key+'_sha256']=hashlib.sha256(Path(path).read_bytes()).hexdigest()
Path('research_inputs',slug+'.json').write_text(json.dumps(inp,indent=2)+'\n');s=Path('work/4109_auxiliary_ramification_open.py').read_text();s=s.replace("assert gaux.gcd(gaux.derivative()).degree()==0","primitive=fmpq_poly(inp['auxiliary_u_primitive_integer_coefficients']);assert primitive/primitive[primitive.degree()]==gaux\nassert gaux.gcd(gaux.derivative()).degree()==0");Path('code','verify_'+slug+'.py').write_text(s)
s=Path('.git/logs/refs/remotes/origin/main').read_text().splitlines()[-1].split('\t')[0];sha=s.split()[1];ts=int(s.rsplit(' ',2)[1]);at=datetime.datetime.fromtimestamp(ts,datetime.timezone.utc).isoformat().replace('+00:00','Z');p=Path('research/STATE.json');state=json.loads(p.read_text());state['last_checkpoint']['last_successful_push_at_utc']=at;state['migration_status']['remote_push']='success_main_'+sha[:8]+'_verified_'+at;p.write_text(json.dumps(state,ensure_ascii=False,indent=2)+'\n');print('ACTUAL_PUSH',sha,at);print('REMOVED_U_POLYNOMIAL_ZZ_COEFFICIENTS',zz)
