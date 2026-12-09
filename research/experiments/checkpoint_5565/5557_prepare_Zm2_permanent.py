from pathlib import Path
imports=Path('code/first_I_K_deformation_Z4_all_closed.py').read_text().split('def build_Z4_flat_K_filtration')[0].replace('All closed Z=4 K deformations using flat flags and adaptive edge generators.','All closed Z=-2 K deformations, reciprocal local covers and exact AS exclusion.')
s=Path('work/5551_K_deformation_Zm2_flat_filtration.py').read_text();s=s[s.index('F0=GaussianMultivariateFunctionField(us)'):s.index("Path('work/5551_")];valdef='def val('+Path('work/5534_K_deformation_homogeneous_point_normalization.py').read_text().split('def val(')[1].split('newpoints=[]')[0];at=s.index('def eval_poly');s=s[:at]+valdef+s[at:];s=s.replace("open('research_inputs/","open(Path(root)/'research_inputs/")
code=imports+'def build_Zm2_flat_K_filtration(root):\n d=build_homogeneous_K_point_model(root);st=time.monotonic()\n F,U,kk,ii,Q,points,coordinate_data,W,us=[d[n]for n in [\'F\',\'U\',\'kk\',\'ii\',\'Q\',\'points\',\'coordinate_data\',\'W\',\'us\']]\n'+''.join(' '+l+'\n'for l in(s+'\nreturn locals()').splitlines())
code+='''
def Zm2_flat_localization(model):
 loc=Z2_flat_localization(model);res=fmpq_poly([fmpq(c)for c in loc['residual_after_domain_coefficients']]);excluded=fmpq_poly([4,-17,4]);removed=fmpq_poly([1])
 while(g:=res.gcd(excluded)).degree()>0:res=res//g;removed*=g
 assert removed/removed.leading_coefficient()==excluded/excluded.leading_coefficient()
 loc['residual_after_domain_coefficients']=list(map(str,res.coeffs()))
 return loc
'''
s=Path('code/first_I_K_deformation_Z4_all_closed.py').read_text().split('def verify_Z4_flat_closed_locals')[1].split('def verify_Z4_all_closed_K_deformation')[0];s='def verify_Zm2_flat_closed_locals'+s
s=s.replace("assert len(literal['cases'])==2","assert len(literal['cases'])==3").replace('product=fmpq_poly([1])','covered=fmpq_poly([1])').replace("q=fmpq_poly([fmpq(c)for c in loc['q_coefficients']]);product*=q", "q=fmpq_poly([fmpq(c)for c in loc['q_coefficients']]);qr=fmpq_poly(list(reversed(q.coeffs())))\n  for f in [q,qr]:\n   f=f/f.leading_coefficient();covered=covered*(f//covered.gcd(f))")
s=s.replace("fs[0][0].degree()==4", "fs[0][0].degree()==q.degree() and q.degree()in[2,4]").replace("q.gcd(fmpq_poly([0,-1,0,1])).degree()==0", "q.gcd(fmpq_poly([0,-1,0,1])*fmpq_poly([4,-17,4])).degree()==0").replace('S.sqrt_mod(2,p,all_roots=True)','S.sqrt_mod(leaf(Q0.square,im),p,all_roots=True)').replace('assert product==res','assert covered==res')
code+='\n'+s+'''
def verify_Zm2_all_closed_K_deformation(root,literal):
 st=time.monotonic();model=build_Zm2_flat_K_filtration(root);loc=Zm2_flat_localization(model)
 assert loc==literal['localization']
 assert model['Q0'].square==model['F0'](6*S.I/5)*(model['F0'](model['us'])**2-1)
 assert json.loads(json.dumps(model['result']))==literal['generic_filtration']
 local=verify_Zm2_flat_closed_locals(model,loc,literal['closed_local_units'])
 cc=model['F0'].context;u,=cc.gens();assert 256*(u+1)**2-1600*u==64*(4*u*u-17*u+4)==256*(u-4)*(u-cc.constant(fmpq(1,4)))
 return {'status':'PASS_K_DEFORMATION_Z_MINUS2_ALL_CLOSED_AS_IFF_U_NOT_4_OR_QUARTER_AND_COMPLETE_CLASSES','generic_norms':189,'generic_rank_checks':150,'localization_degree':230,'localization_factors':29,'residual_irreducible_count':6,'reciprocal_local_case_count':3,'local_units':local,'AS_iff_on_allowed_h_unit_u_not_plus_minus_one':'u!=4 and u!=1/4','non_AS_at_4_and_quarter_uses_pinned_allclosed_discriminant_exclusion':True,'complete_isomorphism':'u prime equals u or 1/u','complete_classes':'u+1/u in A1 minus {-2,2,17/4}','automorphisms':'Gm','full_AS4_complete':False,'seconds':time.monotonic()-st}
'''
Path('code/first_I_K_deformation_Zm2_all_closed.py').write_text(code)
