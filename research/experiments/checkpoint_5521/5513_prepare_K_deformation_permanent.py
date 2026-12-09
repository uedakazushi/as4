from pathlib import Path
source=Path('work/5504_reparametrized_K_deformation_model.py').read_text().split("out={'status'")[0]
source=source.replace("open('research_inputs/","open(Path(root)/'research_inputs/")
source=source.replace(";hs,zs=", ";hs,zs=")
seed=Path('work/5505_K_deformation_seed_and_recovery.py').read_text().split('from first_I_tzero_Szero_K_geometry')[1].split("print('PASS_ALL12")[0]
seed='from first_I_tzero_Szero_K_geometry'+seed
seed=seed.replace("build_Szero_K_tensors('.')","build_Szero_K_tensors(root)")
text='''"""Exact K-deformation candidates, K special fiber, and actual normalizer actions.

Generic AS is proved by a DVR lifting argument in the pinned manuscript.
This verifier does not assert all closed fibers are AS.
"""\n'''
text+='def build_K_deformation(root):\n'+''.join(' '+line+'\n'for line in (source+seed+'\nreturn locals()').splitlines())
parent=Path('code/first_I_tzero_all_closed_classification.py').read_text()
glob=parent.split('def verify_tzero_all_closed_classification(root):')[1].split(' Hctx=')[0]
glob=glob.replace("names=('x','y')+", "names=('x','y','t')+").replace('x,y,*V=ctx.gens()','x,y,t,*V=ctx.gens()').replace("s.replace('**','^').replace('t','0')","s.replace('**','^')")
glob=glob.replace('2*ex[0]+4*ex[1]+vc[k]','2*ex[0]+4*ex[1]+3*ex[2]+vc[k]').replace('2*ex[0]+4*ex[1]+weight','2*ex[0]+4*ex[1]+3*ex[2]+weight').replace('2*ex[0]+4*ex[1]+sum(w*e for w,e in zip(vc,ex[2:]))','2*ex[0]+4*ex[1]+3*ex[2]+sum(w*e for w,e in zip(vc,ex[3:]))').replace('[(5,o),(10,o),(0,x),(2,y/2),(8,y/2)]','[(5,o),(10,o),(0,x),(2,y/2),(8,y/2),(6,t/2),(9,t/2)]').replace('sub=[y,x,*TV]','sub=[y,x,t,*TV]')
text+='\nfrom pathlib import Path\nimport json,itertools,time\nfrom flint import fmpq_mpoly_ctx,fmpq_mpoly\n\ndef verify_general_firstI_tensor_actions(root):'+glob+'\n return True\n'
text+='''\ndef verify_K_deformation(root):
 st=time.monotonic();m=build_K_deformation(root)
 assert verify_general_firstI_tensor_actions(root)
 return {'status':'PASS_K_DEFORMATION_ALL_CLOSED_CANDIDATES_GENERIC_AS_AND_CONDITIONAL_FULL_ISOMORPHISMS','all15_original_border_Pfaffians_zero':True,'all3_original_linear_conditions_zero':True,'exact_P_factorization':True,'all12_K_seed_coordinates_equal':True,'all12_actual_D_J_parameter_actions':True,'all256_original_general_parameter_tensor_actions':True,'rational_zeta_recovery':True,'exact_cubic_discriminant_identity':True,'generic_AS_proof':'DVR lifting from the pinned all-closed K theorem; each internal bar degree separately','AS_members_full_isomorphism_iff':'same zeta, u prime equals u or 1/u, for a fixed epsilon choice','AS_members_automorphisms':'Gm','all_closed_AS_sufficiency_proved':False,'full_AS4_complete':False,'seconds':time.monotonic()-st}
'''
Path('code/first_I_K_deformation.py').write_text(text)
