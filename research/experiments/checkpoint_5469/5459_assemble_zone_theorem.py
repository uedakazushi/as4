from pathlib import Path
import json,gzip
p=Path('code/first_I_tzero_zminus_third_all_closed.py').read_text()
p=p.replace('All closed AS points of the Sunit orbit surface at z=-1/3.','All closed AS points of the Sunit orbit surface at z=1.')
a=p.index(" st=time.monotonic();vs=sp.Symbol('v');");b=p.index(' m=construct_homogeneous_candidate_model(root)')
setup=""" st=time.monotonic();vs=sp.Symbol('u');K=GaussianMultivariateFunctionField(vs);F=K;U=K(vs);V=U+2;r=F.one;z=F.one;UU,VV=U,V
 alpha=-4*U+3*V-1;b=12*U*U-16*U*V+3*V*V+24*U-10*V-1;T=8*U*U-8*U*V+V*V+40*U-6*V+1
 assert alpha*alpha+2*b+T==F.zero
 cc=-(16*U*U-10*U*V+V*V+6*U-1+(8*U*U-10*U*V+3*V*V+6*U-4*V+1)*z)/(8*U*(U-1));ii=F(sp.I)
"""
p=p[:a]+setup+p[b:]
p=p.replace('F(F.base(sp.I))','F(sp.I)').replace('scaled_point_quadratic(F,R,U,0)','scaled_point_quadratic(F,R,U,3)').replace('[0,3,1,2]','[3,0,1,2]').replace('first=[c/psi[0]for c in psi]','first=[c/psi[3]for c in psi]')
p=p.replace('p,im,at,rm,qm=1009,469,3,149,215','p,im,at,qm=1009,469,2,260').replace(' and(rm*rm-3)%p==0','').replace('ev(Q.square,[im,rm])','ev(Q.square,[im])').replace('ev(v,[im,rm,qm])','ev(v,[im,qm])')
p=p.replace('D.degree()==78','D.degree()==23').replace("'D_degree':78","'D_degree':23")
a=p.index('def verify_exception_reflection(');b=p.index('def verify_exception_local(',a)
new='''def verify_zone_open_conditions(model):
 d=model['d'];F,U,V=[d[k]for k in ['F','U','V']]
 assert V==U+2 and d['r']==F.one
 assert -4*U+3*V-1==5-U
 assert V*(1+V-U)/U-1==2*(U+3)/U
 assert(U*(1+V-U)**3-V**3)/(U*U)==-(U-1)**2*(U+8)/(U*U)
 assert((U-V)**2-4*U)*(2*U-V+1)**2/(U*U)==-4*(U-1)**3/(U*U)
 # J maps the other branch v=3u to this branch with reciprocal u.
 assert(1+3*U-U)/U==F.one/U+2
 return {'status':'PASS_ZONE_TWO_BRANCHES_AND_EXACT_FIVE_OPEN_EXCEPTIONS','excluded_u':['0','1','-3','-8','5'],'class_parameter':'u on v=u+2','Aut':'Gm'}

'''
p=p[:a]+new+p[b:]
p=p.replace("for im,rm in itertools.product(map(int,sp.sqrt_mod(-1,p,all_roots=True)),map(int,sp.sqrt_mod(3,p,all_roots=True))):","for im in map(int,sp.sqrt_mod(-1,p,all_roots=True)):").replace('ev(Q.square,[im,rm])','ev(Q.square,[im])').replace('[im,rm,qm]for qm in qs','[im,qm]for qm in qs').replace('len(embeddings)==8','len(embeddings)==4').replace('Product(p,8)','Product(p,4)').replace("'all8_embeddings':embeddings","'all4_embeddings':embeddings").replace('PASS_ALL_FOUR_LOCAL_CLOSED_AS_UNIT_COVERS','PASS_ALL_SEVEN_LOCAL_CLOSED_AS_UNIT_COVERS')
p=p.replace('def verify_zminus_third_all_closed(root,literal):','def verify_zone_all_closed(root,literal):').replace('reflection=verify_exception_reflection(model,literal)','conditions=verify_zone_open_conditions(model)').replace("'reflection':reflection","'conditions':conditions").replace('PASS_ZMINUS_THIRD_ALL_CLOSED_AS_AND_COMPLETE_CLASSIFICATION','PASS_ZONE_ALL_CLOSED_AS_AND_COMPLETE_CLASSIFICATION').replace("'class_parameter':'v after choosing u=-7+4sqrt3'","'class_parameter':'u on v=u+2, excluding 0,1,-3,-8,5'")
Path('code/first_I_tzero_zone_all_closed.py').write_text(p)
point=json.load(open('work/5451_zone_curve_generic_point.json'));generic=json.load(gzip.open('work/5455_zone_curve_generic_filtration.json.gz'));locs=json.load(open('work/5457_zone_curve_local_unit_cover.json'))['results'];D=json.load(open('work/5456_zone_curve_localization.json'))
lit={'finite_filtration':generic['finite_filtration'],'points':generic['points'],'point_extension_square':point['point_square'],'D_coefficients':D['D_coefficients'],'local_covers':locs};Path('work/5459_zone_all_closed_literals.json').write_text(json.dumps(lit,indent=2)+'\n')
print('PERMANENT_ZONE_HELPER_READY')
