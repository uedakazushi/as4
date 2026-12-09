from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'original_parametric_formIII_frame','exec'))
from scalar_quarter_fixed_projection_kernel import PAIRS,Y
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
a,b,c,dd=Y;quadrics=[a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+ell*a*c];frame=s.Matrix.hstack(*[tensor_quad(q)for q in quadrics],*[s.I*z for z in WEDGES]);J=s.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]]);G=s.diag(1,1/ell,ell**2,ell)*J;GG=s.kronecker_product(G,G);assert G*G==ell*s.eye(4);rows=list(frame.subs(ell,2).T.rref()[1]);F=frame.extract(rows,range(12));M=(F.inv()*(GG*frame).extract(rows,range(12))).applyfunc(s.cancel);assert(frame*M-GG*frame).applyfunc(s.cancel)==s.zeros(16,12);assert M[:6,6:]==s.zeros(6)and M[6:,:6]==s.zeros(6);assert s.factor(M[:6,:6].det())==ell**6
v0=s.Matrix([(3*ell**2+1)/(2*ell**2),(-ell**2-2*ell+1)/(2*ell),-1,1/ell,(-3*ell**2+2*ell-1)/(4*ell),2-ell,(ell**2+1)**2/(4*ell),(-ell**2+2*ell+1)/2,(-3*ell**2+2*ell-1)/(2*ell),(ell**2+1)/2,1,0]);C=s.zeros(12)
for co,(i,j)in zip(N*v0,PAIRS):C[i,j]=co;C[j,i]=-co
Cnew=(M*C*M.T).applyfunc(s.cancel);allco=[Cnew[i,j]for i,j in PAIRS];vraw=s.Matrix([allco[k]for k in d['compact_free_rows']]);assert(s.Matrix(allco)-N*vraw).applyfunc(s.cancel)==s.zeros(66,1);scale=s.factor(vraw[10]);assert scale!=0;v1=(vraw/scale).applyfunc(s.cancel);assert v1[10]==1
normals=[]
for i in range(12):
 if i in [10,11]:continue
 slope=s.cancel((v1[i]-v0[i])/v1[11]);intercept=v0[i];normals.append({'coordinate':i,'intercept_v10':str(intercept),'slope_v11':str(slope)})
report={'status':'EXACT_QQ_LAMBDA_INVOLUTION_AND_TWO_ORIGINAL_CANDIDATES_PASS_NOT_EXHAUSTION','lambda':'ell','generator_matrix':[[str(c)for c in row]for row in G.tolist()],'frame_action_determinant_SS':str(s.factor(M[:6,:6].det())),'raw_top_v10_scale':str(scale),'second_top_v11':str(s.factor(v1[11])),'first_candidate':list(map(str,v0)),'second_candidate':list(map(str,v1)),'ten_linear_conditions_on_both_candidates':normals,'v11_quadratic':'v11*(v11-('+str(s.factor(v1[11]))+')*v10)','original_kernel_coordinate_action_verified_all66':True,'candidate_exhaustion_proved':False,'seconds':time.monotonic()-start};Path('work/3299_formIII_involution_candidates.json').write_text(json.dumps(report,indent=2)+'\n');print('INVOLUTION_CANDIDATES','scale',scale,'secondv11',s.factor(v1[11]),'normals',normals,time.monotonic()-start,flush=True)
