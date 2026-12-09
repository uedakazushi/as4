from pathlib import Path
import json,sys
from flint import fmpq_mpoly_ctx
sys.path.insert(0,'code')
from formI_mu3_curve_QQ_sources import fresh_mu3_curve_sources
D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_complete.json'));source=fresh_mu3_curve_sources(Path.cwd(),D);ctx=fmpq_mpoly_ctx.get(('qq','u0','bb','u4','u5','u6','u7'));q,u0,b,u4,u5,u6,u7=ctx.gens();a=((3*q-14)*b-(128*q+8)*u5-(14*q+4)*u6+2)/34;U1=12*a+5*b;U2=7*a+3*b;U3=-q*a-18*q*u5-2*q*u6
assert 3*q*U1-5*q*U2+U3+18*q*u5+2*q*u6==0
assert -4*U1+(q+2)*U2+7*U3-(2*q+8)*u5-4*u6+2==0
assert 3*U1-5*U2==a and -7*U1+12*U2==b
base=source['base'].copy();base[0]='ring r=(0,qq),(u0,bb,u4,u5,u6,u7,z),dp;\npoly u8=1;\npoly u1='+str(U1)+';\npoly u2='+str(U2)+';\npoly u3='+str(U3)+';';lines=base+['ideal I='+','.join([s for s in source['source']if s.startswith('q')]+[s for s in source['source']if not s.startswith('q')]+['z*'+source['P']+'-1'])+';','for(int aa=1;aa<=size(I);aa++){I[aa]=cleardenom(I[aa]);}','print("POLYNOMIAL_AFFINE_COORDINATES_READY");','ideal G=std(I);','print("POLYNOMIAL_AFFINE_DIM="+string(dim(G)));','print("POLYNOMIAL_AFFINE_VDIM="+string(vdim(G)));','print("POLYNOMIAL_AFFINE_GENS="+string(size(G)));','print(G);','print("POLYNOMIAL_AFFINE_QQq_DONE");','quit;'];Path('work/4373_polynomial_affine_coordinates.sing').write_text('\n'.join(lines)+'\n');Path('work/4373_polynomial_affine_coordinates.json').write_text(json.dumps({'status':'EXACT_ALL_Q_POLYNOMIAL_AFFINE_SPLIT_OF_TWO_LINEAR_EQUATIONS','a':str(a),'U1':str(U1),'U2':str(U2),'U3':str(U3),'free_variables':['U0','bb','U4','U5','U6','U7'],'only_constant_denominators':True,'two_by_two_change_determinant':1,'additional_linear_necessity_allclosed_claim':False},indent=2)+'\n');print('PASS_GLOBAL_POLYNOMIAL_AFFINE_SPLIT_IDENTITIES')
