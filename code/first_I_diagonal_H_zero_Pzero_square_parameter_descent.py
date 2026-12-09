"""Second actual generator/Hilbert90 descent z->-z to s=z^2;WIP only.

No new parameter-degree budget:coordinate construction uses retained scalar
1600domain,and accepted QQ(i)(s)tensorleaves must pass100/40000bits.
Two verified GL4 changes are algebra isomorphisms,not Zhang twists.
120s stages/600s whole/2GiB/1m scalar products.
"""
import itertools,json,signal,time
import sympy as sp
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_diagonal_H_zero_Pzero_tensor_and_descent import construct
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def make():
    start=time.monotonic();B,z,W,source=construct();signal.alarm(120);K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));WK=[[lift(c)for c in row]for row in W];zz=K(K.parameters[0]);t=zz*(zz*zz+3)/(zz*zz+1);delta=t*t-4;zero,one=K.zero,K.one
    def sigma(c):
        zm=-K.context.gens()[0];return K(GaussianMultivariateFraction(K.native,c.real.compose(zm),c.imag.compose(zm),c.den.compose(zm)))
    perm=[2,3,0,1];off=[-delta,delta,one,-one];g=t+2;weights=[c/g for c in off];C=[[weights[i]if j==perm[i]else zero for j in range(4)]for i in range(4)];A=[[int(i==j)*one+sigma(C[i][j])for j in range(4)]for i in range(4)];G=[[(t-2)/(2*t)if i==j else off[i]/(2*t)if j==perm[i]else zero for j in range(4)]for i in range(4)]
    mm=lambda a,b:[[sum((a[i][k]*b[k][j]for k in range(4)),zero)for j in range(4)]for i in range(4)];assert mm(C,[[sigma(c)for c in row]for row in C])==[[one if i==j else zero for j in range(4)]for i in range(4)];assert mm(G,A)==[[one if i==j else zero for j in range(4)]for i in range(4)];assert g*sigma(g)==-delta
    def actC(i,j):
        inds=[i//4,i%4,j//4,j%4];p0,p1,p2,p3=[perm[k]for k in inds];a=one
        for k in inds:a*=weights[k]
        return a*WK[4*p0+p1][4*p2+p3]
    other=[[actC(i,j)for j in range(16)]for i in range(16)];pos=next((i,j)for i in range(16)for j in range(16)if other[i][j]and sigma(WK[i][j]));i,j=pos;c2=sigma(WK[i][j])/other[i][j];assert c2*sigma(c2)==one;assert all(sigma(WK[i][j])==c2*other[i][j]for i in range(16)for j in range(16));a2=one+c2 if one+c2 else zz;assert a2/sigma(a2)==c2;WN=[[a2*c for c in row]for row in WK];KK=[[G[i//4][j//4]*G[i%4][j%4]for j in range(16)]for i in range(16)];out=[[sum((q*WN[k][ell]*r for k,q in enumerate(KK[i])if q for ell,r in enumerate(KK[j])if r),zero)for j in range(16)]for i in range(16)];assert all(sigma(c)==c for row in out for c in row);print('H_ZERO_SECOND_ACTUAL_HILBERT90_EXACT','scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True)
    ss=sp.Symbol('s');F=Field(ss)
    def even(p):
        assert all(int(m[0])%2==0 for m in p.to_dict());return F.context.from_dict({(int(m[0])//2,):v for m,v in p.to_dict().items()})
    flat=[F(GaussianMultivariateFraction(F.native,even(c.real),even(c.imag),even(c.den)))for row in out for c in row];pv,scale=primitive(dict(enumerate(flat)),F);WF=[[pv[16*i+j]for j in range(16)]for i in range(16)];co=lambda w:WF[4*w[0]+w[1]][4*w[2]+w[3]];assert all(co(w)==F(sp.I)*co(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4));report={'status':'EXACT_GENERIC_H_ZERO_PZERO_DESCENDED_TO_QQi_s_WITH_s_z2_NO_AS_CLAIM','first_descent_source':source,'second_parameter':'s=z^2,n=-(s^2+1)/(s+1),T=s(s+3)^2/(s+1)^2','actual_z_sign_generator_before_first_descent':'D*J,D=diag(1,-1,1,-1),J=(a,d)(b,c)','actual_base_matrix_C':[[encode(c)for c in row]for row in C],'C_sigmaC_identity_exact':True,'norm_scalar_g':'g=t+2,g*sigma(g)=4-T=-delta','actual_semilinear_tensor_multiplier':encode(c2),'second_Hilbert90_scalar':encode(a2),'actual_inverse_Hilbert90_generator_matrix_G':[[encode(c)for c in row]for row in G],'G_times_I_plus_sigmaC_identity_exact':True,'all256_second_conjugation_and_even_coefficient_checks_exact':True,'s_tensor':[[encode(c)for c in row]for row in WF],'accepted_s_coordinate_max_degree':F.max_degrees,'second_scalar_formula_max_degree':K.max_degrees,'base_products':F.multiplications,'scalar_products':K.multiplications};(ROOT/'work/first_I_diagonal_H_zero_Pzero_square_parameter_descent.json').write_text(json.dumps(report,indent=2)+'\n');assert time.monotonic()-start<600;signal.alarm(0);print(report['status'],'accepted',F.max_degrees,'scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);return F,F(ss),WF,report


if __name__=='__main__':make()
