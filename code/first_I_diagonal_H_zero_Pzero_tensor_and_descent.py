"""Actual generic H0 Pzero tensor and Hilbert90/J descent; WIP only.

Accept all tensor/point field leaves only under100degree/40000bits.
Pf scalar and projective normalization formulas use retained1600domain;
120s stages/600s total/2GiB,1m products. No AS inference from finite ranks.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from first_I_diagonal_H_zero_Pzero_point import make
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT,archive


def construct():
    start=time.monotonic();B,E,z,n,t,h,S,Fc,U,point=make();signal.alarm(120);zero,one=E.zero,E.one;old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');frame=old['pole_free_original_marker_plane'];assert frame['common_denominator']==[[[8,0,0,0,0],'60']];v=[]
    for lit in frame['top_coordinate_numerators']:
        # Cancel the unit h^8 BEFORE products to retain the old degree cap.
        v.append(sum((E(B(sp.Rational(c)/60))*h**(m[0]-8)*E(t)**m[1]*S**m[2]*Fc**m[3]*U**m[4]for m,c in lit),zero))
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for _ in range(12)]
    def parameter(text):return sum((E(B(sp.Rational(str(c))))*E(n)**int(m[0]+m[1])*E(t)**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero)
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=sum((parameter(text)*a for text,a in zip(row,v)),zero);C[j][i]=-C[i][j]
    ff=[[zero]*16 for _ in range(12)];ii=E(B(sp.I));specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,E(n)),(2,E(n)/2),(8,E(n)/2),(6,E(t)/2),(9,E(t)/2)]]
    for j,row in enumerate(specs):
        for k,c in row:ff[j][k]=c
    for j,(a,b)in enumerate(itertools.combinations(range(4),2),6):ff[j][4*a+b]=ii;ff[j][4*b+a]=-ii
    FC=[[sum((ff[r][word]*C[r][j]for r in range(12)if ff[r][word]),zero)for j in range(12)]for word in range(16)];W=[[sum((FC[a][r]*ff[r][b]for r in range(12)if ff[r][b]),zero)for b in range(16)]for a in range(16)];co=lambda w:W[4*w[0]+w[1]][4*w[2]+w[3]];assert all(co(w)==ii*co(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4));print('H_ZERO_ORIGINAL_TENSOR_EXACT','degrees',B.max_degrees,'seconds',time.monotonic()-start,flush=True);signal.alarm(120)
    # Actual scalar Pfaffian, computed without promoting scalar intermediates
    # into the accepted tensor-coordinate domain.
    K=ScalarField(*B.parameters);blift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));Q=NativeQuadraticFunctionField(K,blift(E.square));lift=lambda c:NativeQuadraticFraction(Q,blift(c.a),blift(c.b));SC=[[lift(c)for c in row]for row in C]
    @functools.cache
    def pf(ids):
        if not ids:return Q.one
        return sum(((-1 if j%2==0 else 1)*SC[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),Q.zero)
    assert not pf(tuple(range(6)));ref=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');jv=[sum((parameter(c)*a for c,a in zip(row,v)),zero)for row in ref['reflection_T']];c=one/jv[5];assert c*c.conjugate()==one;assert all(a.conjugate()==c*b for a,b in zip(v,jv));a=one+c if one+c else E.generator;assert a/a.conjugate()==c;wn=[[a*c for c in row]for row in W];print('H_ZERO_ACTUAL_J_HILBERT90','degrees',B.max_degrees,'seconds',time.monotonic()-start,flush=True)
    # P columns are J eigenvectors;A=Pdiag(1,1,xi,xi),so sigma(A)=JA.
    # Descended tensor is delta^2(A^-1)^tensor4(a*w). Constant part first.
    Pinv=[[sp.Rational(1,2),0,0,sp.Rational(1,2)],[0,sp.Rational(1,2),sp.Rational(1,2),0],[sp.Rational(1,2),0,0,-sp.Rational(1,2)],[0,sp.Rational(1,2),-sp.Rational(1,2),0]];KK=[[Pinv[i//4][j//4]*Pinv[i%4][j%4]for j in range(16)]for i in range(16)];const=[[sum((E(B(q))*wn[k][ell]*E(B(r))for k,q in enumerate(KK[i])if q for ell,r in enumerate(KK[j])if r),zero)for j in range(16)]for i in range(16)];flat=[]
    for i in range(16):
        for j in range(16):
            count=sum(x>=2 for x in[i//4,i%4,j//4,j%4]);c0=const[i][j]
            if count%2:assert not c0.a;b=c0.b
            else:assert not c0.b;b=c0.a
            flat.append(blift(b)*blift(E.square)**(2-count//2))
    vv,scale=primitive(dict(enumerate(flat)),K);desc=[]
    for j in range(256):
        c0=vv[j];desc.append(B(GaussianMultivariateFraction(B.native,c0.real,c0.imag,c0.den)))
    WB=[desc[16*i:16*i+16]for i in range(16)];cc=lambda w:WB[4*w[0]+w[1]][4*w[2]+w[3]];assert all(cc(w)==B(sp.I)*cc(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4));report={'status':'EXACT_GENERIC_H_ZERO_ORIGINAL_PZERO_TENSOR_DESCENDED_TO_QQi_z_NO_AS_CLAIM','point':point,'original_top':[encode(c)for c in v],'original_middle_C':[[encode(c)for c in row]for row in C],'actual_Pzero_scalar_Pf_exact':True,'actual_J_semilinear_top_multiplier':encode(c),'Hilbert90_scalar':encode(a),'J_eigenbasis_columns':'a+d,b+c,a-d,b-c','coordinate_generator_change':'A=Pdiag(1,1,xi,xi);sigmaA=JA;descendedw=delta2(A^-1)^tensor4(a*w),thenprimitivebase-scalar normalization','descended_tensor':[[encode(c)for c in row]for row in WB],'all256_original_and_descended_cyclic_coefficients_exact':True,'accepted_field_max_degree':B.max_degrees,'scalar_formula_max_degree':K.max_degrees,'base_products':B.multiplications,'scalar_products':K.multiplications};(ROOT/'work/first_I_diagonal_H_zero_Pzero_tensor_and_descent.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'small',B.max_degrees,'scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,z,WB,report


if __name__=='__main__':construct()
