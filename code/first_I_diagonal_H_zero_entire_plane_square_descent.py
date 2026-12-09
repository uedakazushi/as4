"""Actual double GL4 descent of the full H0 marked plane, discovery only."""
import itertools,json,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_H_zero_descended_plane import construct
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT,archive


def make():
    start=time.monotonic();B,E,z,n,t,h,VD,conics,mons,x0,previous=construct();signal.alarm(120);zero,one=E.zero,E.one;ii=E(B(sp.I));D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'))
    def parameter(text):return sum((E(B(sp.Rational(str(c))))*E(n)**int(m[0]+m[1])*E(t)**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero)
    coeffs=[[parameter(c)for c in row]for row in D['global_kernel_numerator']];ff=[[zero]*16 for _ in range(12)];specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,E(n)),(2,E(n)/2),(8,E(n)/2),(6,E(t)/2),(9,E(t)/2)]]
    for j,row in enumerate(specs):
        for k,c in row:ff[j][k]=c
    for j,(a,b)in enumerate(itertools.combinations(range(4),2),6):ff[j][4*a+b]=ii;ff[j][4*b+a]=-ii
    Pinv=[[sp.Rational(1,2),0,0,sp.Rational(1,2)],[0,sp.Rational(1,2),sp.Rational(1,2),0],[sp.Rational(1,2),0,0,-sp.Rational(1,2)],[0,sp.Rational(1,2),-sp.Rational(1,2),0]];KK=[[Pinv[i//4][j//4]*Pinv[i%4][j%4]for j in range(16)]for i in range(16)];Fnew=[[sum((E(B(q))*row[j]for j,q in enumerate(KK[k])if q),zero)for k in range(16)]for row in ff];WB=[]
    for a in range(3):
        C=[[zero]*12 for _ in range(12)]
        for(i,j),row in zip(itertools.combinations(range(12),2),coeffs):C[i][j]=sum((c*VD[k][a]for k,c in enumerate(row)),zero);C[j][i]=-C[i][j]
        FC=[[sum((Fnew[r][word]*C[r][j]for r in range(12)if Fnew[r][word]),zero)for j in range(12)]for word in range(16)];W=[[sum((FC[i][r]*Fnew[r][j]for r in range(12)if Fnew[r][j]),zero)for j in range(16)]for i in range(16)];out=[]
        for i in range(16):
            row=[]
            for j in range(16):
                count=sum(k>=2 for k in[i//4,i%4,j//4,j%4]);c=W[i][j]
                if count%2:assert not c.a;b=c.b
                else:assert not c.b;b=c.a
                row.append(b*(t*t-4)**(2-count//2))
            out.append(row)
        WB.append(out)
    print('H_ENTIRE_PLANE_FIRST_GL4_DESCENT','degree',B.max_degrees,'products',B.multiplications,'seconds',time.monotonic()-start,flush=True);signal.alarm(120)
    K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));zz=K(K.parameters[0]);tt=zz*(zz*zz+3)/(zz*zz+1);delta=tt*tt-4;zero,one=K.zero,K.one
    WK=[[[lift(c)*(zz if a==1 else one)for c in row]for row in w]for a,w in enumerate(WB)]
    def sigma(c):
        zm=-K.context.gens()[0];return K(GaussianMultivariateFraction(K.native,c.real.compose(zm),c.imag.compose(zm),c.den.compose(zm)))
    perm=[2,3,0,1];off=[-delta,delta,one,-one];weights=[c/(tt+2)for c in off];G=[[(tt-2)/(2*tt)if i==j else off[i]/(2*tt)if j==perm[i]else zero for j in range(4)]for i in range(4)]
    def actC(w,i,j):
        ids=[i//4,i%4,j//4,j%4];p0,p1,p2,p3=[perm[k]for k in ids];v=one
        for k in ids:v*=weights[k]
        return v*w[4*p0+p1][4*p2+p3]
    pos=next((a,i,j)for a in range(3)for i in range(16)for j in range(16)if WK[a][i][j]and actC(WK[a],i,j));a,i,j=pos;c2=sigma(WK[a][i][j])/actC(WK[a],i,j);assert c2*sigma(c2)==one
    assert all(sigma(w[i][j])==c2*actC(w,i,j)for w in WK for i in range(16)for j in range(16)),'whole-plane semilinear cocycle not scalar after X1=zY1'
    a2=one+c2 if one+c2 else zz;assert a2/sigma(a2)==c2;GG=[[G[i//4][j//4]*G[i%4][j%4]for j in range(16)]for i in range(16)];outs=[]
    for w in WK:
        out=[[sum((q*a2*w[k][l]*r for k,q in enumerate(GG[i])if q for l,r in enumerate(GG[j])if r),zero)for j in range(16)]for i in range(16)];assert all(sigma(c)==c for row in out for c in row);outs.append(out)
    ss=sp.Symbol('s');F=Field(ss)
    def even(p):
        assert all(int(m[0])%2==0 for m in p.to_dict());return F.context.from_dict({(int(m[0])//2,):v for m,v in p.to_dict().items()})
    def returned(c):return F(GaussianMultivariateFraction(F.native,even(c.real),even(c.imag),even(c.den)))
    flat=[returned(c)for w in outs for row in w for c in row];pv,scale=primitive(dict(enumerate(flat)),F);WF=[[[pv[256*a+16*i+j]for j in range(16)]for i in range(16)]for a in range(3)];qs=[[returned(lift(c)*zz**m[1])for c,m in zip(row,mons)]for row in conics];p0=[returned(lift(c)/(zz if a==1 else one))for a,c in enumerate(x0)]
    for row in qs:assert not sum((c*p0[0]**m[0]*p0[1]**m[1]*p0[2]**m[2]for c,m in zip(row,mons)),F.zero)
    report={'status':'EXACT_H_ZERO_ENTIRE_MARKED_PLANE_TWO_ACTUAL_GL4_DESCENTS_TO_QQi_s','previous':previous,'coordinate_change':'X0=Y0,X1=zY1,X2=Y2;s=z2','second_semilinear_multiplier':encode(c2),'second_Hilbert90_scalar':encode(a2),'s_tensor_primitive_common_scalar':encode(scale),'s_conic_monomials':[list(m)for m in mons],'s_conics':[[encode(c)for c in row]for row in qs],'s_Pzero_section':[encode(c)for c in p0],'s_tensor_basis':[[[encode(c)for c in row]for row in w]for w in WF],'original_max_degree':B.max_degrees,'accepted_s_max_degree':F.max_degrees,'scalar_max_degree':K.max_degrees,'seconds':time.monotonic()-start}
    (ROOT/'work/first_I_diagonal_H_zero_entire_plane_square_descent.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'accepted',F.max_degrees,'scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);return F,F(ss),WF,qs,mons,p0,report


if __name__=='__main__':make()
