"""Descend the entire marked G0 plane and its original conics by actual J.

Discovery only. Original coordinate degree100,40000bits; scalar formulas1600.
120s stages/600s whole/2GiB; no inversion of P on the full quartic.
"""
import itertools,json,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
import resource
from first_I_diagonal_L_zero_remaining_cubic_tensor import det
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT,archive


def construct():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));rs=sp.Symbol('r');B=Field(rs);r=B(rs);C=NativeQuadraticFunctionField(B,B(2));q=C.generator;n=(r*r+1)/(2*r);t=C(r-3)/q;delta=(r*r-6*r+1)/2;E=NativeQuadraticFunctionField(C,C(delta));eb=lambda c:NativeQuadraticFraction(E,C(c),C.zero);xi=E.generator;h=(eb(C(n-1))+eb(C((r+1)/r)/q)*xi)/2;zero,one=E.zero,E.one;assert not h*h+eb(C(1-n))*h+one;assert t*t==C((r-3)**2/2)
    old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');frame=old['pole_free_original_marker_plane'];V=[[zero]*3 for _ in range(12)]
    for j,lit in enumerate(frame['top_coordinate_numerators']):
        for m,c in lit:
            assert sum(m[2:])==1;k=next(k for k in range(3)if m[k+2]);V[j][k]+=eb(C(B(sp.Rational(c)/60)))*h**(m[0]-8)*eb(t)**m[1]
    pc=fmpq_mpoly_ctx.get(('x','y','t'))
    def parameter(text):return sum((eb(C(B(sp.Rational(str(c)))))*eb(C(n))**int(m[0]+m[1])*eb(t)**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero)
    reflection=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json')['reflection_T'];J=[[parameter(c)for c in row]for row in reflection]
    JV=[[sum((J[i][k]*V[k][j].conjugate()for k in range(12)),zero)for j in range(3)]for i in range(12)];M=[JV[4],JV[5],[eb(t)*a-b for a,b in zip(JV[5],JV[6])]]
    assert all(JV[i][j]==sum((V[i][k]*M[k][j]for k in range(3)),zero)for i in range(12)for j in range(3));assert all(sum((M[i][k]*M[k][j].conjugate()for k in range(3)),zero)==int(i==j)*one for i in range(3)for j in range(3))
    candidates=[[int(i==j)*one+M[i][j]for i in range(3)]for j in range(3)]+[[E.generator*(int(i==j)*one-M[i][j])for i in range(3)]for j in range(3)];chosen=None
    for ids in itertools.combinations(range(6),3):
        D=[[candidates[j][i]for j in ids]for i in range(3)]
        if det(D,E):chosen=ids;break
    assert chosen;assert all(sum((M[i][k]*D[k][j].conjugate()for k in range(3)),zero)==D[i][j]for i in range(3)for j in range(3));dd=det(D,E)
    mons=[(2,0,0),(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2)];lookup={m:j for j,m in enumerate(mons)};conics=[];allrows=[];scales=[]
    for co in old['source_conics_after_exact_content_divisions']:
        row=[zero]*6
        for m,cs in co:
            coeff=sum((eb(C(B(sp.Rational(c))))*h**a*eb(t)**b for(a,b),c in cs),zero);ids=[i for i,k in enumerate(m)for _ in range(k)];a,b=ids
            for j in range(3):
                for k in range(3):mm=tuple(int(l==j)+int(l==k)for l in range(3));row[lookup[mm]]+=coeff*D[a][j]*D[b][k]
        for component in ['a','b']:
            rr=[getattr(c,component)for c in row]
            if not any(rr):continue
            rr,scale=primitive(dict(enumerate(rr)),B);rr=[rr[j]for j in range(6)];allrows.append(rr);scales.append(scale)
            # retain an actual independent row, without denominators from rref.
            if len(conics)<2 and(not conics or any(conics[0][i]*rr[j]!=conics[0][j]*rr[i]for i in range(6)for j in range(6))):conics.append(rr)
    assert len(conics)==2
    i,j=next((i,j)for i in range(6)for j in range(i+1,6)if conics[0][i]*conics[1][j]!=conics[0][j]*conics[1][i]);minor=conics[0][i]*conics[1][j]-conics[0][j]*conics[1][i]
    for row in allrows:
        a=row[i]*conics[1][j]-row[j]*conics[1][i];b=conics[0][i]*row[j]-conics[0][j]*row[i];assert all(minor*c==a*d+b*e for c,d,e in zip(row,*conics))
    VD=[[sum((V[i][k]*D[k][j]for k in range(3)),zero)for j in range(3)]for i in range(12)]
    report={'status':'EXACT_ENTIRE_G_ZERO_PLANE_J_DESCENT_AND_TWO_BASE_CONICS','J_semilinear_coordinate_matrix':[[encode(c)for c in row]for row in M],'Hilbert90_candidate_columns':list(chosen),'plane_coordinate_matrix':[[encode(c)for c in row]for row in D],'plane_coordinate_determinant':encode(dd),'plane_coordinate_determinant_norm':encode((dd*dd.conjugate()).a),'descended_plane_top_basis':[[encode(c)for c in row]for row in VD],'conic_monomials':[list(m)for m in mons],'descended_two_conics':[[encode(c)for c in row]for row in conics],'all_original_conic_real_and_quadratic_components_span_the_displayed_two_exact':True,'conic_primitive_scales':[encode(c)for c in scales],'all_actual_plane_J_descent_and_original_conic_span_exact':True,'accepted_field_max_degree':B.max_degrees,'seconds':time.monotonic()-start}
    (ROOT/'work/first_I_diagonal_G_zero_descended_plane.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'degree',B.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,C,E,r,n,t,h,VD,conics,mons,report


if __name__=='__main__':construct()
