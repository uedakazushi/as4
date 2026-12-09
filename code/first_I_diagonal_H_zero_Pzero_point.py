"""Generic H0 marked Pzero point from three original conics, WIP only.

Use the9x10 cubicMacaulay kernel,not an inverse of P on a quartic algebra.
Original field leaves100degree/40000bits;only9x9 scalar solve leaves use
retained1600degree/250000bits.120s stages/600s total/2GiB/1m products.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction,GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def make():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));zs=sp.Symbol('z');B=Field(zs);z=B(zs);n=-(z**4+1)/(z*z+1);t=z*(z*z+3)/(z*z+1);delta=t*t-4;E=NativeQuadraticFunctionField(B,delta);xi=E.generator;h=(E(n-1)+E(z)*xi)/2;zero,one=E.zero,E.one;assert h*h+E(1-n)*h+one==zero;assert(h-E.one/h)==E(z)*xi;assert(n-1)**2-4==z*z*delta
    old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');q=[]
    for co in old['source_conics_after_exact_content_divisions']:
        row={tuple(m):sum((E(B(sp.Rational(c)))*h**a*E(t)**b for(a,b),c in cs),zero)for m,cs in co};q.append(row)
    data=archive('certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz')['fresh_other_branch_main_P_linear_times_quadratic_and_projective_resultants']['quadratic_Macaulay_resultant'];pq={}
    for m,c in data['quadratic_factor']:
        key=tuple(m[2:]);pq[key]=pq.get(key,zero)+E(B(sp.Rational(c)))*h**m[0]*E(t)**m[1]
    q.append(pq);mons=[tuple(a.count(j)for j in range(3))for a in itertools.combinations_with_replacement(range(3),3)];lookup={m:j for j,m in enumerate(mons)};M=[]
    for row in q:
        for a in range(3):
            v=[zero]*10
            for m,c in row.items():key=tuple(e+int(j==a)for j,e in enumerate(m));v[lookup[key]]+=c
            M.append(v)
    p=1009;im=469;guide=None
    for zv in[2,3,4,5,6,7,8,9]:
        def base(c):
            ev=lambda v:sum(int(a.numerator)%p*pow(int(a.denominator)%p,-1,p)*pow(zv,int(m[0]),p)for m,a in v.to_dict().items())%p
            d=ev(c.den)
            if not d:raise ZeroDivisionError('improper scalar pole at finite guide')
            return(ev(c.real)+im*ev(c.imag))*pow(d,-1,p)%p
        try:
            dd=base(delta);roots=sp.sqrt_mod(dd,p,all_roots=True)
            if not roots or not dd:continue
            xr=int(roots[0]);sample=lambda c:(base(c.a)+xr*base(c.b))%p;FM=nmod_mat([[sample(c)for c in row]for row in M],p)
            if FM.rank()!=9:continue
            for a in[1,0,2]:
                mon=tuple(3*int(j==a)for j in range(3));free=lookup[mon];pc=[j for j in range(10)if j!=free];d=int(nmod_mat([[FM[i,j]for j in pc]for i in range(9)],p).det())
                if d:guide={'p':p,'z':zv,'xi':xr,'i':im,'chart_variable':a,'free_cubic_column':free,'actual9minor':d};break
            if guide:break
        except ZeroDivisionError:continue
    assert guide,'declared8 rational seeds have no proper9x9 source chart';print('H_ZERO_THREE_CONIC_GUIDE',guide,'small_degree',B.max_degrees,'seconds',time.monotonic()-start,flush=True);signal.alarm(120);K=ScalarField(zs)
    def base_to_K(c):return K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den))
    Q=NativeQuadraticFunctionField(K,base_to_K(delta));convert=lambda c:NativeQuadraticFraction(Q,base_to_K(c.a),base_to_K(c.b));MS=[[convert(c)for c in row]for row in M];pc=[j for j in range(10)if j!=guide['free_cubic_column']];A=[[row[j]for j in pc]+[-row[guide['free_cubic_column']]]for row in MS];saved=[row[:]for row in A]
    def complexity(c):return sum(max(map(int,p.degrees()))for a in[c.a,c.b]for p in[a.real,a.imag,a.den]if p)
    for j in range(9):
        choices=[(complexity(A[i][j]),i)for i in range(j,9)if A[i][j]];assert choices;_,k=min(choices);A[j],A[k]=A[k],A[j];a=A[j][j];A[j]=[c/a for c in A[j]]
        for i in range(9):
            if i!=j and A[i][j]:a=A[i][j];A[i]=[x-a*y for x,y in zip(A[i],A[j])]
        print('H_ZERO_SCALAR_LINEAR_PIVOT',j+1,'scalar_degree',K.max_degrees,'seconds',time.monotonic()-start,flush=True)
    sol=[A[i][-1]for i in range(9)];assert all(sum((row[j]*sol[j]for j in range(9)),Q.zero)==row[-1]for row in saved);cubics=[Q.zero]*10;cubics[guide['free_cubic_column']]=Q.one
    for j,c in zip(pc,sol):cubics[j]=c
    chart=guide['chart_variable'];coords=[]
    for j in range(3):mon=tuple(2*int(k==chart)+int(k==j)for k in range(3));coords.append(cubics[lookup[mon]])
    assert all(cubics[k]==coords[0]**m[0]*coords[1]**m[1]*coords[2]**m[2]for k,m in enumerate(mons))
    def returned(c):
        def leaf(a):return B(GaussianMultivariateFraction(B.native,a.real,a.imag,a.den))
        return NativeQuadraticFraction(E,leaf(c.a),leaf(c.b))
    S,Fc,U=map(returned,coords)
    for row in q:assert not sum((c*S**m[0]*Fc**m[1]*U**m[2]for m,c in row.items()),zero)
    report={'status':'EXACT_GENERIC_H_ZERO_MARKED_PZERO_POINT_THREE_ORIGINAL_CONICS_ONLY_NO_AS_CLAIM','parameters':'n=-(z4+1)/(z2+1),t=z(z2+3)/(z2+1),xi2=t2-4,h=(n-1+zxi)/2','original3_conics':[[[list(m),encode(c)]for m,c in sorted(row.items())]for row in q],'proper_positive9minor_guide':guide,'S_F_U':[encode(c)for c in[S,Fc,U]],'all_three_original_conics_and_Veronesecubics_exact':True,'small_coordinate_max_degree':B.max_degrees,'scalar_linear_solve_max_degree':K.max_degrees,'scalar_products':K.multiplications};(ROOT/'work/first_I_diagonal_H_zero_Pzero_point.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'small',B.max_degrees,'scalar',K.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,E,z,n,t,h,S,Fc,U,report


if __name__=='__main__':make()
