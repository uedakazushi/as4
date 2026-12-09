"""Rational positive marker flags,followed by original Pfaffian witnesses.

All zero identities follow from exact common-point/line dimension bounds.
Finite arithmetic selects nonzero minors,resultants and original equations.
No rank upper bound or field zero is inferred from a finite zero test.
"""
import itertools
from flint import nmod_mat,nmod_mpoly_ctx
from first_I_cyclotomic_closed_point_lift import pivots
from first_I_intrinsic_cubic_kernel import witness as cubic_witness

ROOT_FACTORS=['(k+1)*u-1','(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1','k*((k+1)*tau-8*k-4)*u+8*k-2']
NAMES=('m0','m1')+tuple('s'+str(i)for i in range(6))

def kernel(A,rank):
    p=A.modulus();rows=pivots(A.transpose());assert len(rows)==rank;cols=pivots(nmod_mat([[A[i,j]for j in range(A.ncols())]for i in rows],p));free=[j for j in range(A.ncols())if j not in cols];T=nmod_mat([[A[i,j]for j in cols]for i in rows],p);delta=int(T.det());assert delta;B=nmod_mat([[A[i,j]for j in free]for i in rows],p);C=-(T.inv()*B);F=nmod_mat(A.ncols(),len(free),p)
    for h,j in enumerate(free):F[j,h]=1
    for i,j in enumerate(cols):
        for h in range(len(free)):F[j,h]=C[i,h]
    return F,{'rows':rows,'columns':cols,'minor':delta,'free_columns':free}

def point_original(pt,geom,model,eight,adapted):
    old8=[int(pt.poly(s,NAMES)(*adapted))for s in geom['original_eight_images']];old9=[int(pt.poly(s,tuple('u'+str(i)for i in range(8)))(*old8))for s in eight['images']];values=[int(pt.poly(s,tuple('w'+str(i)for i in range(9)))(*old9))for s in model['border_Phi']]
    return old9,values

def binary_original(pt,geom,model,eight,adapted):
    old8=[pt.poly(s,NAMES).compose(*adapted)for s in geom['original_eight_images']];old9=[pt.poly(s,tuple('u'+str(i)for i in range(8))).compose(*old8)for s in eight['images']];return [pt.poly(s,tuple('w'+str(i)for i in range(9))).compose(*old9)for s in model['border_Phi']]

def sylvester(a,m,b,n,p):
    S=nmod_mat(m+n,m+n,p)
    for coeffs,count,offset in[(a,n,0),(b,m,n)]:
        for shift in range(count):
            for j,c in enumerate(coeffs):S[offset+shift,j+shift]=c
    return int(S.det())

def witness(pt,geom,model,eight,ri):
    c=cubic_witness(pt,geom,(ri,))
    if c['status']=='SELECTED_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES':return {'status':'INTRINSIC_KERNEL_EXCLUDED','method':'point_line_cubic','root':ri,'certificate':c['records'][0]}
    p=pt.p;f=pt.univariate(ROOT_FACTORS[ri]);N,D=(-int(f[0]))%p,int(f[1]);E=[[pt.univariate(s)for s in row]for row in geom['matrix_E6x8']];A=nmod_mat([[(int(e[0])*D+int(e[1])*N)%p for e in row]for row in E],p);rank=[5,5,4][ri]
    if A.rank()!=rank:return {'status':'NO_PENCIL_RANK_WITNESS','root':ri}
    F,frame=kernel(A,rank);n=8-rank;marker=[int(F[1,j])for j in range(n)];mp=next((j for j,c in enumerate(marker)if c),None)
    if mp is None:return {'status':'MARKER_COORDINATE_NOT_CERTIFIED','root':ri}
    others=[j for j in range(n)if j!=mp];S=nmod_mat(n,n,p);S[mp,0]=pow(marker[mp],-1,p)
    for h,j in enumerate(others):S[j,h+1]=1;S[mp,h+1]=(-marker[j]*pow(marker[mp],-1,p))%p
    aligned=F*S;assert [int(aligned[1,j])for j in range(n)]==[1]+[0]*(n-1);ctx=nmod_mpoly_ctx.get(tuple('z'+str(i)for i in range(n)),p);z=ctx.gens();images=[sum((int(aligned[i,j])*z[j]for j in range(n)),ctx.constant(0))for i in range(8)];Q=[pt.poly(s,NAMES).compose(*images)for s in geom['adapted_quadrics']];bm=[(0,)+tuple(ix.count(j)for j in range(n-1))for ix in itertools.combinations_with_replacement(range(n-1),2)];M=nmod_mat([[int(q.to_dict().get(m,0))for q in Q]for m in bm],p);bound=[2,2,3][ri]
    if M.rank()!=bound:return {'status':'BINARY_OR_TERNARY_RESTRICTION_LOWER_MISSING','root':ri,'actual':M.rank(),'upper':bound,'cubic_diagnostic':c}
    basis=pivots(M);br=pivots(nmod_mat([[M[i,j]for j in basis]for i in range(len(bm))],p).transpose());B=nmod_mat([[M[i,j]for j in basis]for i in br],p);delta=int(B.det());assert delta;inv=B.inv();linears=[]
    for j,q in enumerate(Q):
        co=inv*nmod_mat([[M[i,j]]for i in br],p);v=q-sum((int(co[h,0])*Q[i]for h,i in enumerate(basis)),ctx.constant(0));assert all(not a for m,a in v.to_dict().items()if not m[0]);linears.append([int(v.to_dict().get(tuple(int(i==0)+int(i==h)for i in range(n)),0))for h in range(n)])
    L=nmod_mat(linears,p);lr=L.rank();recipe={'kernel':frame,'marker_pivot':mp,'marker_pivot_value':marker[mp],'restriction_basis_Q':basis,'restriction_pivot_monomials':br,'restriction_minor':delta,'restriction_upper_from_point_or_line':bound,'linear_row_rank_control':lr}
    if lr==n:
        rows=pivots(L.transpose());v=int(nmod_mat([linears[i]for i in rows],p).det());assert v
        return {'status':'INTRINSIC_KERNEL_EXCLUDED','method':'full_rank_positive_marker_linears','root':ri,'recipe':recipe,'linear_rows':rows,'minor':v}
    if lr==n-1:
        rows=pivots(L.transpose());T=[linears[i]for i in rows];Y=[((-1)**j)*int(nmod_mat([[row[h]for h in range(n)if h!=j]for row in T],p).det())%p for j in range(n)];normal=next(j for j,c in enumerate(Y)if c);Y=[c*pow(Y[normal],-1,p)%p for c in Y];adapted=[sum(int(aligned[i,j])*Y[j]for j in range(n))%p for i in range(8)];badQ=next((j for j,q in enumerate(Q)if int(q(*Y))),None)
        if badQ is not None:return {'status':'INTRINSIC_KERNEL_EXCLUDED','method':'original_Q_at_necessary_point','root':ri,'recipe':recipe,'linear_rows':rows,'point_normalization_component':normal,'point':Y,'source_Q':badQ,'value':int(Q[badQ](*Y))}
        old9,pf=point_original(pt,geom,model,eight,adapted);bad=next((j for j,c in enumerate(pf)if c),None)
        if bad is not None:return {'status':'INTRINSIC_KERNEL_EXCLUDED','method':'original_Pf_at_necessary_point','root':ri,'recipe':recipe,'linear_rows':rows,'point_normalization_component':normal,'point':Y,'original_nine_point':old9,'original_Pf_index':bad,'original_Pf_value':pf[bad]}
        return {'status':'NECESSARY_POINT_PASSES_ALL15_BORDER_PF_RESIDUE','root':ri,'recipe':recipe,'point':Y,'original_nine_point':old9}
    if lr==n-2:
        rows=pivots(L.transpose());sub=nmod_mat([linears[i]for i in rows],p);C,info=kernel(sub,n-2);combined=aligned*C;bc=nmod_mpoly_ctx.get(('b0','b1'),p);b=bc.gens();adapted=[sum((int(combined[i,j])*b[j]for j in range(2)),bc.constant(0))for i in range(8)];qq=[pt.poly(s,NAMES).compose(*adapted)for s in geom['adapted_quadrics']];pf=binary_original(pt,geom,model,eight,adapted);polys=[]
        for kind,ps,degree in[('Q',qq,2),('Pf',pf,4)]:
            for j,q in enumerate(ps):
                co=[int(q.to_dict().get((degree-h,h),0))for h in range(degree+1)]
                if any(co):polys.append((kind,j,degree,co))
        for a,b0 in itertools.combinations(polys,2):
            d=sylvester(a[3],a[2],b0[3],b0[2],p)
            if d:return {'status':'INTRINSIC_KERNEL_EXCLUDED','method':'binary_original_Q_Pf_resultant','root':ri,'recipe':recipe,'linear_rows':rows,'two_dimensional_kernel':info,'first_polynomial':{'kind':a[0],'index':a[1],'degree':a[2]},'second_polynomial':{'kind':b0[0],'index':b0[1],'degree':b0[2]},'resultant_value':d}
        return {'status':'NO_NONZERO_BINARY_ORIGINAL_RESULTANT','root':ri,'recipe':recipe,'linear_rows':rows,'two_dimensional_kernel':info}
    return {'status':'POSITIVE_LINEAR_RANK_TOO_SMALL','root':ri,'recipe':recipe,'cubic_diagnostic':c}

def all_roots(pt,geom,model,eight):
    out=[witness(pt,geom,model,eight,ri)for ri in range(3)]
    return {'status':'ALL_INTRINSIC_KERNELS_EXCLUDED'if all(r['status']=='INTRINSIC_KERNEL_EXCLUDED'for r in out)else'SOME_INTRINSIC_KERNELS_UNRESOLVED','records':out}
