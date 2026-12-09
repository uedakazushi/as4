"""Necessary second-root marker point from two positive linear relations.

Every operation defines the same rational Cramer recipe in the coefficient
field. Its finite residue proves nonzero minors/Pfaffians,not zero identities.
Binary restriction rank<=2 comes from the exact universal common point X.
"""
import itertools
from flint import nmod_mat,nmod_mpoly_ctx
from first_I_cyclotomic_closed_point_lift import pivots

def witness(pt,geom,model,eight):
    p=pt.p;names=('m0','m1')+tuple('s'+str(i)for i in range(6));E=[[pt.univariate(s)for s in row]for row in geom['matrix_E6x8']];f=pt.univariate('(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1');N,D=(-int(f[0]))%p,int(f[1]);A=nmod_mat([[(int(e[0])*D+int(e[1])*N)%p for e in row]for row in E],p);assert A.rank()==5;rows=pivots(A.transpose());cols=pivots(nmod_mat([[A[i,j]for j in range(8)]for i in rows],p));free=[j for j in range(8)if j not in cols];T=nmod_mat([[A[i,j]for j in cols]for i in rows],p);delta=int(T.det());assert delta;B=nmod_mat([[A[i,j]for j in free]for i in rows],p);C=-(T.inv()*B);F=nmod_mat(8,3,p)
    for h,j in enumerate(free):F[j,h]=1
    for i,j in enumerate(cols):
        for h in range(3):F[j,h]=C[i,h]
    marker=[int(F[1,j])for j in range(3)];mp=next((j for j,c in enumerate(marker)if c),None)
    if mp is None:return {'status':'NO_MARKER_CHART_AT_THIS_RESIDUE'}
    others=[j for j in range(3)if j!=mp];S=nmod_mat(3,3,p);S[mp,0]=pow(marker[mp],-1,p)
    for h,j in enumerate(others):S[j,h+1]=1;S[mp,h+1]=(-marker[j]*pow(marker[mp],-1,p))%p
    aligned=F*S;assert [int(aligned[1,j])for j in range(3)]==[1,0,0];ctx=nmod_mpoly_ctx.get(('z0','z1','z2'),p);z=ctx.gens();images=[sum((int(aligned[i,j])*z[j]for j in range(3)),ctx.constant(0))for i in range(8)];Q=[pt.poly(s,names).compose(*images)for s in geom['adapted_quadrics']];binarymons=[(0,2,0),(0,1,1),(0,0,2)];M=nmod_mat([[int(q.to_dict().get(m,0))for q in Q]for m in binarymons],p)
    if M.rank()!=2:return {'status':'BINARY_RESTRICTION_RANK_NOT_TWO','rank':M.rank()}
    basis=pivots(M);br=pivots(nmod_mat([[M[i,j]for j in basis]for i in range(3)],p).transpose());bmat=nmod_mat([[M[i,j]for j in basis]for i in br],p);bd=int(bmat.det());assert bd;inv=bmat.inv();linears=[];relations=[]
    for i,q in enumerate(Q):
        co=inv*nmod_mat([[M[j,i]]for j in br],p);f=q-sum((int(co[h,0])*Q[j]for h,j in enumerate(basis)),ctx.constant(0));assert all(not c for m,c in f.to_dict().items()if not m[0]);row=[int(f.to_dict().get(tuple(int(j==0)+int(j==h)for j in range(3)),0))for h in range(3)];linears.append(row);relations.append([int(co[h,0])for h in range(2)])
    chosen=None
    for i,j in itertools.combinations(range(15),2):
        a,b=linears[i],linears[j];Y=[(a[1]*b[2]-a[2]*b[1])%p,(a[2]*b[0]-a[0]*b[2])%p,(a[0]*b[1]-a[1]*b[0])%p]
        if Y[0]:chosen=i,j,Y;break
    if chosen is None:return {'status':'NO_ISOLATED_MARKER_POINT_FROM_TWO_LINEAR_RELATIONS'}
    i,j,Y=chosen;linear_delta=Y[0];Y=[c*pow(linear_delta,-1,p)%p for c in Y];adapted=[sum(int(aligned[a,h])*Y[h]for h in range(3))%p for a in range(8)];assert adapted[1]==1
    old8=[int(pt.poly(s,names)(*adapted))for s in geom['original_eight_images']];old9=[int(pt.poly(s,tuple('u'+str(h)for h in range(8)))(*old8))for s in eight['images']];P=int(pt.poly(model['P'],tuple('w'+str(h)for h in range(9)))(*old9));values=[int(pt.poly(s,tuple('w'+str(h)for h in range(9)))(*old9))for s in model['border_Phi']];bad=next((h for h,c in enumerate(values)if c),None)
    if bad is None:return {'status':'ALL15_ORIGINAL_BORDER_PF_VANISH_AT_NECESSARY_POINT','P_value':P,'adapted_point':adapted,'original_point':old9}
    return {'status':'ORIGINAL_BORDER_PF_NONZERO_AT_NECESSARY_MARKER_POINT','pencil_rows':rows,'pencil_columns':cols,'pencil_minor':delta,'kernel_free_columns':free,'marker_pivot':mp,'marker_pivot_value':marker[mp],'binary_basis_Q':basis,'binary_pivot_rows':br,'binary_minor':bd,'positive_linear_relation_Q_indices':[i,j],'positive_relation_coefficients':[relations[i],relations[j]],'linear_minor':linear_delta,'marker_chart_point':Y,'adapted_eight_point':adapted,'original_nine_point':old9,'original_P_value':P,'original_border_Pf_index':bad,'original_border_Pf_value':values[bad],'all15_adapted_Q_vanish_control':all(not int(q(*Y))for q in Q)}
