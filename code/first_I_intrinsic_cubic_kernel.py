"""Small finite rank witnesses in locally defined intrinsic pencil kernels.

These are lower-bound witnesses in specified irreducible coefficient fields.
The characteristic-zero upper bound comes from the explicit point/line.
"""
from flint import nmod_mat,nmod_mpoly_ctx
from first_I_cyclotomic_closed_point_lift import pivots

def witness(pt,geom,root_indices=(0,1,2)):
    names=('m0','m1')+tuple('s'+str(i)for i in range(6));Q=[pt.poly(s,names)for s in geom['adapted_quadrics']];E=[[pt.univariate(s)for s in row]for row in geom['matrix_E6x8']];roots=['(k+1)*u-1','(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1','k*((k+1)*tau-8*k-4)*u+8*k-2'];out=[]
    for ri,text in enumerate(roots):
        if ri not in root_indices:continue
        f=pt.univariate(text);N,D=(-int(f[0]))%pt.p,int(f[1]);assert N or D
        A=nmod_mat([[(int(e[0])*D+int(e[1])*N)%pt.p for e in row]for row in E],pt.p);rank=[5,5,4][ri];assert A.rank()==rank
        rows=pivots(A.transpose());B=nmod_mat([[A[i,j]for j in range(8)]for i in rows],pt.p);cols=pivots(B);free=[j for j in range(8)if j not in cols];T=nmod_mat([[A[i,j]for j in cols]for i in rows],pt.p);delta=int(T.det());assert delta
        other=nmod_mat([[A[i,j]for j in free]for i in rows],pt.p);C=-(T.inv()*other);frame=nmod_mat(8,len(free),pt.p)
        for h,j in enumerate(free):frame[j,h]=1
        for i,j in enumerate(cols):
            for h in range(len(free)):frame[j,h]=C[i,h]
        assert not any(int(c)for row in(A*frame).tolist()for c in row)
        n=len(free);ctx=nmod_mpoly_ctx.get(tuple('v'+str(i)for i in range(n)),pt.p);v=ctx.gens();images=[sum((int(frame[i,h])*v[h]for h in range(n)),ctx.constant(0))for i in range(8)];qq=[q.compose(*images)for q in Q]
        import itertools
        mons=[tuple(ix.count(i)for i in range(n))for ix in itertools.combinations_with_replacement(range(n),3)];products=[q*x for q in qq for x in v];M=nmod_mat([[int(p.to_dict().get(m,0))for p in products]for m in mons],pt.p);goal=[9,9,16][ri];actual=M.rank()
        if actual!=goal:
            P=pt.poly(geom['adapted_P'],names).compose(*images);marker=images[1]**3
            augmented=[]
            for target in[P,marker]:augmented.append(nmod_mat([[int(p.to_dict().get(m,0))for p in products+[target]]for m in mons],pt.p).rank())
            return {'status':'CUBIC_RANK_WITNESS_MISSING','root':ri,'actual':actual,'goal':goal,'P_augmented_rank':augmented[0],'marker_cube_augmented_rank':augmented[1]}
        mr=pivots(M.transpose());mc=pivots(nmod_mat([[M[i,j]for j in range(len(products))]for i in mr],pt.p));minor=int(nmod_mat([[M[i,j]for j in mc]for i in mr],pt.p).det());assert minor
        out.append({'root_index':ri,'homogeneous_root':[N,D],'pencil_rows':rows,'pencil_columns':cols,'pencil_minor':delta,'kernel_free_columns':free,'kernel_dimension':n,'cubic_source_rank':actual,'cubic_minor_rows':mr,'cubic_minor_columns':mc,'cubic_minor_value':minor})
    return {'status':'ALL_THREE_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES'if tuple(root_indices)==(0,1,2)else'SELECTED_INTRINSIC_CUBIC_RANK_LOWER_WITNESSES','records':out}
