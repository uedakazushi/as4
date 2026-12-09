"""Positive complete row frame,with every omitted row independently checked.

Stored matrices:<=1665 rows,<=715 columns,<=1m entries. All original
relations are streamed in batches<=256,not stored as one oversized matrix.
Finite primes choose a frame only;QQ ranks and all original products decide.
"""
import itertools
from flint import fmpq,fmpq_mat,nmod_mat


def projection(M):
    assert M.nrows()<=1665 and M.ncols()<=715 and M.nrows()*M.ncols()<=1000000
    R,rank=M.rref();piv=[next(j for j in range(M.ncols())if R[i,j])for i in range(rank)];free=[j for j in range(M.ncols())if j not in piv];B=fmpq_mat(M.ncols(),len(free))
    for i,j in enumerate(free):B[j,i]=1
    for i,p in enumerate(piv):
        for j,c in enumerate(free):B[p,j]=-R[i,c]
    assert M*B==fmpq_mat(M.nrows(),len(free));return B,rank


def complete_frame(row_factory,count,width):
    assert count<=2000 and width<=500
    initial=min(256,count);first=list(itertools.islice(row_factory(),initial));assert len(first)==initial
    base=fmpq_mat(first);B,rank=projection(base);remaining=count-initial;assert remaining<=1665
    if not remaining:return base,{'all_original_candidate_relations':count,'positive_frame_original_indices':list(range(initial)),'all_original_rows_annihilate_frame_projection':True}
    residual=fmpq_mat(remaining,B.ncols());position=0;it=itertools.islice(row_factory(),initial,None)
    while True:
        batch=list(itertools.islice(it,256))
        if not batch:break
        C=fmpq_mat(batch);assert C.nrows()*C.ncols()<=1000000;E=C*B
        for i in range(E.nrows()):
            for j in range(E.ncols()):residual[position+i,j]=E[i,j]
        position+=len(batch)
    assert position==remaining;missing=residual.rank();chosen=[]
    if missing:
        selected=None
        for p in[1009,1013,1019,1021,1031,1033,1039,1049]:
            if any(int(residual[i,j].denominator)%p==0 for i in range(remaining)for j in range(residual.ncols())):continue
            chosen=[]
            for start in range(0,remaining,256):
                ids=chosen+list(range(start,min(start+256,remaining)));A=nmod_mat([[int(residual[i,j].numerator)%p*pow(int(residual[i,j].denominator)%p,-1,p)%p for j in range(residual.ncols())]for i in ids],p);E,rr=A.transpose().rref();piv=[next(j for j in range(len(ids))if E[i,j])for i in range(rr)];chosen=[ids[j]for j in piv]
            if len(chosen)==missing:selected=chosen;break
        assert selected is not None,'bounded good-prime frame selection';chosen=selected
    indices=list(range(initial))+[initial+j for j in chosen];wanted=set(indices);rows=[row for i,row in enumerate(row_factory())if i in wanted];M=fmpq_mat(rows);final,fullrank=projection(M);assert fullrank==rank+missing
    it=iter(row_factory());checked=0
    while True:
        batch=list(itertools.islice(it,256))
        if not batch:break
        C=fmpq_mat(batch);assert C*final==fmpq_mat(len(batch),final.ncols());checked+=len(batch)
    assert checked==count
    return M,{'all_original_candidate_relations':count,'positive_frame_original_indices':indices,'initial_frame_rank':rank,'missing_frame_rank':missing,'all_original_rows_annihilate_frame_projection':True}
