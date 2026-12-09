#!/usr/bin/env python3
"""Actual original tensor/relations at P=0 candidate v2,r3,t5.
Exact QQ(i) degree2/3 Hilbert dimensions;no AS sufficiency from low degrees.
"""
import json,time
from flint import fmpq,fmpq_poly,fmpq_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_pencil_boundary_field import Field


def run():
    start=time.monotonic();work=ROOT/'work/first_I_Pzero_v2_relation_probe';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    F=Field({'field_polynomial':[1,0,1],'tau_numerator':[0],'tau_denominator':[1]});i=F.k;one=F.one;zero=F.zero
    source=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');from flint import fmpq_mpoly_ctx,fmpq_mpoly
    qc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=fmpq(29,3),fmpq(55,9),fmpq(5);Phi=[[zero for b in range(12)]for a in range(12)]
    import itertools
    for(a,b),row in zip(itertools.combinations(range(12),2),source['global_kernel_numerator']):Phi[a][b]=fmpq_poly([fmpq_mpoly(row[2],qc)(x,y,t)]);Phi[b][a]=-Phi[a][b]
    frame=[[zero for b in range(16)]for a in range(12)]
    specs=[[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,fmpq(1,2)),(13,fmpq(1,2)),(0,fmpq(-1))],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,fmpq(1)),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,fmpq(1)),(10,fmpq(1)),(0,x),(2,y/2),(8,y/2),(6,t/2),(9,t/2)]]
    for a,spec in enumerate(specs):
        for b,c in spec:frame[a][b]=fmpq_poly([c])
    for a,(u,v)in enumerate(itertools.combinations(range(4),2),6):frame[a][4*u+v]=i;frame[a][4*v+u]=-i
    W=[[zero for b in range(16)]for a in range(16)]
    for a in range(16):
        for b in range(16):W[a][b]=sum((F.mul(frame[u][a],F.mul(Phi[u][v],frame[v][b]))for u in range(12)for v in range(12)if frame[u][a]and Phi[u][v]and frame[v][b]),zero)%F.G
    def rref(rows):
        R=[r[:]for r in rows];rank=0;piv=[]
        for j in range(len(R[0])):
            at=next((u for u in range(rank,len(R))if R[u][j]),None)
            if at is None:continue
            R[rank],R[at]=R[at],R[rank];v=F.inv(R[rank][j]);R[rank]=[F.mul(a,v)for a in R[rank]]
            for u in range(len(R)):
                if u==rank or not R[u][j]:continue
                c=R[u][j];R[u]=[(a-F.mul(c,b))%F.G for a,b in zip(R[u],R[rank])]
            piv.append(j);rank+=1
            if rank==len(R):break
        return R[:rank],piv
    R,piv=rref(W);assert len(R)==6
    def rational_block(rows):
        n,m=len(rows),len(rows[0]);M=fmpq_mat(2*n,2*m)
        for a,row in enumerate(rows):
            for b,z in enumerate(row):
                M[2*a,2*b]=z[0];M[2*a,2*b+1]=-z[1];M[2*a+1,2*b]=z[1];M[2*a+1,2*b+1]=z[0]
        return M
    degree3=[]
    for rel in R:
        for a in range(4):
            for side in[0,1]:
                row=[zero]*64
                for b,z in enumerate(rel):row[16*a+b if side==0 else 4*b+a]=z
                degree3.append(row)
    rank3q=rational_block(degree3).rank();assert rank3q%2==0;dim3=64-rank3q//2
    report={'status':'EXACT_PZERO_V2_ORIGINAL_RELATION_HILBERT_PROBE','r':3,'t':5,'x':str(x),'y':str(y),'original_v':[0,0,1]+[0]*9,'field':'QQ(i),i^2+1=0','relation_monomials':[list(w)for w in itertools.product(range(4),repeat=2)],'six_original_relation_rows':[[F.encode(c)for c in row]for row in R],'relation_pivots':piv,'degree2_dimension':10,'degree3_dimension':dim3,'degree3_relation_rank_Qi':rank3q//2,'limits':['A low-degree Hilbert match never proves Koszulness or AS regularity.','The original tensor is reconstructed with the same source frame;Pzero candidate family and AS status require separate proof.']}
    (work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'A3',dim3,'R pivots',piv,'seconds',time.monotonic()-start,flush=True);return report
if __name__=='__main__':run()
