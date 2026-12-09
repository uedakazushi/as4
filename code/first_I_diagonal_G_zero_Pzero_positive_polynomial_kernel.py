"""Positive low-degree polynomial kernel; no RF-coordinate gate increase.

After RF/polynomial-row degree stops102/101/122,solve a DIFFERENT finite
QQ coefficient system for6 independent cubic syzygies.120s stages/600s total,
2GiB/2m cells,original coordinate100degree/40000bits,ansatzdegree<=8.
Finite pivots select six columns only; all QQ rows are multiplied back.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mat,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Element
from first_I_diagonal_h1_G_zero_balanced_tensors import construct
from first_I_diagonal_LM_zero_Pzero_tensor import rref
from first_I_primitive_tower_rows import primitive,encode
from first_I_diagonal_L0_exact_original_linears import pivots
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,F,E,r,one,n,eta,rho,v,C,W,R,P,source=construct('Pzero');assert all(not c.a.b and not c.b for row in W for c in row);W=[[c.a.a for c in row]for row in W];wr,wp,wi,wv=rref(W,B);assert len(wr)==6;rels=[];scales=[];S=[]
    for ix in wi:
        row,scale=primitive(dict(enumerate(W[ix])),B);rel=[row[j]for j in range(16)];assert all(c==scale*a for c,a in zip(W[ix],rel));rels.append(rel);scales.append(scale)
        for j in range(4):
            a=[B.zero]*64;b=a[:]
            for k,c in enumerate(rel):a[16*j+k]=c;b[4*k+j]=c
            S.extend([a,b])
    terms={};D=0
    for k,row in enumerate(S):
        for w,c in enumerate(row):
            assert c.den==B.context.constant(1)
            for side,q in enumerate([c.real,c.imag]):
                for (e,),a in q.to_dict().items():terms[(k,w,side,int(e))]=a;D=max(D,int(e))
    p=1009;im=469;rv=2;attempts=[];selected=None
    mod=lambda c:int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p if c else 0
    for d in[0,1,2,3,4,6,8]:
        stage();N=96*(d+1);L=D+d+1;m=128*L
        if N*m>2000000:attempts.append({'degree':d,'status':'RETAINED2M_CELL_GATE'});break
        A=[[fmpq(0)]*N for _ in range(m)]
        for(k,w,side,e),c in terms.items():
            for a in range(d+1):
                re=k*(d+1)+a;ii=(48+k)*(d+1)+a
                A[(side*64+w)*L+e+a][re]+=c
                A[((1-side)*64+w)*L+e+a][ii]+=c*(-1 if side else 1)
        Fm=nmod_mat([[mod(c)for c in row]for row in A],p);RR,rank=Fm.rref();pc=[next(j for j in range(N)if RR[i,j])for i in range(rank)];free=[j for j in range(N)if j not in pc];K=[]
        for j in free:
            vec=[0]*N;vec[j]=1
            for i,k in enumerate(pc):vec[k]=-int(RR[i,j])%p
            K.append([sum((vec[k*(d+1)+a]+im*vec[(48+k)*(d+1)+a])*pow(rv,a,p)for a in range(d+1))%p for k in range(48)])
        KP=nmod_mat(list(map(list,zip(*K))),p)if K else nmod_mat(48,0,p);evalcols=pivots(KP)if K else[];attempts.append({'degree':d,'shape':[m,N],'finite_coefficient_rank':rank,'finite_evaluated_kernel_rank':len(evalcols)});print('G_ZERO_POLYNOMIAL_KERNEL_ANSATZ',attempts[-1],'seconds',time.monotonic()-start,flush=True)
        if len(evalcols)>=6:selected=d,A,pc,[free[j]for j in evalcols[:6]],L;break
    assert selected,('declareddegree8/2m-cell ansatz budget exhausted',attempts);d,A,pc,fc,L=selected;N=len(A[0]);m=len(A);rank=len(pc);stage();FM=nmod_mat([[mod(A[i][j])for i in range(m)]for j in pc],p);pr=pivots(FM);assert len(pr)==rank;AA=fmpq_mat([[A[i][j]for j in pc]for i in pr]);TT=fmpq_mat([[-A[i][j]for j in fc]for i in pr]);Y=AA.solve(TT,algorithm='dixon');assert AA*Y==TT;full=fmpq_mat(m,rank);target=fmpq_mat(m,6)
    for i in range(m):
        for j,k in enumerate(pc):full[i,j]=A[i][k]
        for j,k in enumerate(fc):target[i,j]=-A[i][k]
    assert full*Y==target,'positive six kernel columns fail unused QQ coefficient rows';ks=[]
    for j,k in enumerate(fc):
        vec=[fmpq(0)]*N;vec[k]=1
        for i,kk in enumerate(pc):vec[kk]=Y[i,j]
        ks.append(vec)
    KE=[[sum((mod(vec[k*(d+1)+a])+im*mod(vec[(48+k)*(d+1)+a]))*pow(rv,a,p)for a in range(d+1))%p for k in range(48)]for vec in ks];assert nmod_mat(KE,p).rank()==6;kkcols=pivots(nmod_mat(KE,p));positive_det=int(nmod_mat([[row[j]for j in kkcols]for row in KE],p).det());assert positive_det
    polys=[]
    for vec in ks:
        row=[]
        for k in range(48):
            re=B.context.from_dict({(a,):vec[k*(d+1)+a]for a in range(d+1)if vec[k*(d+1)+a]});impart=B.context.from_dict({(a,):vec[(48+k)*(d+1)+a]for a in range(d+1)if vec[(48+k)*(d+1)+a]});row.append(Element(B,GaussianMultivariateFraction(B.native,re,impart,B.context.constant(1))))
        assert all(not sum((S[k][w]*row[k]for k in range(48)),B.zero)for w in range(64));polys.append(row)
    assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for vec in ks for c in vec);out={'status':'EXACT_SIX_QQi_r_INDEPENDENT_POSITIVE_POLYNOMIAL_CUBIC_SYZYGIES_G_ZERO_PZERO','original_tensor_source':source,'actual_original_W_basis_rows':wi,'actual_W_rank6_RREF':[[encode(c)for c in row]for row in wr],'primitive_relations':[[encode(c)for c in row]for row in rels],'exact_primitive_row_scalars':[encode(c)for c in scales],'source_degree':D,'ansatz_degree':d,'all_bounded_ansatz_diagnostics':attempts,'coefficient_system_shape':[m,N],'coefficient_pivot_columns':pc,'coefficient_pivot_rows':pr,'selected_six_free_columns':fc,'six_full_positive_QQ_kernel_vectors':[[str(c)for c in vec]for vec in ks],'independent_proper_evaluation':{'p':p,'r':rv,'i':im,'six_by_48_values':KE,'rank':6,'actual_six_by_six_columns':kkcols,'actual_six_by_six_determinant':positive_det},'six_actual_polynomial_kernels':[[encode(c)for c in row]for row in polys],'fresh_original_64_polynomial_products_zero_for_all6':True,'generic_cubic_source_rank_upper_bound':42,'all_closed_original_extension':'All full128 cubic-source rows from actual W span these48 overQQ(i)(r),since W hasrank6 with the displayedactualbasis.Every43minor of the regular original128x64 source thusvanishes identically;its rank is<=42at everyallowedclosedvalue.If actualWrank6,quadraticA3>=22;otherwise targetE2rank6alreadyfails.','base_coordinate_max_degree':B.max_degrees,'base_products':B.multiplications};(ROOT/'work/first_I_diagonal_G_zero_Pzero_positive_polynomial_kernel.json').write_text(json.dumps(out,indent=2)+'\n');assert time.monotonic()-start<600;signal.alarm(0);print('G_ZERO_POSITIVE_SIX_POLYNOMIAL_KERNEL_PASS','degree',d,'shape',m,N,'seconds',time.monotonic()-start,flush=True);return out


if __name__=='__main__':run()
