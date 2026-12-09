"""A different relation basis,without increasing the exhausteddegree8budget.

Find6 low-degree polynomial vectors in the exact annihilator of10 known
right-kernelcolumns of W. QQ coefficient systems <=2m cells,degree<=8,
original field100/40000bits/120s stages/600s total/2GiB unchanged.
This computes R2 membership and independence,not AS regularity.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mat,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Element
from first_I_diagonal_H_zero_Pzero_square_parameter_descent import make as source_tensor
from first_I_diagonal_LM_zero_Pzero_tensor import rref
from first_I_diagonal_L0_exact_original_linears import pivots
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def make():
    start=time.monotonic();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,s,W,source=source_tensor();stage();wr,pc,ri,pv=rref(W,B);assert len(wr)==6;free=[j for j in range(16)if j not in pc];ann=[];ascales=[]
    for j in free:
        v=[B.zero]*16;v[j]=B.one
        for i,k in enumerate(pc):v[k]=-wr[i][j]
        rr,sc=primitive(dict(enumerate(v)),B);row=[rr[k]for k in range(16)];assert row[j]and all(not row[k]for k in free if k!=j);assert all(not sum((c*d for c,d in zip(old,row)),B.zero)for old in W);ann.append(row);ascales.append(sc)
    terms={};D=0
    for j,row in enumerate(ann):
        for k,c in enumerate(row):
            assert c.den==B.context.constant(1)
            for side,q in enumerate([c.real,c.imag]):
                for(e,),a in q.to_dict().items():terms[(k,j,side,int(e))]=a;D=max(D,int(e))
    p=1009;iv=469;sv=4;mod=lambda c:int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p if c else 0;attempts=[];selected=None
    for d in[0,1,2,3,4,6,8]:
        stage();N=32*(d+1);L=D+d+1;m=20*L
        if m*N>2000000:attempts.append({'degree':d,'status':'RETAINED2M_CELL_GATE'});break
        A=[[fmpq(0)]*N for _ in range(m)]
        for(k,j,side,e),c in terms.items():
            for a in range(d+1):
                re=k*(d+1)+a;im=(16+k)*(d+1)+a;A[(side*10+j)*L+e+a][re]+=c;A[((1-side)*10+j)*L+e+a][im]+=c*(-1 if side else 1)
        FM=nmod_mat([[mod(c)for c in row]for row in A],p);RR,rank=FM.rref();pcs=[next(j for j in range(N)if RR[i,j])for i in range(rank)];fr=[j for j in range(N)if j not in pcs];vals=[]
        for j in fr:
            vv=[0]*N;vv[j]=1
            for i,k in enumerate(pcs):vv[k]=-int(RR[i,j])%p
            vals.append([sum((vv[k*(d+1)+a]+iv*vv[(16+k)*(d+1)+a])*pow(sv,a,p)for a in range(d+1))%p for k in range(16)])
        evcols=pivots(nmod_mat(list(map(list,zip(*vals))),p))if vals else[];attempts.append({'degree':d,'shape':[m,N],'finite_coefficient_rank':rank,'finite_relation_evaluation_rank':len(evcols)});print('H_ZERO_LOW_DEGREE_RELATION_ANSATZ',attempts[-1],'seconds',time.monotonic()-start,flush=True)
        if len(evcols)>=6:selected=d,A,pcs,[fr[j]for j in evcols[:6]],m,N;break
    assert selected,('declareddegree8relation budget exhausted',attempts);d,A,pcs,fc,m,N=selected;stage();rr=pivots(nmod_mat([[mod(A[i][j])for i in range(m)]for j in pcs],p));assert len(rr)==len(pcs);AA=fmpq_mat([[A[i][j]for j in pcs]for i in rr]);TT=fmpq_mat([[-A[i][j]for j in fc]for i in rr]);Y=AA.solve(TT,algorithm='dixon');assert AA*Y==TT;assert fmpq_mat([[A[i][j]for j in pcs]for i in range(m)])*Y==fmpq_mat([[-A[i][j]for j in fc]for i in range(m)]);relations=[];vectors=[];evals=[]
    for j,k in enumerate(fc):
        v=[fmpq(0)]*N;v[k]=1
        for i,kk in enumerate(pcs):v[kk]=Y[i,j]
        row=[]
        for k in range(16):
            re=B.context.from_dict({(a,):v[k*(d+1)+a]for a in range(d+1)if v[k*(d+1)+a]});im=B.context.from_dict({(a,):v[(16+k)*(d+1)+a]for a in range(d+1)if v[(16+k)*(d+1)+a]});row.append(Element(B,GaussianMultivariateFraction(B.native,re,im,B.context.constant(1))))
        assert all(not sum((a*b for a,b in zip(row,col)),B.zero)for col in ann);relations.append(row);vectors.append(v);evals.append([sum((mod(v[k*(d+1)+a])+iv*mod(v[(16+k)*(d+1)+a]))*pow(sv,a,p)for a in range(d+1))%p for k in range(16)])
    ecols=pivots(nmod_mat(evals,p));assert len(ecols)==6;det=int(nmod_mat([[row[j]for j in ecols]for row in evals],p).det());assert det;assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for v in vectors for c in v);out={'status':'EXACT_SIX_LOW_DEGREE_QQi_s_POLYNOMIAL_RELATIONS_SPAN_ACTUAL_H_ZERO_R2','source_tensor':source,'actual_W_rank6_rref':[[encode(c)for c in row]for row in wr],'W_pivot_columns':pc,'ten_primitive_annihilator_columns':[[encode(c)for c in row]for row in ann],'annihilator_scalars':[encode(c)for c in ascales],'all_actual_W_times_ten_columns_zero_exact':True,'ten_annihilator_independence':'Their10freecoordinates form a nonzero diagonal,so rank10 overQQ(i)(s).','annihilator_coordinate_degree':D,'six_relation_degree':d,'all_bounded_coefficient_attempts':attempts,'positive_QQ_coefficient_system_shape':[m,N],'positive_pivot_rows':rr,'positive_pivot_columns':pcs,'positive_six_free_columns':fc,'six_full_QQ_vectors':[[str(c)for c in v]for v in vectors],'six_actual_relations':[[encode(c)for c in row]for row in relations],'all_six_relations_times_ten_columns_zero_exact':True,'proper_independence_place':{'p':p,'s':sv,'i':iv,'actual6minor_columns':ecols,'actual6minor':det,'six_by16_values':evals},'source_relation_space_equality':'OriginalWrank6;tenindependentannihilatorcolumns are its whole rightkernel;each newrelationannihilatesthem andsixareindependent,so theirgenericrowspaceEXACTLYequalsoriginalR2.','base_max_degree':B.max_degrees,'base_products':B.multiplications};(ROOT/'work/first_I_diagonal_H_zero_Pzero_small_polynomial_relations.json').write_text(json.dumps(out,indent=2)+'\n');assert time.monotonic()-start<600;signal.alarm(0);print('H_ZERO_LOW_DEGREE_SIX_RELATIONS_PASS','degree',d,'source_ann_degree',D,'seconds',time.monotonic()-start,flush=True);return B,s,relations,out


if __name__=='__main__':make()
