"""Use4 universal cyclic syzygies and seek ONLY2 extra positive kernels.

Different structural method after6-uniform-polynomial-degree8 exhaustion.
All acceptedfieldcoordinates<=100/40000bits;scalar6x6 coordinate solve uses
retained1600domain.2m QQ cells,degree8 extra ansatz,120s/600s/2GiB unchanged.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mat,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Element
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_diagonal_H_zero_Pzero_small_polynomial_relations import make as source_relations
from first_I_diagonal_L0_exact_original_linears import pivots
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,s,rr,source=source_relations();stage();rels=[];rscales=[];S=[]
    for row in rr:
        v,sc=primitive(dict(enumerate(row)),B);rel=[v[j]for j in range(16)];assert all(a==sc*b for a,b in zip(row,rel));rels.append(rel);rscales.append(sc)
        for j in range(4):
            a=[B.zero]*64;b=a[:]
            for k,c in enumerate(rel):a[16*j+k]=c;b[4*k+j]=c
            S.extend([a,b])
    def dec(c):
        pol=lambda q:B.context.from_dict({tuple(m):fmpq(v)for m,v in q});return B(GaussianMultivariateFraction(B.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
    W=[[dec(c)for c in row]for row in source['source_tensor']['s_tensor']];p=1009;iv=469;sv=4;mod=lambda c:int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p if c else 0
    def sample(c):
        ev=lambda q:sum(mod(a)*pow(sv,int(m[0]),p)for m,a in q.to_dict().items())%p
        return(ev(c.real)+iv*ev(c.imag))*pow(ev(c.den),-1,p)%p
    Rf=nmod_mat([[sample(c)for c in row]for row in rels],p);words=pivots(Rf);assert len(words)==6;K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));A=[[lift(rels[j][k])for j in range(6)]+[lift(W[r][k])for r in range(16)]for k in words];saved=[row[:]for row in A]
    for j in range(6):
        k=next(i for i in range(j,6)if A[i][j]);A[j],A[k]=A[k],A[j];a=A[j][j];A[j]=[c/a for c in A[j]]
        for i in range(6):
            if i!=j and A[i][j]:a=A[i][j];A[i]=[x-a*y for x,y in zip(A[i],A[j])]
    Y=[row[6:]for row in A];assert all(sum((lift(rels[i][k])*Y[i][r]for i in range(6)),K.zero)==lift(W[r][k])for r in range(16)for k in range(16));std=[];stdsc=[]
    for a in range(4):
        vec=[]
        for i in range(6):
            for j in range(4):vec.extend([Y[i][4*a+j],-K(sp.I)*Y[i][4*j+a]])
        vv,sc=primitive(dict(enumerate(vec)),K);row=[B(GaussianMultivariateFraction(B.native,vv[k].real,vv[k].imag,vv[k].den))for k in range(48)];assert all(not sum((S[k][w]*row[k]for k in range(48)),B.zero)for w in range(64));std.append(row);stdsc.append(sc)
    evalstd=[[sample(c)for c in row]for row in std];assert nmod_mat(evalstd,p).rank()==4;terms={};D=0
    for k,row in enumerate(S):
        for w,c in enumerate(row):
            assert c.den==B.context.constant(1)
            for side,q in enumerate([c.real,c.imag]):
                for(e,),a in q.to_dict().items():terms[(k,w,side,int(e))]=a;D=max(D,int(e))
    attempts=[];selected=None
    for d in[0,1,2,3,4,6,8]:
        stage();N=96*(d+1);L=D+d+1;m=128*L
        if m*N>2000000:attempts.append({'degree':d,'status':'RETAINED2M_CELL_GATE'});break
        A=[[fmpq(0)]*N for _ in range(m)]
        for(k,w,side,e),c in terms.items():
            for a in range(d+1):
                re=k*(d+1)+a;im=(48+k)*(d+1)+a;A[(side*64+w)*L+e+a][re]+=c;A[((1-side)*64+w)*L+e+a][im]+=c*(-1 if side else 1)
        FM=nmod_mat([[mod(c)for c in row]for row in A],p);NF,rank=FM.rref();pc=[next(j for j in range(N)if NF[i,j])for i in range(rank)];free=[j for j in range(N)if j not in pc];chosen=[];evrows=evalstd[:];current=4
        for j in free:
            v=[0]*N;v[j]=1
            for i,k in enumerate(pc):v[k]=-int(NF[i,j])%p
            ev=[sum((v[k*(d+1)+a]+iv*v[(48+k)*(d+1)+a])*pow(sv,a,p)for a in range(d+1))%p for k in range(48)];rnk=nmod_mat(evrows+[ev],p).rank()
            if rnk>current:chosen.append(j);evrows.append(ev);current=rnk
            if current==6:break
        attempts.append({'degree':d,'shape':[m,N],'finite_coefficient_rank':rank,'finite_rank_of_standard4_plus_selected_extras':current});print('H_ZERO_TWO_EXTRA_SYZYGIES_ANSATZ',attempts[-1],'seconds',time.monotonic()-start,flush=True)
        if current==6:selected=d,A,pc,chosen,m,N;break
    assert selected,('declareddegree8 two-extra budget exhausted',attempts);d,A,pc,fc,m,N=selected;assert len(fc)==2;stage();pr=pivots(nmod_mat([[mod(A[i][j])for i in range(m)]for j in pc],p));assert len(pr)==len(pc);AA=fmpq_mat([[A[i][j]for j in pc]for i in pr]);TT=fmpq_mat([[-A[i][j]for j in fc]for i in pr]);QQY=AA.solve(TT,algorithm='dixon');assert AA*QQY==TT;assert fmpq_mat([[A[i][j]for j in pc]for i in range(m)])*QQY==fmpq_mat([[-A[i][j]for j in fc]for i in range(m)]);extras=[];vectors=[]
    for j,k in enumerate(fc):
        v=[fmpq(0)]*N;v[k]=1
        for i,kk in enumerate(pc):v[kk]=QQY[i,j]
        row=[]
        for k in range(48):
            re=B.context.from_dict({(a,):v[k*(d+1)+a]for a in range(d+1)if v[k*(d+1)+a]});im=B.context.from_dict({(a,):v[(48+k)*(d+1)+a]for a in range(d+1)if v[(48+k)*(d+1)+a]});row.append(Element(B,GaussianMultivariateFraction(B.native,re,im,B.context.constant(1))))
        assert all(not sum((S[k][w]*row[k]for k in range(48)),B.zero)for w in range(64));extras.append(row);vectors.append(v)
    six=std+extras;evals=[[sample(c)for c in row]for row in six];cols=pivots(nmod_mat(evals,p));assert len(cols)==6;det=int(nmod_mat([[row[j]for j in cols]for row in evals],p).det());assert det;assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for v in vectors for c in v);out={'status':'EXACT_GENERIC_H_ZERO_CUBIC_RANK_LE42_BY_FOUR_UNIVERSAL_AND_TWO_EXTRA_SYZYGIES','source_low_degree_relation_membership':source,'primitive_relation_basis':[[encode(c)for c in row]for row in rels],'primitive_relation_scalars':[encode(c)for c in rscales],'coordinate_extractor_word_columns':words,'all16_actual_W_rows_coordinates_in_R2':[[encode(c)for c in row]for row in Y],'all16by16_actual_relation_coordinate_products_exact':True,'four_universal_cyclic_syzygies':[[encode(c)for c in row]for row in std],'four_universal_primitive_scalars':[encode(c)for c in stdsc],'universal_formula':'k_a(left_i_j)=coords(W[4a+j])_i;k_a(right_i_j)=-i*coords(W[4j+a])_i,fromw_abcd=i*w_dabc.','extra_degree':d,'extra_positive_QQ_shape':[m,N],'extra_positive_pivot_rows':pr,'extra_positive_pivot_columns':pc,'extra_two_free_columns':fc,'extra_two_full_QQ_vectors':[[str(c)for c in v]for v in vectors],'extra_two_actual_polynomial_syzygies':[[encode(c)for c in row]for row in extras],'all_six_actual64_products_zero_exact':True,'all_bounded_extra_ansatz_diagnostics':attempts,'proper_independence_place':{'p':p,'s':sv,'i':iv,'actual6minor_columns':cols,'actual6minor':det,'six_by48_values':evals},'generic_actual_cubic_rank_upper_bound':42,'base_coordinate_max_degree':B.max_degrees,'coordinate_solve_scalar_max_degree':K.max_degrees};(ROOT/'work/first_I_diagonal_H_zero_Pzero_two_extra_cubic_syzygies.json').write_text(json.dumps(out,indent=2)+'\n');assert time.monotonic()-start<600;signal.alarm(0);print('H_ZERO_FOUR_PLUS_TWO_POSITIVE_SYZYGIES_PASS','extra_degree',d,'QQshape',m,N,'seconds',time.monotonic()-start,flush=True);return out


if __name__=='__main__':run()
