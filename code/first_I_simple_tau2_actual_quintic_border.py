#!/usr/bin/env python3
"""Exact degree5 by I5=I4*V+A3*R,using full QQ coefficient components.

Each matrix<=1m entries,120s/field,2GiB,600s whole. All matrices are
finite degree quotient calculations;dimension56 is not AS sufficiency.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT


def quartic_data(g,R):
    d=g.degree();Z=fmpq_poly([]);theta=fmpq_poly([0,1]);words=list(itertools.product(range(4),repeat=3));where={w:i for i,w in enumerate(words)};cubic=[]
    for r in R:
        for side in[0,1]:
            for a in range(4):
                row=[Z]*64
                for j,c in enumerate(r):
                    if c:w=(j//4,j%4);w=(a,)+w if side==0 else w+(a,);row[where[w]]=c
                cubic.append(row)
    A=fmpq_mat(48*d,64*d)
    for i,row in enumerate(cubic):
        for j,c in enumerate(row):
            if c:
                for k in range(d):
                    p=(c*theta**k)%g
                    for l in range(d):A[i*d+k,j*d+l]=p[l]
    echelon,rank=A.rref();assert rank==44*d;piv=[next(j for j in range(64*d)if echelon[i,j])for i in range(rank)];free=[j for j in range(64*d)if j not in piv];dim=len(free);assert dim==20*d
    B=fmpq_mat(64*d,dim)
    for i,j in enumerate(free):B[j,i]=1
    for i,j in enumerate(piv):
        for k,c in enumerate(free):B[j,k]=-echelon[i,c]
    assert A*B==fmpq_mat(48*d,dim)
    C=fmpq_mat(96*d,256*d);D=fmpq_mat(256*d,4*dim)
    for last in range(4):
        for j in range(64*d):
            for k in range(dim):D[last*64*d+j,last*dim+k]=B[j,k]
    source=0
    for prefix in itertools.product(range(4),repeat=2):
        for r in R:
            for j,c in enumerate(r):
                if c:
                    first3=prefix+(j//4,);last=j%4
                    for k in range(d):
                        p=(c*theta**k)%g
                        for l in range(d):C[source*d+k,last*64*d+where[first3]*d+l]+=p[l]
            source+=1
    residual=C*D;E,rank4=residual.rref();assert rank4==45*d
    piv4=[next(j for j in range(4*dim)if E[i,j])for i in range(rank4)];free4=[j for j in range(4*dim)if j not in piv4];dim4=len(free4);assert dim4==35*d
    B4=fmpq_mat(4*dim,dim4)
    for i,j in enumerate(free4):B4[j,i]=1
    for i,j in enumerate(piv4):
        for k,c in enumerate(free4):B4[j,k]=-E[i,c]
    assert residual*B4==fmpq_mat(96*d,dim4)
    old=D*B4;NF4=fmpq_mat(256*d,dim4)
    for word in itertools.product(range(4),repeat=4):
        first=where[word[:3]];last=word[-1];index=4*first+last
        for l in range(d):
            for k in range(dim4):NF4[index*d+l,k]=old[last*64*d+first*d+l,k]
    assert NF4.rank()==dim4
    return free,NF4


def calculate(g,R):
    d=g.degree();free,NF4=quartic_data(g,R);dim4=NF4.ncols();source=[(j//d,j%d,r)for j in free for r in range(6)];assert len(source)==120*d
    theta=fmpq_poly([0,1]);shifted={}
    for r in range(6):
        for k in range(d):
            for j,c in enumerate(R[r]):shifted[r,k,j]=(c*theta**k)%g
    final=fmpq_mat(len(source),4*dim4);assert final.nrows()*final.ncols()<=1000000
    for start in range(0,len(source),360):
        sub=source[start:start+360]
        for last in range(4):
            C=fmpq_mat(len(sub),256*d);assert C.nrows()*C.ncols()<=1000000
            for row,(prefix,k,r)in enumerate(sub):
                for a in range(4):
                    c=shifted[r,k,4*a+last];word4=4*prefix+a
                    for l in range(d):C[row,word4*d+l]=c[l]
            product=C*NF4
            for i in range(len(sub)):
                for j in range(dim4):final[start+i,last*dim4+j]=product[i,j]
    rank=final.rank();assert rank%d==0
    return {'actual_A5_dimension':(4*dim4-rank)//d,'degree4_quotient_QQ_dimension':dim4,'all_degree3_prefix_basis_times_relations':len(source),'degree5_border_QQ_dimension':4*dim4,'degree5_residual_rank_QQ':rank,'max_matrix_entries':max(final.nrows()*final.ncols(),360*256*d),'complete_quintic_presentation':'I5=I4*V+A3*R,all field components included'}


def run():
    begin=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_actual_quintic';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();parent=json.loads((ROOT/'work/first_I_simple_tau2_actual_cubic/report.json').read_text());pc=fmpq_mpoly_ctx.get(('x',));records=[]
    for number,field in enumerate(parent['records'][2:],2):
        assert time.monotonic()-begin<600;signal.alarm(120);g=fmpq_poly([fmpq(c)for c in field['field_polynomial']]);d=g.degree()
        def parse(text):
            D=fmpq_mpoly(text,pc).to_dict();return fmpq_poly([D.get((k,),0)for k in range(d)])
        R=[[parse(c)for c in row]for row in field['relations']];record={'field':number,'field_degree':d,**calculate(g,R)};records.append(record);print('ACTUAL_EXACT_QUINTIC',number,d,'A5dim',record['actual_A5_dimension'],'seconds',time.monotonic()-begin,flush=True)
        (work/('field'+str(number)+'.json')).write_text(json.dumps(record,indent=2)+'\n')
    report={'status':'EXACT_ORIGINAL_SEXTIC_CANDIDATE_QUINTIC_RANK_DISCOVERY','records':records,'seconds':time.monotonic()-begin,'limits':['No AS sufficiency inferred.','Fresh original-source replay required before adoption.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
