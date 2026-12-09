#!/usr/bin/env python3
"""Exact noncommutative degree4 through the full degree3 quotient.

I4=I3*V+V^2*R. Use all QQ field components,at most884736 matrix entries,
120s/field,600s whole,2GiB. No increase of the one-million-entry gate.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT


def calculate(g,R):
    d=g.degree();Z=fmpq_poly([]);theta=fmpq_poly([0,1]);words=list(itertools.product(range(4),repeat=3));where={w:i for i,w in enumerate(words)}
    cubic=[]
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
    echelon,rank=A.rref();assert rank==44*d
    piv=[next(j for j in range(64*d)if echelon[i,j])for i in range(rank)];free=[j for j in range(64*d)if j not in piv];dim=len(free);assert dim==20*d
    B=fmpq_mat(64*d,dim)
    for i,j in enumerate(free):B[j,i]=1
    for i,j in enumerate(piv):
        for k,c in enumerate(free):B[j,k]=-echelon[i,c]
    assert A*B==fmpq_mat(48*d,dim)
    # Border coordinate = last letter,then degree3 QQ basis.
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
    assert source==96 and C.nrows()*C.ncols()<=1000000 and D.nrows()*D.ncols()<=1000000
    residual=C*D;r=residual.rank();assert r%d==0
    return {'A3_dimension':20,'A3_full_relation_rank_QQ':rank,'A3_quotient_dimension_QQ':dim,'quartic_border_dimension_QQ':4*dim,'all_remaining_original_quartic_generators':96,'all_remaining_field_component_rows':96*d,'quartic_residual_rank_QQ':r,'A4_dimension':(4*dim-r)//d,'largest_matrix_entry_count':max(C.nrows()*C.ncols(),D.nrows()*D.ncols()),'all_cubic_source_projection_products_exact_zero':True}


def run():
    begin=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_actual_quartic_border';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();parent=json.loads((ROOT/'work/first_I_simple_tau2_actual_cubic/report.json').read_text());pc=fmpq_mpoly_ctx.get(('x',));records=[]
    for number,field in enumerate(parent['records']):
        assert time.monotonic()-begin<600;signal.alarm(120);g=fmpq_poly([fmpq(c)for c in field['field_polynomial']]);d=g.degree()
        def parse(text):
            D=fmpq_mpoly(text,pc).to_dict();return fmpq_poly([D.get((k,),0)for k in range(d)])
        R=[[parse(c)for c in row]for row in field['relations']];record={'field':number,'field_degree':d,'i_polynomial':field['i_polynomial'],**calculate(g,R)};records.append(record);print('ACTUAL_EXACT_QUARTIC_BORDER',number,d,'A4dim',record['A4_dimension'],'seconds',time.monotonic()-begin,flush=True)
        (work/('field'+str(number)+'.json')).write_text(json.dumps(record,indent=2)+'\n')
    report={'status':'EXACT_ALL_ORIGINAL_QUARTIC_BORDER_RANK_DISCOVERY','records':records,'seconds':time.monotonic()-begin,'limits':['Fresh original relation/tensor replay is required before adoption.','A4dimension35 is not AS sufficiency.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
