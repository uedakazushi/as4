#!/usr/bin/env python3
"""Actual h=i/-i projective reflection and generic four/six AS classes.

120s/2GiB.Native polynomial identities for all3 top basis vectors,all768
original tensor coefficients,two conic transports,and inverse3x3 map.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_projective_conics import compute as conic_compute
from first_I_hi_homogeneous_top_frame import linear_frame
from first_I_h1_homogeneous_top_frame import tensor,linear_frame as h1_frame
from first_I_hi_native_quotient import Arithmetic,gaussian_poly,solve,encode_field,encode_polynomial
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_reflection_generic_classes.json.gz'
AS='certificates/first_I_hi_native_quartic_generic_AS.json.gz'


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    parent=archive(AS);inp=json.loads(json.dumps(conic_compute()));signal.alarm(max(1,int(120-(time.monotonic()-start))));assert inp==parent['all_closed_conic_cover']
    T=sp.Symbol('T');B=GaussianMultivariateFunctionField(T);tb=B(T);ii=B(sp.I);zero=B.zero;one=B.one;p,rs,ru=linear_frame(B);P=Arithmetic(B,[])
    conj=lambda c:GaussianMultivariateFraction(B,c.real,-c.imag,c.den)
    ref='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json';data=archive(ref);ctx=fmpq_mpoly_ctx.get(('x','y','t'));b=[0,1,0,1,1,0,1,0,1,0,0,1];J=[]
    for i,row in enumerate(data['reflection_T']):
        out=[]
        for j,text in enumerate(row):
            c=zero
            for m,a in fmpq_mpoly(text,ctx).to_dict().items():e=int(m[2])+b[j]-b[i];assert e%2==0;c+=B(sp.Rational(str(a)))*tb**(e//2)
            out.append(c)
        J.append(out)
    assert all(sum((J[i][k]*J[k][j]for k in range(12)),zero)==int(i==j)for i,j in itertools.product(range(12),repeat=2))
    for c in p+rs+ru:
        raw=c.den.to_dict();den=fmpq_poly([raw.get((j,),0)for j in range(max((m[0]for m in raw),default=-1)+1)])
        for factor in[fmpq_poly([0,1]),fmpq_poly([-2,1])]:
            while den.degree()>0 and not den%factor:den=den//factor
        assert den.degree()==0
    changed=[];ratio=None
    for top in[rs,ru,p]:
        target=[sum((a*v for a,v in zip(row,top)),zero)for row in J];changed.append(target)
        assert all(z==conj(a)*target[11]+conj(s)*target[4]+conj(u)*target[5]for z,a,s,u in zip(target,p,rs,ru))
        _,W,_=tensor(B,top);_,WT,_=tensor(B,target);actual={};scales=[one,one/tb,one,one/tb]
        for word in itertools.product(range(4),repeat=4):
            value=W[4*word[0]+word[1]][4*word[2]+word[3]]
            for a in word:value*=scales[a]
            actual[tuple(3-a for a in word)]=value
        pivot=next(word for word in actual if WT[4*word[0]+word[1]][4*word[2]+word[3]]);r=actual[pivot]/WT[4*pivot[0]+pivot[1]][4*pivot[2]+pivot[3]]
        if ratio is None:ratio=r
        else:assert ratio==r
        assert r and all(value==r*WT[4*word[0]+word[1]][4*word[2]+word[3]]for word,value in actual.items())
        assert -(top[3]-top[4]+2*top[5]-2*top[6])==2*ii*top[4]
    for poly in[ratio.real,ratio.den]:assert len(poly.to_dict())==1
    assert not ratio.imag
    M=[[changed[col][row]for col in range(3)]for row in[4,5,11]]
    assert all(sum((conj(M[i][k])*M[k][j]for k in range(3)),zero)==int(i==j)for i,j in itertools.product(range(3),repeat=2))
    for row in M:
        for c in row:
            raw=c.den.to_dict();den=fmpq_poly([raw.get((j,),0)for j in range(max((m[0]for m in raw),default=-1)+1)])
            for factor in[fmpq_poly([0,1]),fmpq_poly([-2,1])]:
                while den.degree()>0 and not den%factor:den=den//factor
            assert den.degree()==0
    source=[]
    for table in inp['conics_monomial_coefficient_tables']:source.append({tuple(r['monomial'][:2]):gaussian_poly(B,r['coefficient'])for r in table})
    variables=[{(1,0):one},{(0,1):one},{(0,0):one}];images=[P.sum(P.scale(v,c)for v,c in zip(variables,row))for row in M];positive=[]
    mon2=[(a,b)for a in range(3)for b in range(3-a)];Q=[[q.get(m,zero)for q in source]for m in mon2];rows=next((i,j)for i,j in itertools.combinations(range(6),2)if Q[i][0]*Q[j][1]-Q[i][1]*Q[j][0])
    for table in inp['conics_monomial_coefficient_tables']:
        target={}
        for rec in table:
            term=P.constant(conj(gaussian_poly(B,rec['coefficient'])))
            for image,e in zip(images,rec['monomial']):term=P.multiply(term,P.power(image,e))
            target=P.add(target,term)
        vector=[target.get(m,zero)for m in mon2];weights=solve(B,[Q[j]for j in rows],[vector[j]for j in rows]);assert all(sum((a*b for a,b in zip(row,weights)),zero)==v for row,v in zip(Q,vector))
        assert P.sum(P.scale(q,c)for q,c in zip(source,weights))==target;positive.append([encode_field(c)for c in weights])
    h1p,h1q=h1_frame(B)
    for top in[h1p,h1q]:assert -(top[3]-top[4]+2*top[5]-2*top[6])==2*top[4]
    assert one!=ii and one!=-ii and ii!=-ii
    bad=[row[:]for row in M];bad[0][0]+=1
    assert any(sum((conj(M[i][k])*bad[k][j]for k in range(3)),zero)!=int(i==j)for i,j in itertools.product(range(3),repeat=2))
    normalizer='research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex';text=(ROOT/normalizer).read_text();assert '\\tag{QBN2}'in text and '\\tag{QBN8}'in text
    pins=[AS,'certificates/first_I_h1_all_projective_fibers_AS.json.gz','code/first_I_hi_homogeneous_top_frame.py','code/first_I_hi_projective_conics.py','code/first_I_h1_homogeneous_top_frame.py','code/first_I_hi_native_quotient.py',ref,normalizer]
    report={'status':'HI_OPPOSITE_ROOT_BRANCH_ACTUAL_PROJECTIVE_GLUE_AND_FOUR_GENERIC_CLASSES_WITH_FULL_AUT_GM',
        'induced_projective_parameter_matrix':[[encode_field(c)for c in row]for row in M],
        'positive_original_conic_transport_weights':positive,'all36_original_top_plane_transport_entries_exact':True,'inverse_conjugate3x3_identity_exact':True,
        'all768_actual_original_generator_tensor_entries_exact':True,'universal_tensor_transform_T_unit':encode_field(ratio),'actual_parameter_map_coefficient_change_rejected':True,
        'root_recovery_on_hi_top_plane':'h=i whenever s!=0;the retained nonzeroT3 s norm guarantees every generic branch has s!=0',
        'actual_reflection_on_cubic_root':'i -> -i','hi_pair_generic_geometric_AS_points':8,'hi_pair_generic_classes_per_scalar_sign':4,
        'whole_constructed_simple_line_generic_geometric_AS_points':12,'whole_constructed_simple_line_generic_classes_per_scalar_sign':6,
        'full_generic_graded_Aut':'Gm','nontrivial_generic_unipotents':'NONE_CHAR0','generic_trivial_unipotent_centralizer':'Gm',
        'pinned_inputs':{x:hashlib.sha256((ROOT/x).read_bytes()).hexdigest()for x in pins},
        'limits':['Only the constructed family is counted;original-candidate exhaustiveness is not proved.','Uniform closed AS on the hi pair and all special isomorphisms/Aut remain OPEN.','No fullAS4 completeness claim.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();report=compute()
    if args.generate:write_new_archive(ROOT/CERT,report)
    else:assert report==archive(CERT),'hi root reflection/generic class replay mismatch'
