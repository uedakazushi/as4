#!/usr/bin/env python3
"""Full isomorphisms and scalar Aut of the six explicit sextic algebras.

Source-level tensor uniqueness plus the written full projection normalizer;
independent actual relation transport and negative controls. No AS assumption.
"""
import argparse,hashlib,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau2_sextic_reflection import calculate
from first_I_simple_tau2_actual_cubic_ranks import source_relations,field_rank
from fixed_certificate_archive import write_new_archive
DISC='research_inputs/first_I_simple_tau2_sextic_reflection_discovery.json.gz'
CERT='certificates/first_I_simple_tau2_sextic_isomorphisms.json.gz'


def poly(text):
    ctx=fmpq_mpoly_ctx.get(('x',));D=fmpq_mpoly(text,ctx).to_dict();degree=max((m[0]for m in D),default=0)
    return fmpq_poly([D.get((j,),0)for j in range(degree+1)])


def compute():
    begin=time.monotonic();fresh=calculate();assert fresh==archive(DISC)
    g=poly(fresh['coefficient_field_polynomial']);theta=fmpq_poly([0,1]);sigma=poly(fresh['reflection_theta_polynomial']);u=poly(fresh['invariant_u_polynomial']);cubic=poly(fresh['invariant_cubic_minimal_polynomial'])
    assert g.degree()==6 and len(cubic.factor()[1])==1
    def compose(p,q):
        out=fmpq_poly([])
        for c in reversed(p.coeffs()):out=(out*q+c)%g
        return out
    assert not compose(g,sigma)and compose(sigma,sigma)==theta and (sigma-theta).gcd(g).degree()==0
    assert not compose(cubic,u)and compose(u,sigma)==u
    # Exact fixed projection stabilizer: r^6=1,r^2=1,r^3=1 implies r=1.
    assert (theta**2-1).gcd(theta**3-1)==theta-1
    fixed=archive('certificates/first_I_simple_tau2_finite_candidate_algebra.json.gz');maps=[poly(q)%g for q in fixed['all_coordinate_polynomial_maps']];target=[compose(q,sigma)for q in maps]
    A=theta**3-fmpq(141,4)*theta**2-fmpq(4527,16)*theta-fmpq(261035,256);B=-56*theta**2+fmpq(5533,32)*theta+fmpq(202483,256);gg,inverse,_=B.xgcd(g);h=(-A*inverse/gg[0])%g
    assert not(h*h+1)%g and compose(h,sigma)==-h
    Z=fmpq_poly([]);O=fmpq_poly([1]);M=[[Z for j in range(4)]for i in range(4)]
    for i,j,c in[(3,0,1),(2,1,fmpq(1,2)),(1,2,1),(0,3,fmpq(1,2))]:M[i][j]=fmpq_poly([c])
    def image(R,M):
        transformed=[]
        for row in R:
            out=[Z]*16
            for k,c in enumerate(row):
                if c:
                    a,b=divmod(k,4)
                    for i in range(4):
                        for j in range(4):
                            if M[i][a]and M[j][b]:out[4*i+j]=(out[4*i+j]+c*M[i][a]*M[j][b])%g
            transformed.append(out)
        return transformed
    transport=[]
    for sign in[1,-1]:
        R,meta=source_relations(g,sign*h,maps);T,_=source_relations(g,sign*h,target)
        assert field_rank(image(R,M)+T,g)==6
        assert field_rank(R+T,g)>6
        wrong=[row[:]for row in M];wrong[0][0]+=O
        assert field_rank(image(R,wrong)+T,g)>6
        transport.append({'i_sign_relative_to_h':sign,'actual_reflection_relation_span_rank':6,'actual_identity_between_distinct_paired_points_rejected':True,'actual_changed_generator_map_rejected':True})
    source_proof='research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_Q_ATLAS.tex';text=(ROOT/source_proof).read_text()
    assert '\\tag{QBN2}'in text and '\\tag{QBN8}'in text
    assert fresh['full_original_tensor_support_equation_rank_QQ']==66 and fresh['opposite_cyclic_eigenvalue_support_rank_QQ']==72
    pins=[DISC,'code/first_I_simple_tau2_sextic_reflection.py',source_proof,'certificates/first_I_double_discriminant_all_closed.json.gz','certificates/first_I_simple_tau2_finite_candidate_algebra.json.gz','certificates/first_I_simple_tau2_quadratic_candidates_nonAS.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json']
    result={'status':'EXACT_FULL_SEXTIC_CANDIDATE_ISOMORPHISMS_THREE_CLASSES_PER_SIGN_AUT_GM',
        'AS_sufficiency_assumed':False,'geometric_classes_per_scalar_sign':3,'cross_opposite_sign_isomorphisms':'NONE_BY_OPPOSITE_CYCLIC_SUPPORT_RANK72',
        'full_graded_Aut':'Gm','nontrivial_unipotent_graded_Aut':'NONE_CHAR0',
        'invariant_u_definition':fresh['invariant_u_definition'],'invariant_cubic_minimal_polynomial':str(cubic),'invariant_product_polynomial_in_u':fresh['invariant_product_polynomial_in_u'],
        'same_sign_isomorphism_iff':'u(theta)=u(thetaPrime),equivalently thetaPrime=theta or sigma(theta)',
        'actual_reflection_in_t_rescaled_generators':['D','C/2','B','A/2'],'actual_relation_transport':transport,
        'source_level_tensor_uniqueness_rank66_and_opposite_support_rank72':True,
        'full_normalizer_theorem_binding':{'path':source_proof,'locators':['QBN2','QBN8'],'scope':'existing written full projection theorem applied at x=y=1,t^2=2;not a new global audit'},
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'limits':['These are isomorphism classes of six explicitly defined quadratic algebras;their AS regularity remains OPEN.','Other simple-root coefficients and fullAS4 remain OPEN.']}
    print(result['status'],'seconds',time.monotonic()-begin,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'sextic full-isomorphism replay mismatch'
