#!/usr/bin/env python3
"""Exact three reflection orbits and scalar stabilizers of six algebras.

No AS sufficiency assumed. Uses the already proved full projection normalizer
and verifies uniqueness of the original cyclic tensor for each relation space.
120s,2GiB,all matrices<1m entries.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive


def calculate():
    g=fmpq_poly([54569318257,27869994632,3055631712,-47767296,124934144,-2310144,32768])/32768;theta=fmpq_poly([0,1]);d=6;Z=fmpq_poly([])
    pc=fmpq_mpoly_ctx.get(('x',));fixed=archive('certificates/first_I_simple_tau2_finite_candidate_algebra.json.gz');maps=[]
    for text in fixed['all_coordinate_polynomial_maps']:
        D=fmpq_mpoly(text,pc).to_dict();maps.append(fmpq_poly([D.get((j,),0)for j in range(8)])%g)
    from first_I_simple_tau2_actual_cubic_ranks import source_relations
    A=theta**3-fmpq(141,4)*theta**2-fmpq(4527,16)*theta-fmpq(261035,256);B=-56*theta**2+fmpq(5533,32)*theta+fmpq(202483,256);gg,iv,_=B.xgcd(g);h=(-A*iv/gg[0])%g
    R,meta=source_relations(g,h,maps);values=[]
    for text in meta['all_original12_top_polynomials']:
        D=fmpq_mpoly(text,pc).to_dict();values.append(fmpq_poly([D.get((j,),0)for j in range(6)]))
    source=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');ref=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');qc=fmpq_mpoly_ctx.get(('x','y','t'));b=[0,1,0,1,1,0,1,0,1,0,0,1];fw=[1,1,0,1,0,0,1,0,1,1,0,1]
    J=[]
    for i,row in enumerate(ref['reflection_T']):
        out=[]
        for j,text in enumerate(row):
            total=fmpq(0)
            for m,c in fmpq_mpoly(text,qc).to_dict().items():
                exponent=int(m[2])+b[j]-b[i];assert exponent%2==0;total+=c*(fmpq(2)**(exponent//2))
            out.append(total)
        J.append(out)
    JM=fmpq_mat(J);assert JM*JM==fmpq_mat([[int(i==j)for j in range(12)]for i in range(12)])
    changed=[sum((c*v for c,v in zip(row,values)),Z)%g for row in J];ell=changed[11];gg,inverse,_=ell.xgcd(g);assert gg.degree()==0;inverse=(inverse/gg[0])%g;sigma=(theta*ell**3)%g
    def compose(poly,value):
        ans=Z
        for c in reversed(poly.coeffs()):ans=(ans*value+c)%g
        return ans
    assert not compose(g,sigma)and compose(sigma,sigma)==theta
    assert all((q*inverse)%g==compose(v,sigma)for q,v in zip(changed,values))
    assert (sigma-theta).gcd(g).degree()==0
    u=(theta+sigma)%g;mul=fmpq_mat(6,6)
    for j in range(6):
        q=(u*theta**j)%g
        for i in range(6):mul[i,j]=q[i]
    content,factors=mul.charpoly().factor();assert len(factors)==1 and factors[0][0].degree()==3 and factors[0][1]==2;minimal=factors[0][0]/factors[0][0].leading_coefficient()
    assert not compose(minimal,u)and compose(u,sigma)==u
    ub=[fmpq_poly([1]),u,(u*u)%g];K=fmpq_mat([[p[i]for p in ub]for i in range(6)]);assert K.rank()==3
    # Express theta*sigma(theta) in the invariant cubic field.
    target=(theta*sigma)%g;good=None
    for rows in itertools.combinations(range(6),3):
        M=fmpq_mat([[ub[j][i]for j in range(3)]for i in rows])
        if M.det():good=rows;break
    assert good is not None
    w=fmpq_mat([[ub[j][i]for j in range(3)]for i in good]).solve(fmpq_mat([[target[i]]for i in good]));assert K*w==fmpq_mat([[target[i]]for i in range(6)]);product=fmpq_poly([w[i,0]for i in range(3)])
    # The complete original C-linear pencil over QQ after actual t phase.
    L=[[[fmpq(0)for k in range(12)]for j in range(12)]for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),source['global_kernel_numerator']):
        for k,text in enumerate(row):
            coefficient=fmpq(0)
            for m,c in fmpq_mpoly(text,qc).to_dict().items():
                exponent=int(m[2])+b[k]+fw[i]+fw[j];assert exponent%2==0;coefficient+=c*(fmpq(2)**(exponent//2))
            L[i][j][k]=coefficient;L[j][i][k]=-coefficient
    C=[[sum((c*v for c,v in zip(row,values)),Z)%g for row in rr]for rr in L]
    image=fmpq_mat(6*d,12*d)
    for j in range(6):
        for i in range(12):
            for k in range(d):
                q=(C[i][j]*theta**k)%g
                for l in range(d):image[j*d+k,i*d+l]=q[l]
    E,rank=image.rref();assert rank==6*d;piv=[next(j for j in range(12*d)if E[i,j])for i in range(rank)];free=[j for j in range(12*d)if j not in piv];projection=fmpq_mat(12*d,6*d)
    for i,j in enumerate(free):projection[j,i]=1
    for i,j in enumerate(piv):
        for k,c in enumerate(free):projection[j,k]=-E[i,c]
    assert image*projection==fmpq_mat(6*d,6*d)
    equations=fmpq_mat(12*6*d,12*d);opposite=fmpq_mat(12*6*d,12*d)
    for j in range(12):
        for k in range(12):
            for e in range(d):
                for out in range(6*d):
                    equations[j*6*d+out,k*d+e]=sum((L[i][j][k]*projection[i*d+e,out]for i in range(12)),fmpq(0))
                    opposite[j*6*d+out,k*d+e]=sum(((1 if i<6 else -1)*L[i][j][k]*projection[i*d+e,out]for i in range(12)),fmpq(0))
    actual=equations.rank();assert actual==11*d
    opposite_rank=opposite.rank();assert opposite_rank==12*d
    v=fmpq_mat([[values[k][e]]for k in range(12)for e in range(d)]);assert equations*v==fmpq_mat(equations.nrows(),1)
    return {'status':'EXACT_THREE_SEXTIC_CANDIDATE_ISOMORPHISM_ORBITS_AND_SCALAR_AUT_DISCOVERY',
        'coefficient_field_polynomial':str(g),'reflection_top_phase_matrix':[[str(c)for c in row]for row in J],
        'normalization_scalar':str(ell),'reflection_theta_polynomial':str(sigma),
        'reflection_fixed_point_gcd_degree':0,'all12_normalized_top_coordinates_transport_exact':True,
        'invariant_u_definition':'u=theta+sigma(theta)','invariant_u_polynomial':str(u),
        'invariant_cubic_minimal_polynomial':str(minimal),'invariant_product_polynomial_in_u':str(product),
        'full_original_tensor_support_equation_shape':[equations.nrows(),equations.ncols()],
        'full_original_tensor_support_equation_rank_QQ':actual,'cyclic_tensor_line_dimension_over_field':1,
        'opposite_cyclic_eigenvalue_support_rank_QQ':opposite_rank,'opposite_cyclic_tensor_support_dimension':0,
        'geometric_unmarked_algebra_classes':3,'full_graded_Aut_if_normalizer_theorem_applied':'Gm',
        'limits':['Requires the written full projection normalizer theorem and complete original cyclic kernel.','No AS sufficiency of these six algebras is inferred.','Independent source replay and theorem bindings are required before adoption.']}


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_sextic_reflection';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();report=calculate();report['seconds']=time.monotonic()-begin;signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',report['seconds'],flush=True);print('invariant cubic',report['invariant_cubic_minimal_polynomial'],flush=True);return report


if __name__=='__main__':run()
