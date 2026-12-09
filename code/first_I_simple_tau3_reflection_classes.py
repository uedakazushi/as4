#!/usr/bin/env python3
"""Full reflection on the nonreduced tau3 candidate algebra and its points.

Actual generator reflection,all normalized top coefficients,exact field
invariants and source relation transport;120s/2GiB. AS proof is separate.
"""
import json,itertools,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_simple_tau3_field_tensor import kernel,field_tensor,components
from first_I_simple_tau2_actual_cubic_ranks import field_rank


def calculate(data):
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));chi=fmpq_poly([fmpq(c)for c in data['theta_charpoly_coefficients']]);theta=fmpq_poly([0,1]);maps=[fmpq_poly([fmpq(c)for c in row])for row in data['original_nine_coordinate_polynomial_coefficients_in_theta']];ctx,images=kernel();Z=fmpq_poly([])
    def compose(p,value,modulus):
        out=Z
        for c in reversed(p.coeffs()):out=(out*value+c)%modulus
        return out
    values=[]
    for image in images:
        out=Z
        for m,c in image.to_dict().items():
            term=fmpq_poly([c])
            for q,e in zip(maps,m):
                if e:term=(term*q**int(e))%chi
            out=(out+term)%chi
        values.append(out)
    ref=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');qc=fmpq_mpoly_ctx.get(('x','y','t'));b=[0,1,0,1,1,0,1,0,1,0,0,1];J=[]
    for i,row in enumerate(ref['reflection_T']):
        out=[]
        for j,text in enumerate(row):
            c=fmpq(0)
            for m,a in fmpq_mpoly(text,qc).to_dict().items():
                exponent=int(m[2])+b[j]-b[i];assert exponent%2==0;c+=a*(fmpq(3)**(exponent//2))
            out.append(c)
        J.append(out)
    JM=fmpq_mat(J);assert JM*JM==fmpq_mat([[int(i==j)for j in range(12)]for i in range(12)])
    changed=[sum((a*v for a,v in zip(row,values)),Z)%chi for row in J];ell=changed[11];gg,iv,_=ell.xgcd(chi);assert gg.degree()==0;iv=(iv/gg[0])%chi;sigma=(theta*ell**3)%chi
    assert not compose(chi,sigma,chi)and compose(sigma,sigma,chi)==theta
    assert all(q*iv%chi==compose(v,sigma,chi)for q,v in zip(changed,values))
    records=[];total=0
    for component in components(data)[::2]:
        g=component['g'];d=g.degree();s=sigma%g;fixed=(s-theta).gcd(g).degree();classes=(d+fixed)//2;total+=classes;record={'field_degree':d,'multiplicity':component['multiplicity'],'sigma_theta_coefficients':list(map(str,s.coeffs())),'geometric_fixed_points':fixed,'geometric_isomorphism_classes':classes}
        if not fixed:
            u=(theta+s)%g;M=fmpq_mat(d,d)
            for j in range(d):
                v=u*theta**j%g
                for i in range(d):M[i,j]=v[i]
            content,factors=M.charpoly().factor();assert len(factors)==1 and factors[0][0].degree()==d//2 and factors[0][1]==2
            invariant=factors[0][0]/factors[0][0].leading_coefficient();record.update(invariant='u=theta+sigma(theta)',invariant_polynomial_coefficients=list(map(str,invariant.coeffs())))
        else:assert fixed==d and s==theta;record.update(invariant='theta itself',invariant_polynomial_coefficients=list(map(str,g.coeffs())))
        # Physical i is kept fixed while the coefficient point is reflected.
        Tmaps=[compose(q,s,g)for q in component['maps']];W,R,vals=field_tensor(g,component['i'],component['maps']);Wt,T,_=field_tensor(g,component['i'],Tmaps)
        zero=fmpq_poly([]);M0=[[zero for j in range(4)]for i in range(4)]
        for i,j,c in[(3,0,1),(2,1,fmpq(1,3)),(1,2,1),(0,3,fmpq(1,3))]:M0[i][j]=fmpq_poly([c])
        transformed=[]
        for row in R:
            out=[zero]*16
            for k,c in enumerate(row):
                if c:
                    a,bb=divmod(k,4)
                    for i,j in itertools.product(range(4),repeat=2):
                        if M0[i][a]and M0[j][bb]:out[4*i+j]=(out[4*i+j]+c*M0[i][a]*M0[j][bb])%g
            transformed.append(out)
        assert field_rank(transformed+T,g)==6
        if not fixed:assert field_rank(R+T,g)>6
        record.update(actual_original_generator_reflection_relation_rank=6,full_Aut='Gm'if not fixed else'Gm_times_C2',nontrivial_unipotents=False);records.append(record);print('TAU3_REFLECTION_FIELD',d,'fixed',fixed,'classes',classes,record['full_Aut'],flush=True)
    report={'status':'TAU3_COMPLETE_REDUCED_REFLECTION_ORBIT_DISCOVERY','full_nonreduced_ring_involution_exact':True,'full_sigma_theta_coefficients':list(map(str,sigma.coeffs())),'normalization_scalar_coefficients':list(map(str,ell.coeffs())),'reflection_top_phase_matrix':[[str(c)for c in row]for row in J],'components':records,'total_isomorphism_classes_per_scalar_sign':total,'seconds':time.monotonic()-begin,'limits':['Full projection normalizer and canonical AS tensor recovery are required for completeness.','AS sufficiency of all reduced candidates is supplied separately by arithmetic seeds.']};signal.alarm(0);return report


def run():
    work=ROOT/'work/first_I_simple_tau3_reflection';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();data=json.loads((ROOT/'work/first_I_simple_tau3_finite_multiplication/report.json').read_text());report=calculate(data);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'total',report['total_isomorphism_classes_per_scalar_sign'],'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
