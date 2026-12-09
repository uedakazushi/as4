#!/usr/bin/env python3
"""Fresh-source uniform h1 Koszul proof with every localization recorded.

120s/2GiB;no finite sample is used as a characteristic-zero identity.
All source Pfaffians,twisted cyclicity,full colons and197 pivot norms.
"""
import argparse,functools,hashlib,itertools,time,signal,json
from flint import fmpq_poly,fmpq
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from first_I_h1_reverse_Koszul_probe import compute as filtration_compute
from first_I_tau_line_h1_quadratic_tensor import construct

CERT='certificates/first_I_h1_reverse_uniform_Koszul_open.json.gz'


def compute():
    start=time.monotonic()
    B,F,Q,H,T,ii,W,R,points,result=filtration_compute()
    B1,F1,T1,ii1,s1,u1,z1,C1,W1,R1=construct()
    # Fresh C is independent of the point/filtration construction.
    @functools.lru_cache(None)
    def pf(indices):
        if not indices:return F1.one
        return sum(((-1 if j%2==0 else 1)*C1[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),F1.zero)
    P=pf(tuple(range(6)));assert P
    assert all(not pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2))
    coefficient=lambda word:W1[4*word[0]+word[1]][4*word[2]+word[3]]
    assert all(coefficient(word)==ii1*coefficient(word[-1:]+word[:-1])for word in itertools.product(range(4),repeat=4))
    assert coefficient((0,0,0,0))+1 != ii1*(coefficient((0,0,0,0))+1),'actual changed cyclic coefficient rejected'
    factors={};raw_polynomials={}
    def poly(q):
        values=q.to_dict();assert all(len(m)==1 for m in values)
        return fmpq_poly([values.get((j,),0)for j in range(max((int(m[0])for m in values),default=0)+1)])
    def record(p):
        assert p
        if p.degree()<=0:return
        p=p/p.leading_coefficient();key=tuple(map(str,p.coeffs()))
        if key in raw_polynomials:return
        raw_polynomials[key]=p
        c,fs=p.factor();product=fmpq_poly([c])
        for q,e in fs:
            product*=q**int(e);q=q/q.leading_coefficient();factors[tuple(map(str,q.coeffs()))]=q
        assert product==p,'all exact rational factor products'
    def regular_base(c):record(poly(c.den))
    def regular_F(c):regular_base(c.a);regular_base(c.b)
    def regular_Q(c):regular_F(c.a);regular_F(c.b)
    def regular_H(c):regular_Q(c.a);regular_Q(c.b)
    def unit_base(c):
        regular_base(c);record(poly(c.real*c.real+c.imag*c.imag))
    # Source coordinates,tensor,main Pf and both auxiliary quadratic towers.
    for c in z1+[x for row in C1 for x in row]+[x for row in W1 for x in row]:
        for b in[c.a,c.b]:record(poly(b.den))
    normP=P.norm();unit_base(normP)
    regular_base(F.square);regular_F(Q.square);regular_Q(H.square)
    for point in points:
        for c in point:regular_H(c)
    norms=result.pop('pivot_norms');assert len(norms)==197
    result=json.loads(json.dumps(result))
    for nn in norms:
        regular_Q(nn);unit_base(nn.norm().norm())
    ordered=sorted(factors.values(),key=lambda q:(q.degree(),tuple(map(str,q.coeffs()))))
    D=fmpq_poly([1])
    for q in ordered:D*=q
    assert D and D.gcd(D.derivative()).degree()==0
    # Every finite localization condition divides a power of this D.
    for p in raw_polynomials.values():
        q=p
        for f in ordered:
            while not(q%f):q=q//f
        assert q.degree()==0
    def eb(c):
        return {'real':list(map(str,poly(c.real).coeffs())),'imag':list(map(str,poly(c.imag).coeffs())),'den':list(map(str,poly(c.den).coeffs()))}
    def ef(c):return [eb(c.a),eb(c.b)]
    def eq(c):return [ef(c.a),ef(c.b)]
    def eh(c):return [eq(c.a),eq(c.b)]
    pinned=['code/first_I_tau_line_h1_quadratic_tensor.py','code/first_I_h1_point_geometry_probe.py','code/first_I_h1_reverse_Koszul_probe.py','code/exact_gaussian_multivariate_function.py','code/apolar_native_quadratic_filtration.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json']
    report={'status':'H1_TWO_QUADRATIC_BRANCHES_UNIFORM_KOSZUL_AS4_ON_EXPLICIT_CLOSED_OPEN',
        'selected_minor_order':'reverse',
        'scope':'x=y=1,t^2=T;constructed h=1 branches only;all geometric fibers with T(T-4)D(T) nonzero,both scalar Nakayama signs',
        'coordinate_field':'QQ(i)(T)[k]/(k^2=T(T-4)(T-3))',
        'conic_factorization':'20s^2+16su+4s+4u^2+1=(2u+4s+i(2s+1))(2u+4s-i(2s+1))',
        'quadratic_discriminant_coefficients':['0','192','-112','16'],
        'original12_coordinate_coefficients':[ef(c)for c in z1],
        'original_main_Pfaffian_coefficients':ef(P),'main_Pfaffian_norm_coefficients':eb(normP),
        'all15_original_border_Pfaffians_zero':True,'all256_original_twisted_cyclic_coefficients_checked':True,
        'auxiliary_point_square':eq(H.square),
        'all_six_geometric_point_coordinates':[ [eh(c)for c in point]for point in points],
        'all197_pivot_norms':[eq(nn)for nn in norms],
        'finite_Koszul_filtration':result,
        'all_localization_polynomials':[list(key)for key in sorted(raw_polynomials)],
        'squarefree_exception_factors':[list(map(str,q.coeffs()))for q in ordered],
        'exception_polynomial_coefficients':list(map(str,D.coeffs())),
        'exception_degree':int(D.degree()),'exception_at_tau3':str(D(3)),
        'actual_changed_cyclic_coefficient_rejected':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pinned},
        'limits':['The h=i,-i branches and all original-candidate exhaustiveness are not proved here.','Zeros of D are sufficient-proof exceptions,not NONAS claims.','No whole-AS4 completeness claim.']}
    signal.alarm(0);print(report['status'],'degree',D.degree(),'factors',len(ordered),'seconds',time.monotonic()-start,flush=True)
    for q in ordered:print('H1_AS_OPEN_FACTOR',q,flush=True)
    return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();report=compute()
    if args.generate:write_new_archive(ROOT/CERT,report)
    else:assert report==archive(CERT),'h1 finite-Koszul open replay mismatch'
