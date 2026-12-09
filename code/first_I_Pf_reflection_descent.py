#!/usr/bin/env python3
"""Exact quadratic descent of the three self-reflection residual fields.

The14/31/339 fixed fields and one cross298 graph suffice up to the actual
generator reflection. This is finite residual reduction, not AS exclusion.
"""
import argparse,hashlib,json,time
from flint import fmpz_poly
from first_I_reflected_regular_points import ROOT,archive

def compute():
    start=time.monotonic();path='research_inputs/first_I_Pf_double_reflection_intersections.json';source=archive(path);x=fmpz_poly([0,1]);ONE=fmpz_poly([1]);ZERO=fmpz_poly([]);records=[]
    def symmetric(p,D):
        assert p.degree()<=2*D and all(p[i]==p[2*D-i]for i in range(2*D+1))
        a=fmpz_poly([2]);b=x;out=fmpz_poly([p[D]])
        for j in range(1,D+1):out+=int(p[D+j])*b;a,b=b,x*b-a
        return out
    def lift(p,D):
        assert p.degree()<=D
        return sum((int(c)*x**(D-i)*(x*x+ONE)**i for i,c in enumerate(p.coeffs())),ZERO)
    for r in source['records']:
        if r['source_curve']!=r['direct_Pf_curve']or r['field_degree']==1:continue
        assert time.monotonic()-start<180,'180-second reflection descent budget'
        g=fmpz_poly(r['field_polynomial']);assert g.degree()in[28,62,678];n=g.degree()//2
        assert all(g[i]==g[2*n-i]for i in range(2*n+1));h=symmetric(g,n);assert h.degree()==n and lift(h,n)==g
        assert g.gcd(x*x-ONE).degree()==0
        A=fmpz_poly(r['tau_numerator']);B=fmpz_poly(r['tau_denominator']);D=max(A.degree(),B.degree());ar=fmpz_poly([A[D-i]for i in range(D+1)]);br=fmpz_poly([B[D-i]for i in range(D+1)])
        difference=A*br-ar*B;q,rem=divmod(difference,g);assert not rem and q*g==difference,'tau not fixed by actual reflection'
        N=A*br+ar*B;E=2*B*br;Ns=symmetric(N,D);Es=symmetric(E,D);assert lift(Ns,D)==N and lift(Es,D)==E
        assert Es.gcd(h).degree()==0,'descended tau denominator not a unit'
        full=A*lift(Es,D)-B*lift(Ns,D);quotient,remainder=divmod(full,g);assert not remainder and quotient*g==full
        # A changed descended numerator must fail the SAME original identity.
        changed=A*lift(Es,D)-B*lift(Ns+ONE,D);assert changed%g
        assert max(Ns.degree(),Es.degree())<=692 and max((abs(int(c)).bit_length()for p in[Ns,Es]for c in p.coeffs()),default=0)<=5000,'finite descended output gates'
        records.append({'original_field_degree':2*n,'fixed_field_degree':n,'fixed_field_polynomial':list(map(int,h.coeffs())),
                        's_coordinate':'s=k+1/k','quadratic_cover':'k^2-s*k+1=0','tau_numerator':list(map(int,Ns.coeffs())),'tau_denominator':list(map(int,Es.coeffs())),
                        'exact_laurent_lift_of_field_polynomial':True,'exact_tau_reflection_difference_divisible_by_g':True,'exact_original_tau_cross_product':True,
                        'denominator_unit_over_fixed_field':True,'actual_changed_descended_numerator_rejected':True,
                        'AS_status':'OPEN'})
        print('EXACT_REFLECTION_FIXED_FIELD',2*n,'to',n,'seconds',time.monotonic()-start,flush=True)
    assert sorted(r['fixed_field_degree']for r in records)==[14,31,339]
    assert 2*(sum(r['fixed_field_degree']for r in records)+298)==1364
    assert time.monotonic()-start<180
    return {'status':'ALL1364_RESIDUAL_PAIRS_UP_TO_REFLECTION_OVER_FIELDS14_31_339_298_AS_OPEN','self_reflection_records':records,
            'cross_graph_degree298_and_its_reciprocal':'One source298 field suffices up to the actual generator reflection; not identified as individual coefficient pairs.',
            'reflection_orbit_count':682,'coefficient_pair_count':1364,'source_sha256':hashlib.sha256((ROOT/path).read_bytes()).hexdigest(),
            'proof_of_irreducibility':'The reciprocal irreducible g admits k->1/k,nontrivial since k^2-1 is a unit. Its fixed field is Q(k+1/k),of degree deg(g)/2. The displayed degree-half annihilator is therefore irreducible.',
            'limits':['No AS exclusion for these1364 pairs.','Two k-roots are retained; coefficient pairs are not identified unless the actual algebra reflection is invoked.']}

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute();p=ROOT/'research_inputs/first_I_Pf_reflection_descent.json'
    if a.generate:assert not p.exists(),'do not overwrite fixed evidence';p.write_text(json.dumps(r,indent=2)+'\n')
    else:assert r==archive(str(p.relative_to(ROOT))),'reflection descent fixed replay mismatch'
    out=ROOT/'work/first_I_Pf_reflection_descent';out.mkdir(parents=True,exist_ok=True);(out/'report.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],flush=True)
