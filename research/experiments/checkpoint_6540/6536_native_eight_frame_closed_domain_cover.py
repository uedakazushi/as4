"""All closed coefficient points, by exact restrictions to D1's bad curves.

No bivariate-gcd cover inference and no CAS. Linear tau curves are covered
by QQ(k); their two coefficients are proved coprime, so no vertical points
are lost. The irreducible quadratic k curve uses an exact quadratic field.
"""
from pathlib import Path
import gzip,json,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly

started=time.monotonic();ctx=fmpq_mpoly_ctx.get(('k','tau','unused'));k,tau,_=ctx.gens();x=fmpq_poly([0,1]);one=fmpq_poly([1]);S=k*tau*(k*k-1)*(tau-4)
prefixes=['6503_general_five_two_marker_integer_rows','6509_general_five_two_marker_integer_rows','6516_general_five_two_marker_integer_rows','6519_general_five_two_marker_integer_rows','6522_general_five_two_marker_integer_rows','6525_general_five_two_marker_integer_rows','6531_general_five_two_marker_integer_rows','6533_general_five_alternative_integer_rows']
Ds=[]
for name in prefixes:
    report=json.load(open('work/'+name+'.json'));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and(report['source_functions_per_target'],report['targets'],report['all_rows_checked'])==(59,2,70)
    D=ctx.constant(1)
    for target in range(2):
        p=fmpq_mpoly(json.load(gzip.open('work/'+name+'.target'+str(target)+'.literal.json.gz','rt'))['common_denominator'],ctx);assert p
        D=D//D.gcd(p)*p
    Ds.append(D)

def upoly(d):return fmpq_poly([d.get(i,0)for i in range(max(d,default=-1)+1)])
def restrict_linear_tau(poly,a,b):
    # tau=-b/a; multiplication by a**degree_tau clears exactly the denominators.
    m=int(poly.degrees()[1]);out=fmpq_poly([])
    for e,c in poly.to_dict().items():
        assert e[2]==0
        out+=c*x**int(e[0])*(-b)**int(e[1])*a**(m-int(e[1]))
    return out
def strip_known(q,known):
    powers=0
    while q.degree()>0:
        g=q.gcd(known)
        if g.degree()==0:break
        q//=g;powers+=1
    return q,powers

# Exact field QQ[u]/(2u^2+u+2). Pair (a,b) denotes a+b*u.
zero=(fmpq(0),fmpq(0));unit=(fmpq(1),fmpq(0))
def qa(a,b):return(a[0]+b[0],a[1]+b[1])
def qn(a):return(-a[0],-a[1])
def qm(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]-a[1]*b[1]/2)
def qi(a):
    norm=a[0]**2-a[0]*a[1]/2+a[1]**2;assert norm
    return((a[0]-a[1]/2)/norm,-a[1]/norm)
def qt(p):
    while p and p[-1]==zero:p.pop()
    return p
def qr(a,b):
    a=list(a);assert b;inv=qi(b[-1])
    while len(a)>=len(b):
        c=qm(a[-1],inv);shift=len(a)-len(b)
        for j,v in enumerate(b):a[j+shift]=qa(a[j+shift],qn(qm(c,v)))
        qt(a)
    return a
def qg(a,b):
    a=qt(list(a));b=qt(list(b))
    while b:a,b=b,qr(a,b)
    return[ qm(v,qi(a[-1]))for v in a]if a else[]
def qrestrict(poly):
    out=[zero]*(int(poly.degrees()[1])+1);powers=[unit]
    for i in range(int(poly.degrees()[0])):powers.append(qm(powers[-1],(fmpq(0),fmpq(1))))
    for e,c in poly.to_dict().items():
        assert e[2]==0
        out[int(e[1])]=qa(out[int(e[1])],qm((c,fmpq(0)),powers[int(e[0])]))
    return qt(out)

cases=[];fu,first_factors=Ds[0].factor();first_product=ctx.constant(fu)
for F,multiplicity in first_factors:first_product*=F**int(multiplicity)
assert first_product==Ds[0]
for F,multiplicity in first_factors:
    if F.gcd(S).total_degree()>0:
        cases.append({'factor':str(F),'case':'declared_base_unit'});continue
    degree_tau=int(F.degrees()[1]);degree_k=int(F.degrees()[0])
    if degree_tau==1:
        ac={};bc={}
        for e,c in F.to_dict().items():
            assert e[2]==0 and e[1]in[0,1]
            (ac if e[1]else bc)[int(e[0])]=c
        a,b=upoly(ac),upoly(bc);assert a.gcd(b).degree()==0
        # F=0 implies a!=0 at EVERY closed point, since gcd(a,b)=1.
        g=fmpq_poly([]);degrees=[]
        for D in Ds:
            p=restrict_linear_tau(D,a,b);g=g.gcd(p);degrees.append(g.degree())
        known=restrict_linear_tau(S,a,b);remaining,powers=strip_known(g,known)
        rec={'factor':str(F),'case':'primitive_linear_tau_curve','tau_coefficient':list(map(str,a.coeffs())),'constant_coefficient':list(map(str,b.coeffs())),'coefficient_gcd_degree':a.gcd(b).degree(),'successive_actual_D_restriction_gcd_degrees':degrees,'actual_final_gcd_coefficients':list(map(str,g.coeffs())),'remaining_bad_degree_outside_declared_base_units':remaining.degree(),'unit_stripping_rounds':powers}
        cases.append(rec);print('EXACT_LINEAR_CURVE_COVER',str(F),'degrees',degrees,'remaining',remaining.degree(),flush=True)
    elif degree_tau==0 and degree_k==1:
        # The only non-base-unit vertical linear factor of D1 is k-2.
        assert F/F.leading_coefficient()==k-2
        g=fmpq_poly([]);degrees=[]
        for D in Ds:
            d={}
            for e,c in D.to_dict().items():d[int(e[1])]=d.get(int(e[1]),0)+c*2**int(e[0])
            g=g.gcd(upoly(d));degrees.append(g.degree())
        remaining,powers=strip_known(g,x*(x-4))
        cases.append({'factor':str(F),'case':'entire_vertical_k2','successive_actual_D_restriction_gcd_degrees':degrees,'actual_final_gcd_coefficients':list(map(str,g.coeffs())),'remaining_bad_degree_outside_declared_base_units':remaining.degree(),'unit_stripping_rounds':powers});print('EXACT_K2_COVER',degrees,'remaining',remaining.degree(),flush=True)
    elif degree_tau==0 and degree_k==2:
        assert F/F.leading_coefficient()==(2*k*k+k+2)/2
        # Discriminant -15, so the quadratic is irreducible over QQ.
        g=[];degrees=[]
        for D in Ds:g=qg(g,qrestrict(D));degrees.append(len(g)-1)
        known=[zero,(fmpq(-4),fmpq(0)),unit];powers=0
        while len(g)>1:
            h=qg(g,known)
            if len(h)==1:break
            # exact quotient, keeping the remainder as a checked invariant
            a=list(g);quot=[zero]*(len(a)-len(h)+1);inv=qi(h[-1])
            while len(a)>=len(h):
                c=qm(a[-1],inv);shift=len(a)-len(h);quot[shift]=qa(quot[shift],c)
                for j,v in enumerate(h):a[j+shift]=qa(a[j+shift],qn(qm(c,v)))
                qt(a)
            assert not a;g=qt(quot);powers+=1
        cases.append({'factor':str(F),'case':'entire_irreducible_vertical_quadratic_over_exact_QQ_extension','irreducibility_discriminant':'-15','successive_actual_D_restriction_gcd_degrees':degrees,'remaining_bad_degree_outside_tau_zero_four':len(g)-1,'remaining_polynomial_coefficients':[[str(a),str(b)]for a,b in g],'unit_stripping_rounds':powers});print('EXACT_QUADRATIC_FIELD_COVER',degrees,'remaining',len(g)-1,flush=True)
    else:raise AssertionError(('UNHANDLED_ACTUAL_FIRST_DENOMINATOR_FACTOR',str(F)))
bad=[r for r in cases if r.get('remaining_bad_degree_outside_declared_base_units',r.get('remaining_bad_degree_outside_tau_zero_four',0))!=0]
r={'status':'PASS_EIGHT_ACTUAL_INTEGER_FRAMES_COVER_ALL_CLOSED_K_TAU_WITH_K_TAU_KSQUARED_MINUSONE_TAU_MINUSFOUR_UNITS'if not bad else'EXACT_CLOSED_DOMAIN_COVER_STILL_HAS_RECORDED_BAD_FIBRES','declared_base_unit_product':str(S),'cases':cases,'uncovered_cases':bad,'scope':'Cover of the actual denominator domains only. All original/conditional source bindings and K/linear necessities remain separate. No bivariate-gcd inference or CAS.','seconds':time.monotonic()-started}
Path('work/6536_native_eight_frame_closed_domain_cover.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
