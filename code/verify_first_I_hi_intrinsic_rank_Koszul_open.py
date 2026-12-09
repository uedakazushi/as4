#!/usr/bin/env python3
"""All closed constructed hi points on the intrinsic degree23 AS open.

600s/2GiB;frozen field/product/scalar gates retained.The fresh source
rank atlases,positive gcds,regular hyperplane identities,and a new
finite place outside the old degree89 open are independently replayed.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_intrinsic_primitive_atlas import compute as atlas
from first_I_hi_fixed_Koszul_data import load
from first_I_hi_quartic_coefficient_algebra import decode_field,Element
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from finite_quadratic_field_tower import PrimeField
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_intrinsic_rank_Koszul_open.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=atlas();signal.alarm(max(1,int(600-(time.monotonic()-start))))
    poly=lambda c:fmpq_poly([fmpq(x)for x in c]);rad=lambda p:p//p.gcd(p.derivative())if p.degree()>0 else fmpq_poly([1]);D=poly(r['squarefree_QQ_exclusion_polynomial']);D0=poly(r['fixed_regularity_and_hyperplane_polynomial']);assert D.degree()==23 and D==D0 and D.gcd(D.derivative()).degree()==0 and r['allowed_exception_upper_bound']==20
    product=fmpq_poly([1]);factors=[]
    for coefficients in r['squarefree_factors']:
        p=poly(coefficients);assert all(p.gcd(q).degree()==0 for q in factors);assert p.gcd(p.derivative()).degree()==0;product*=p;factors.append(p)
    assert product/product.leading_coefficient()==D
    for den in r['regular_scalar_denominators_without_quotient_basis']:assert not D%rad(poly(den))
    old=archive('certificates/first_I_hi_uniform_Koszul_open.json.gz')['all_original_cycles_norms_and_poles'];oldD=poly(old['squarefree_QQ_exclusion_polynomial']);assert oldD.degree()==89 and not oldD%D
    for rec in r['all_eight_original_rank_atlases']:
        G=poly(rec['exact_squarefree_norm_gcd']);weights=[poly(v)for v in rec['all_positive_Bezout_weights']];numerators=[poly(v['squarefree_numerator'])for v in rec['witnesses']];assert len(weights)==len(numerators)and sum((w*n for w,n in zip(weights,numerators)),fmpq_poly([]))==G and not D%G
        assert sum((w*n for w,n in zip([weights[0]+1]+weights[1:],numerators)),fmpq_poly([]))!=G
        for witness in rec['witnesses']:
            n=witness['norm'];assert poly(n['actual_QQ_norm_numerator']) and not D%rad(poly(n['actual_QQ_norm_denominator']))
    assert len(r['all_eight_original_rank_atlases'])==8
    branch=fmpq_poly([96,-744,493,-104,8]);assert D.gcd(branch).degree()==0 and D(3)and D(6)
    B,F,Q,R,W,planes,qs,source=load();zero,one=Q.zero,Q.one;total=lambda v:sum(v,zero);dot=lambda a,b:total(x*y for x,y in zip(a,b));dec=lambda c:NativeQuadraticFraction(Q,Element(F,[decode_field(B,x)for x in c[0]]),Element(F,[decode_field(B,x)for x in c[1]]));vec=lambda v:[dec(c)for c in v]
    for label in ['P+','P-']:
        assert any(c==one for c in qs[label])
        assert all(not total(R[k][4*a+b]*planes[label][0][a]*planes[label][0][b]for a,b in itertools.product(range(4),repeat=2))for k in range(6))
        for g in planes[label]:assert all(not total(qs[label][k]*total(R[k][4*a+b]*g[b]for b in range(4))for k in range(6))for a in range(4))
    initial=vec(source['initial_hyperplane_equation']);xx=[];hh=[]
    for j,record in enumerate(source['hyperplane_records']):
        x=vec(record['new_generator']);h=vec(record['actual_colon_equation']);raw=[total(qs['P+'if j%2==0 else'P-'][k]*total(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))for a in range(4)];pivot=dec(record['raw_nonzero_pivot']);assert pivot and all(a==pivot*b for a,b in zip(raw,h));assert all(not dot(h,g)for g in planes['P-'if j%2==0 else'P+']);xx.append(x);hh.append(h)
        if j:assert not dot(hh[j-1],x)
    assert all(not dot(initial,g)for g in planes['P+']+[xx[0]])and all(not(hh[-1][a]*initial[b]-hh[-1][b]*initial[a])for a,b in itertools.combinations(range(4),2))
    # This proper residue lies on an old excluded norm but in the new open.
    # It checks the unchanged 11 ideals without evaluating a quotient basis.
    p=1069;im=int(sp.sqrt_mod(-1,p,all_roots=True)[0]);ell=int(sp.sqrt_mod(12,p,all_roots=True)[0]);point={'p':p,'T':6,'i':im,'s':(1-im)*pow(2,-1,p)%p,'u':-(3+6*im)*pow(5,-1,p)%p,'l':ell}
    def rat(c):
        c=fmpq(c);assert int(c.denominator)%p;return int(c.numerator)*pow(int(c.denominator),-1,p)%p
    evpoly=lambda a:sum(rat(c)*pow(point['T'],j,p)for j,c in enumerate(a))%p
    assert evpoly(D.coeffs())and not evpoly(oldD.coeffs())
    def evbase(c):
        def ev(v):return sum(rat(a)*pow(6,int(m[0]),p)for m,a in v.to_dict().items())%p
        den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,p)%p
    def evfield(c):return sum(evbase(a)*pow(point['s'],m[0],p)*pow(point['u'],m[1],p)for a,m in zip(c.values,F.standard))%p
    def evquad(c):return(evfield(c.a)+ell*evfield(c.b))%p
    for g in F.api.basis:assert sum(evbase(c)*pow(point['s'],m[0],p)*pow(point['u'],m[1],p)for m,c in g.items())%p==0
    WW=[[evfield(c)for c in row]for row in W];P=PrimeField(p);up,eu=map(lambda v:list(map(evquad,v)),planes['P+']);um,em=map(lambda v:list(map(evquad,v)),planes['P-']);au=list(map(evquad,planes['Q+'][1]));am=list(map(evquad,planes['Q-'][1]));xxf=[list(map(evquad,x))for x in xx]
    spaces={1:[up],2:[um],3:[up,eu],4:[up,au],5:[um,em],6:[um,am],7:[up,eu,xxf[0]],8:[um,em,xxf[1]],9:[up,eu,xxf[2]],10:[um,em,xxf[3]],11:[[int(i==j)for j in range(4)]for i in range(4)]};steps={1:(0,up,1),2:(0,um,2),3:(1,eu,4),4:(1,au,5),5:(2,em,6),6:(2,am,3),7:(3,xxf[0],8),8:(5,xxf[1],9),9:(3,xxf[2],10),10:(5,xxf[3],7),11:(7,[0,0,0,1],11)};items=[]
    for j in range(1,12):
        rows,rank,cols=P.rref(spaces[j]);assert rank==len(spaces[j]);parent,g,target=steps[j];dims={1:[0,1,3,3,1],2:[0,2,5,4,1],3:[0,3,6,4,1],4:[0,4,6,4,1]}[rank];items.append({'ideal':j,'linear_subspace_basis':rows[:rank],'graded_ideal_dimensions':dims,'parent':parent,'new_generator':g,'colon':target})
    filtration={'ideals':items,'radical_ideal':11};basis,NF,mu,checks=apolar(P,WW);colons=check_filtration(P,basis,NF,mu,filtration);assert len(colons)==11
    pins=['code/first_I_hi_intrinsic_primitive_atlas.py','code/primitive_quartic_norm.py','code/first_I_hi_fixed_Koszul_data.py','code/first_I_hi_nil_parent_primitive_basis.py','code/first_I_hi_quartic_actual_tensor.py','code/first_I_hi_quartic_coefficient_algebra.py','certificates/first_I_hi_uniform_Koszul_open.json.gz','certificates/first_I_hi_native_quartic_generic_AS.json.gz','certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz']
    report={'status':'ALL_CLOSED_CONSTRUCTED_HI_KOSZUL_AS4_ON_EXPLICIT_DEGREE23_INTRINSIC_OPEN','fresh_original_source_rank_atlas':r,'all_eight_positive_norm_Bezout_covers_exact':True,'all_original_regular_nil_plane_hyperplane_products_and_closing_wedges_exact':True,'old89_divided_by_new23_exact_and_all_ramification_T3_T6_retained':True,'independent_all_degree_finite_replay_outside_old_open':{'proper_place':point,'new_D_unit_and_old_D_zero':True,'original_tensor':WW,'filtration':filtration,'all11_full_colons':colons,'quadratic_apolar_checks':checks},'actual_Bezout_weight_changes_rejected':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['At most20allowed parameter values remain unprocessed;excluded is not NONAS.','Generic zero minor specialization across quotient-basis poles uses the finitefree coefficient order and regular original source matrices.','No original candidate exhaustiveness or fullAS4 completeness.']}
    signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'intrinsic degree23 Koszul open replay mismatch'
