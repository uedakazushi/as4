#!/usr/bin/env python3
"""All h1 projective fibers:T!=0,2,4,including all four former pole roots.

Global homogeneous original top,all projective reflection wedges,two
actual regular quartic-field tensors and finite29 full Koszul filtrations.
600s whole,120s each finite seed,2GiB.No original-candidate exhaustion.
"""
import argparse,functools,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,nmod_poly,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFraction
from first_I_reflected_regular_points import ROOT,archive
from first_I_tau_line_h1_quadratic_tensor import construct
from first_I_h1_homogeneous_top_frame import linear_frame,tensor
from first_I_h1_F2_finite_local_geometry import compute as seed_compute
from first_I_simple_tau2_actual_cubic_ranks import field_rank
from verify_first_I_tau_line_exception_factors_irreducible import frobenius_irreducible
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_h1_all_projective_fibers_AS.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    B,F,T,ii,s,u,z,C,W,R=construct();p,q=linear_frame(B);C0,W0,R0=tensor(B,p);C1,W1,R1=tensor(B,[a+b for a,b in zip(p,q)])
    assert all(F(a)+F(b)*s==v for a,b,v in zip(p,q,z))
    for actual,low,high in[(C,C0,C1),(W,W0,W1),(R,R0,R1)]:assert all(F(a)+F(b-a)*s==v for ar,br,vr in zip(low,high,actual)for a,b,v in zip(ar,br,vr))
    tb=B(B.parameters[0]);im=B(sp.I);aa=-2*im*(tb*tb-(8+4*im)*tb+16+12*im);bb=-2*(tb*tb-(4+2*im)*tb+4+8*im);cc=im*(tb*tb-4*tb+4*im)/2
    assert bb*bb-4*aa*cc==16*tb*(tb-4)*(tb-3)
    expected_p=[im*tb/2,B.one/2,-im*(tb-4)/2,-B.one/2-im,B.zero,im/2,-B.one/4,-im*(tb-2)/4,B.one/4+im/2,im*(tb+2)/4,B.zero,B.one]
    expected_q=[tb*(-1+im),B.one,(2-im)*(tb-4),-2*im,B.one,-2+im,-3*B.one/2,(B.one-im)*(tb-3-im)/2,-B.one/2+im,im*(tb+2+4*im)/2,-tb,B.zero]
    assert p==expected_p and q==expected_q
    assert all(all(m[0]==0 for m in c.den.to_dict())for c in p+q)
    @functools.lru_cache(None)
    def global_pf(indices):
        if not indices:return F.one
        return sum(((-1 if j%2==0 else 1)*C[indices[0]][indices[j]]*global_pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),F.zero)
    assert aa**3*global_pf(tuple(range(6))).norm()==16*tb**6*(tb-4)**2*(tb-2)**5
    print('GLOBAL_POLYNOMIAL_TOP_AND_PROJECTIVE_P_RESULTANT_EXACT',flush=True)
    conjugateB=lambda c:GaussianMultivariateFraction(B,c.real,-c.imag,c.den)
    conjugate=lambda c:NativeQuadraticFraction(F,conjugateB(c.a),conjugateB(c.b))
    root=F.generator
    def charts(a,b,c,pp,qq):
        X=[-F(b)+4*root,2*F(a)];Y=[-2*F(c),F(b)+4*root]
        assert X[0]*Y[1]==X[1]*Y[0]
        for pair in[X,Y]:assert not(F(a)*pair[0]**2+F(b)*pair[0]*pair[1]+F(c)*pair[1]**2)
        return[[F(x)*pair[1]+F(y)*pair[0]for x,y in zip(pp,qq)]for pair in[X,Y]]
    plus=charts(aa,bb,cc,p,q);minus=charts(conjugateB(aa),conjugateB(bb),conjugateB(cc),[conjugateB(x)for x in p],[conjugateB(x)for x in q])
    ref='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json';raw=archive(ref);ctx=fmpq_mpoly_ctx.get(('x','y','t'));weights=[0,1,0,1,1,0,1,0,1,0,0,1];J=[]
    for i,row in enumerate(raw['reflection_T']):
        rr=[]
        for j,text in enumerate(row):
            out=F.zero
            for m,c in fmpq_mpoly(text,ctx).to_dict().items():
                e=int(m[2])+weights[j]-weights[i];assert e%2==0;out+=F(sp.Rational(str(c)))*T**(e//2)
            rr.append(out)
        J.append(rr)
    assert all(sum((J[i][k]*J[k][j]for k in range(12)),F.zero)==int(i==j)for i,j in itertools.product(range(12),repeat=2))
    assert all(not entry.b for row in J for entry in row)
    unit_ratio=None
    source_q=[[b-a for a,b in zip(ar,br)]for ar,br in zip(W0,W1)]
    for top_vector,source_tensor in[(p,W0),(q,source_q)]:
        changed_top=[sum((entry.a*v for entry,v in zip(row,top_vector)),B.zero)for row in J]
        target_tensor=tensor(B,changed_top)[1];actual={};scales=[B.one,B.one/tb,B.one,B.one/tb]
        for word in itertools.product(range(4),repeat=4):
            value=source_tensor[4*word[0]+word[1]][4*word[2]+word[3]]
            for letter in word:value*=scales[letter]
            actual[tuple(3-letter for letter in word)]=value
        pivot=next(word for word in actual if target_tensor[4*word[0]+word[1]][4*word[2]+word[3]])
        ratio=actual[pivot]/target_tensor[4*pivot[0]+pivot[1]][4*pivot[2]+pivot[3]]
        assert ratio and not ratio.imag
        if unit_ratio is None:unit_ratio=ratio
        else:assert unit_ratio==ratio
        assert all(actual[word]==ratio*target_tensor[4*word[0]+word[1]][4*word[2]+word[3]]for word in actual)
    for pol in[unit_ratio.real,unit_ratio.den]:
        data=pol.to_dict();power=min(m[0]for m in data);assert len(data)==1,'the universal generator-transform scalar must be a T-unit'
    print('GLOBAL_UNNORMALIZED_J_ALL512_ORIGINAL_TENSOR_ENTRIES_UNIT',flush=True)
    wedges=0
    for source in plus:
        changed=[sum((a*v for a,v in zip(row,source)),F.zero)for row in J]
        for target in minus:
            for i,j in itertools.combinations(range(12),2):assert not(changed[i]*target[j]-changed[j]*target[i]);wedges+=1
    assert wedges==264
    parent=archive('certificates/first_I_h1_uniform_Koszul_open.json.gz');f=[fmpq_poly([fmpq(c)for c in row])for row in parent['squarefree_exception_factors']if len(row)>2][1];assert f.degree()==4 and f(3)==1
    mod3=nmod_poly([int(c.numerator)*pow(int(c.denominator),-1,3)%3 for c in f.coeffs()],3);assert mod3.degree()==4;frobenius_irreducible(mod3,3)
    tau=fmpq_poly([0,1]);one=fmpq_poly([1]);zero=fmpq_poly([])
    def inv(a):
        g,b,c=a.xgcd(f);assert g.degree()==0;return(b/g[0])%f
    ireg=(-(tau-4)**2*inv(4*(tau-3)))%f;assert not(ireg*ireg+1)%f
    Areg=(tau*tau-(8+4*ireg)*tau+16+12*ireg)%f;assert Areg==2*(tau-4)**2%f and Areg
    kp=(-(tau*tau-(4-2*ireg)*tau+4-8*ireg)/2)%f;assert not(kp*kp-tau*(tau-4)*(tau-3))%f
    def poly(v):
        d=v.to_dict();return fmpq_poly([d.get((j,),0)for j in range(max((m[0]for m in d),default=-1)+1)])
    def value(c):return((poly(c.real)+ireg*poly(c.imag))*inv(poly(c.den)))%f
    pval,qval=[value(x)for x in p],[value(x)for x in q]
    cb0,cb1=[[[value(x)for x in row]for row in M]for M in[C0,C1]];wb0,wb1=[[[value(x)for x in row]for row in M]for M in[W0,W1]]
    records=[]
    for sign in[1,-1]:
        kappa=sign*kp;a=(-2*ireg*Areg)%f;b=(-2*(tau*tau-(4+2*ireg)*tau+4+8*ireg))%f;ss=((-b+4*kappa)*inv(2*a))%f
        top=[(x+y*ss)%f for x,y in zip(pval,qval)];CF=[[(x+(y-x)*ss)%f for x,y in zip(ar,br)]for ar,br in zip(cb0,cb1)];WF=[[(x+(y-x)*ss)%f for x,y in zip(ar,br)]for ar,br in zip(wb0,wb1)]
        assert top[4]==ss and top[11]==1
        @functools.lru_cache(None)
        def pf(indices):
            if not indices:return one
            return sum(((-1 if j%2==0 else 1)*CF[indices[0]][indices[j]]*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))),zero)%f
        assert pf(tuple(range(6))) and all(not pf(tuple(range(6))+(a,b))for a,b in itertools.combinations(range(6,12),2))
        coefficient=lambda word:WF[4*word[0]+word[1]][4*word[2]+word[3]]
        assert all(not(coefficient(word)-ireg*coefficient(word[-1:]+word[:-1]))%f for word in itertools.product(range(4),repeat=4))
        ranks=[field_rank([[coefficient((a,)+word)for word in itertools.product(range(4),repeat=3)]for a in range(4)],f),field_rank(WF,f),field_rank([[coefficient(word+(a,))for a in range(4)]for word in itertools.product(range(4),repeat=3)],f)];assert ranks==[4,6,4]
        def ev(poly):
            out=0
            for c in poly.coeffs():assert int(c.denominator)%29;out=(out+int(c.numerator)*pow(int(c.denominator),-1,29))%29
            return out
        assert ev(ireg)==12 and int(f(1))%29==0 and int(f.derivative()(1))%29
        kres=ev(kappa);assert kres in[8,21];actual=[[ev(c)for c in row]for row in WF]
        for c in top+[x for row in CF for x in row]:ev(c)
        assert time.monotonic()-start<480;seed=seed_compute(29,kres);signal.alarm(max(1,int(600-(time.monotonic()-start))));assert seed['i_residue']==12 and seed['actual_original_tensor']==actual
        bad=[row[:]for row in actual];bad[0][0]=(bad[0][0]+1)%29;assert bad!=seed['actual_original_tensor']
        records.append({'k_sign':sign,'regular_branch_i_coefficients':list(map(str,ireg.coeffs())),'k_coefficients':list(map(str,kappa.coeffs())),'s_coefficients':list(map(str,ss.coeffs())),'original_top_coefficients':[list(map(str,c.coeffs()))for c in top],'generic_flattening_ranks':ranks,'all_original_border_Pfaffians_and_cyclicity_exact':True,'all_original_top_tensor_coefficients_integral_at_T1_mod29':True,'actual_finite29_Koszul_seed':seed,'actual_tensor_corruption_rejected':True})
    def eb(c):return{'real':list(map(str,poly(c.real).coeffs())),'imag':list(map(str,poly(c.imag).coeffs())),'den':list(map(str,poly(c.den).coeffs()))}
    pins=['code/first_I_h1_homogeneous_top_frame.py','code/first_I_h1_F2_finite_local_geometry.py','code/finite_quadratic_field_tower.py','code/first_I_tau_line_h1_quadratic_tensor.py',ref,'certificates/first_I_h1_F4_F9_arithmetic_AS.json.gz','certificates/first_I_h1_uniform_open_isomorphisms.json.gz','code/first_I_simple_tau2_F9_Koszul_filtration.py','code/verify_first_I_simple_tau2_arithmetic_AS.py']
    report={'status':'ALL_PROJECTIVE_H1_CONSTRUCTED_FIBERS_KOSZUL_AS4_NO_PARAMETER_EXCEPTIONS_OUTSIDE_0_2_4',
        'scope':'x=y=1,h=1 projective constructed family,T!=0,2,4,both scalar Nakayama signs',
        'global_original_top_linear_coefficients':{'v11_coefficients':[eb(c)for c in p],'s_coefficients':[eb(c)for c in q]},
        'global_top_denominators_supported_only_at_0_2':True,'all_original_generic_top_C_W_R_coefficients_reconstructed':True,
        'projective_quadratic_root_pairs':['[-b+4k:2a]','[-2c:b+4k]'],'all_projective_root_and_gluing_identities_exact':True,
        'reflection_all264_projective_wedges_exact':True,'original_reflection_square_identity_exact':True,
        'F2_irreducibility_mod3_full_Frobenius':list(map(int,mod3.coeffs())),'F2_regular_field_proofs':records,
        'all_four_old_pole_values_and_both_projective_charts_AS':True,'remaining_h1_constructed_parameter_exceptions':0,
        'complete_within_family_isomorphism_invariant':'(scalar Nakayama sign,T,k),k^2=T(T-4)(T-3)',
        'classes_per_scalar_sign':'two atT!=3,one atT3','full_graded_Aut':'Gm','nontrivial_unipotent_lifts':'NONE_CHAR0',
        'pinned_inputs':{x:hashlib.sha256((ROOT/x).read_bytes()).hexdigest()for x in pins},
        'limits':['Only the projective constructed h1 family is completed;original-candidate exhaustiveness is not asserted.','The h=+i,-i branches,other parameters/forms and fullAS4 remain OPEN.','AtT3 only geometric AS fibers,not a Koszul claim over the nonreduced coefficient base,are asserted.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();report=compute()
    if args.generate:write_new_archive(ROOT/CERT,report)
    else:assert report==archive(CERT),'all projective h1 fiber replay mismatch'
