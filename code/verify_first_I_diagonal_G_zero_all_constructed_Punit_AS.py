#!/usr/bin/env python3
"""All closed constructed G0 AS iff individualPunit, four exact nine-norm charts.

Accepted coordinates100degree/40000bits; separate scalar formulas and zero
identities1600degree/250000bits.120s stages/600s whole/2GiB, no new cap.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_G_zero_conic_geometry import run as geometry
from first_I_diagonal_G_zero_nil_parent_descent import run as parents
from first_I_diagonal_G_zero_raw_norms import run as chart
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_G_zero_all_constructed_individual_Punit_AS_with_point_norm.json.gz'


def base_and_bridges():
    r,n,T=sp.symbols('r n T');N=(r*r+1)/(2*r);TT=(r-3)**2/2;D=r*r-6*r+1;GG=-T*T+(2*n*n-6*n+8)*T-9*n*n+30*n-25;L=n+1-T;M=(n-1)**2-T;H=T*T+(n*n-3*n-8)*T+(n-5)**2*(n+1);rr=(T-4)/(n-3)
    assert not sp.cancel(GG.subs({n:N,T:TT}));assert not sp.cancel(2*(T-4)*(n-3)*(n-(rr*rr+1)/(2*rr))-GG);assert not sp.cancel(2*(n-3)**2*(T-(rr-3)**2/2)-GG)
    assert not sp.cancel(N+1-(r+1)**2/(2*r));assert not sp.cancel(N-3-D/(2*r));assert not sp.cancel(TT-4-D/2)
    assert not sp.cancel(L.subs({n:N,T:TT})+(r-1)*D/(2*r));assert not sp.cancel(M.subs({n:N,T:TT})+D*(r*r-2*r-1)/(4*r*r));assert not sp.cancel(H.subs({n:N,T:TT})-(3*r+1)*(r*r+1)*D*D/(8*r**3))
    up=sp.Matrix([0,1,0,0]);um=sp.Matrix([0,1,0,D/4]);ep=sp.Matrix([1,0,(r+1)/2,(r+1)/2]);em=sp.Matrix([1,0,-(r*r-4*r-1)/2,-(r-3)*(r+1)/4]);dd=sp.factor(sp.Matrix.hstack(up,ep,um,em).det());assert not sp.cancel(dd+r*(r-3)*D/8)
    return{'G':str(GG),'normalization_n_T':[str(N),str(TT)],'normalization_inverse':'r=(T-4)/(n-3);both displayed inverse numerators equal original G','base_domain':'r(r-3)(r+1)(r2-6r+1)!=0','exact_L_M_H_restrictions':[str(sp.factor(p.subs({n:N,T:TT})))for p in[L,M,H]],'known_all_closed_bridges':'r1 is L0; r2-2r-1 is M0; (3r+1)(r2+1) is H0.Each is already constructedAS iffPunit by125/126/129.','nil_parent_complement_determinant':str(dd),'both_nakayama_signs':'Conjugate all Gaussian coefficients i->-i in every identity.','both_marker_roots_and_t_signs':'The actual J/xi descent covers h,h^-1;the actual q-conjugation/D*J/Hilbert90 descent covers q=+/-sqrt2,t=(r-3)/q.No Zhang-twist substitution.'}


def descent_units(geo):
    r=sp.Symbol('r');q=sp.sqrt(2);source=geo['previous'];D=r*r-6*r+1
    def dec(c):
        if isinstance(c,list):return dec(c[0])+q*dec(c[1])
        p=lambda data:sum(sp.Rational(a)*r**m[0]for m,a in data)
        return(p(c['real'])+sp.I*p(c['imag']))/p(c['den'])
    eq=lambda e:not sp.simplify(sp.radsimp(e))
    assert eq(dec(source['previous']['plane_coordinate_determinant_norm'])-(r+1)**4*D*D/(16*r**4));assert eq(dec(source['second_Hilbert90_scalar'])+8*q*(r-3)/(r-3-2*q)**2);assert eq(dec(source['tensor_primitive_common_scalar'])-1/(r**3*(r-3)**3))
    return{'first_plane_coordinate_determinant_xi_norm':'(r+1)^4(r2-6r+1)^2/(16r4)','second_Hilbert90_scalar':'-8sqrt2(r-3)/(r-3-2sqrt2)^2','tensor_primitive_common_scalar':'1/(r3(r-3)^3)','all_actual_values_checked_exact':True,'zero_and_pole_support':'All zeros and poles of the displayed plane/tensor scalar changes are outside r(r-3)(r+1)(r2-6r+1)!=0.The first generator change has determinant proportional to xi2,second determinant=(t-2)^2/(4t2),also units.'}


def clean(value):
    if isinstance(value,dict):return{k:clean(v)for k,v in value.items()if k!='seconds'}
    if isinstance(value,list):return[clean(v)for v in value]
    return value


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();base=base_and_bridges();stage();geo=geometry();units=descent_units(geo);stage();par=parents()[-1];x=fmpq_poly([0,1]);allowed=x*(x-3)*(x+1)*(x*x-6*x+1)*(x-1)*(x*x-2*x-1)*(3*x+1)*(x*x+1);allowed/=allowed.leading_coefficient();charts={};covers=[]
    for sign in[1,-1]:
        ds=[]
        for model,cc in[(2,0),(1,2)]:
            stage();report=chart(cc,sign,model);assert report['affine_projective_point_norm']['Y0_equals_kY1_exact'];charts[f'model{model}_chart{cc}_sign{sign}']=report;ds.append(fmpq_poly([fmpq(c)for c in report['D']]))
        g,a,b=ds[0].xgcd(ds[1]);lc=g.leading_coefficient();g,a,b=[p/lc for p in[g,a,b]];assert g==allowed and a*ds[0]+b*ds[1]==allowed;covers.append({'nil_sign':sign,'model_and_chart_pairs':[[2,0],[1,2]],'Ddegrees':[p.degree()for p in ds],'gcd':list(map(str,g.coeffs())),'positive_Bezout_weights':[list(map(str,p.coeffs()))for p in[a,b]]})
    pins=['code/first_I_diagonal_G_zero_descended_plane.py','code/first_I_diagonal_G_zero_entire_plane_constant_descent.py','code/first_I_diagonal_G_zero_quartic_tensor.py','code/first_I_diagonal_G_zero_nil_parent_descent.py','code/first_I_diagonal_G_zero_conic_geometry.py','code/first_I_diagonal_G_zero_Koszul_witnesses.py','code/first_I_diagonal_G_zero_raw_norms.py','code/first_I_diagonal_L_zero_remaining_cubic_tensor.py','code/first_I_diagonal_L_zero_remaining_raw_norms.py','code/first_I_diagonal_bounded_gaussian.py','code/first_I_primitive_tower_rows.py','code/exact_gaussian_multivariate_function.py','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_full_constructed_Punit_divisor.json.gz','certificates/first_I_diagonal_all_constructed_Pzero_target_exclusion.json.gz','certificates/first_I_diagonal_L_zero_all_constructed_individual_Punit_AS.json.gz','certificates/first_I_diagonal_M_zero_all_constructed_individual_Punit_AS_and_uniform_Aut.json.gz','certificates/first_I_diagonal_H_zero_all_constructed_individual_Punit_AS.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json','research/proofs/FIRST_I_HI_UNIFORM_KOSZUL_OPEN.tex','research/proofs/FIRST_I_DIAGONAL_INDEXED_CLOSED_AS_CLASSIFICATION.tex','research/proofs/FIRST_I_DIAGONAL_H_ZERO_ALL_CONSTRUCTED_PUNIT_AS.tex']
    for p in pins:assert(ROOT/p).is_file(),p
    out={'status':'ALL_CLOSED_G_ZERO_CONSTRUCTED_TARGET_AS_IFF_INDIVIDUAL_PUNIT_COMPLETE','base':'G0,n!=-1,3,t(T-4)!=0;all geometric points of the full constructed K12,both scalar Nakayama signs','normalization_and_known_closed_bridges':base,'actual_whole_plane_descent_units':units,'all_closed_original_conic_CI_cover':geo,'actual_inverse_transpose_nil_parent_descent':par,'four_actual_quartic_rank_and_pairing_norm_charts':charts,'two_positive_Bezout_covers':covers,'affine_point_map_obligation':'Each chart has an independent ninth norm for Y1 and the exact identity Y0=kY1.The map to the original finiteflat4 cover is defined and has inverse k=Y0/Y1;surjectivity of coordinate algebras and equal locallyfree ranks prove an isomorphism.No inference from primitive relation rows alone.',
    'sufficiency_logic':'The source four-plane colons,two perfect pairings,and all-degreeFrobenius/two-pencil lemmas apply to each Punit point.Each nil sign has two positive norm charts away from the exact known L/M/H bridges;those bridges complete the whole G0.The h1 branch is already complete118,and all Pzero points are targetexcluded128.','coordinate_and_scalar_separation':'Every returned tensor,relation,plane,andpairing coordinate is checked in the original100degree/40000bit domain.Projective scalarCramer formulas,scalar zero identities returning no coordinate,and final norms are checked in the retained1600degree/250000bit domain.The old107/102/101 stops were not turned into passes.','retained_fulliso_and_Aut':'Retained full constructed graded-isomorphism formula,uniformAutGm,and no nonidentityunipotents now apply to all G0 constructed targetAS.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This is constructedG0 AS iffPunit,not originalwholeG0/diagonalcandidateexhaustion.','The remaining-marker fulltwo-parameter Punit sufficiency outside the known opens/loci,otherforms,and fullAS4 remainOPEN.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS all closed G0 constructed AS iff Punit','seconds',time.monotonic()-start,flush=True);return clean(out)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'G0 all-closed constructed AS certificate mismatch'
