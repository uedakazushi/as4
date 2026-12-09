"""Complete all-closed constructed h1 AS on the simultaneous4-Punit base.

Resolve R by exact normalization,6 positive raw source-norm charts,Bezout,
and retained Aline/D1/Q bridge theorems;fresh full original rational fiber.
600s/2GiB,120s stages;all coefficient/scalar bounds retained.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_diagonal_h1_R_zero_raw_norms import run as chart
from first_I_diagonal_h1_Aline_zero_remaining_seed_probe import check_at,EncodedFinite
from first_I_diagonal_original_finite_source import selected_minor,conditional_minors
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_h1_all_simultaneous_Punit_closed_AS.json.gz'
OLD='certificates/first_I_diagonal_indexed_closed_AS_classification.json.gz'


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);u,n,T=sp.symbols('u n T');R=(2*T-9)*n*n+(-4*T**3+42*T*T-146*T+174)*n-4*T**4+60*T**3-343*T*T+876*T-841;B=2*T**3-21*T*T+73*T-87;assert not sp.expand(((2*T-9)*n-B)**2-T*(T-4)**3*(2*T-7)**2-(2*T-9)*R);assert not sp.expand(R.subs(T,sp.Rational(7,2))+2*(n-sp.Rational(3,2))**2);assert not sp.expand(R.subs(T,sp.Rational(9,2))-3*(n-sp.Rational(35,6)))
    tr=u+1/u;nr=(4*u**8-8*u**6+11*u**4-5*u*u+1)/(u*u*(2*u*u-1));tt=tr*tr;A=nr+tt-7;k=(u*u-1)**2*(4*u**6-4*u**4+u*u+1)/(u**3*(2*u*u-1));delta=-2*(4*u**8-6*u**6+5*u**4-2*u*u+1);theta0=(u*u-1)*(2*u*u-1)/(u*(2*u*u+1));a=-(tt-4)*(nr*nr*tt-3*nr*nr-8*nr*tt+26*nr+tt*tt+7*tt-35)/A**2;b=tr*(nr-3)*(tt-4)/A**2;assert not sp.cancel(R.subs({n:nr,T:tt}));assert not sp.cancel((tt-4)*(nr*nr-6*nr+4*tt-7)-k*k);assert not sp.cancel(a+b*k-theta0**2)and not sp.cancel(a-b*k-(u*u-1)**2*delta/(4*u**8));nodal=2*u**4-3*u*u+2
    for q in[nr-sp.Rational(3,2),tt-sp.Rational(7,2)]:assert not sp.rem(sp.fraction(sp.cancel(q))[0],nodal,u)
    z=sp.Symbol('z');assert sp.cancel(nr.subs(u,-u)-nr)==0;num,den=sp.fraction(sp.cancel(nr));evz=lambda p:sum(c*2**(m[0]//2)for m,c in sp.Poly(p,u).terms());assert evz(num)/evz(den)==sp.Rational(35,6)
    items={}
    for mode,j in[('rational_plus',0),('rational_plus',1),('rational_minus',0),('rational_minus',1),('quadratic',0),('quadratic',1)]:items[mode+str(j)]=chart(mode,j)
    x=fmpq_poly([0,1]);q8=4*x**8-4*x**6+x**4+1;records=[];allowed=fmpq_poly([fmpq(c)for c in items['rational_plus0']['allowed_model_domain']]);allowed=allowed//allowed.gcd(allowed.derivative());allowed/=allowed.leading_coefficient()
    for name,keys,want in[('rational_signs_patched_by_J',['rational_plus0','rational_plus1','rational_minus0','rational_minus1'],allowed),('quadratic_points_with_Q_bridge',['quadratic0','quadratic1'],allowed*q8/q8.leading_coefficient())]:
        ds=[fmpq_poly([fmpq(c)for c in items[k]['D']])for k in keys];g=ds[0];co=[fmpq_poly([1])]
        for d in ds[1:]:h,v,w=g.xgcd(d);co=[v*c for c in co]+[w];g=h
        lc=g.leading_coefficient();g/=lc;co=[c/lc for c in co];assert g==want and sum((c*d for c,d in zip(co,ds)),fmpq_poly([]))==g;assert all(c.degree()<=1600 and all(abs(int(v.numerator)).bit_length()<=250000 and int(v.denominator).bit_length()<=250000 for v in c.coeffs())for c in co);records.append({'cover':name,'chart_keys':keys,'Ddegrees':[d.degree()for d in ds],'positive_Bezout_coefficients':[list(map(str,c.coeffs()))for c in co],'gcd':list(map(str,g.coeffs()))})
    Qpull=2*(u*u-1)**2*(2*u**4-2*u*u+1)*(4*u**8-4*u**6+u**4+1)/(u**4*(2*u*u-1)**2);assert not sp.cancel((nr-3)**2+tt*(tt-4)-Qpull)
    old=archive(OLD);p=1009;norms=check_at(old,507,571,p);discs=[];table=old['coefficient_atlas']['coefficient_algebra']['multiplication_table']
    for im in[469,540]:
        f=EncodedFinite(table,571,507,p,im);trace=[sum(f.table[a][j][j]for j in range(4))%p for a in range(4)];gram=[[sum(f.table[a][b][k]*trace[k]for k in range(4))%p for b in range(4)]for a in range(4)];disc=int(nmod_mat(gram,p).det());assert disc;discs.append({'i':im,'trace_matrix':gram,'determinant':disc})
    one=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');two=archive('certificates/first_I_simple_xy_one_generic_exhaustion.json.gz')['fresh_full_original_necessary_source_and_restricted_dual_quotient'];d,*_=selected_minor(p,132,507,one);e,f=conditional_minors(p,132,507,two);assert d and e and f
    pins=['code/first_I_diagonal_h1_R_zero_tensors.py','code/first_I_diagonal_h1_R_zero_chart_Koszul_witnesses.py','code/first_I_diagonal_h1_R_zero_raw_norms.py','code/first_I_diagonal_h1_Aline_zero_remaining_seed_probe.py','code/first_I_diagonal_original_finite_source.py',OLD,'certificates/first_I_diagonal_h1_two_explicit_exception_curves.json.gz','certificates/first_I_diagonal_h1_Q_curve_all_closed_AS.json.gz','certificates/first_I_diagonal_h1_Aline_zero_all_closed_AS.json.gz','certificates/first_I_diagonal_h1_D1_zero_all_closed_AS.json.gz'];out={'status':'ALL_CLOSED_CONSTRUCTED_H1_SIMULTANEOUS_ALL4_PUNIT_DOMAIN_KOSZUL_AS4_COMPLETE','domain':'t(n+1)(n-3)(T-4)L*G!=0,T=t^2;simultaneous all4-Punit coefficient domain','all_closed_h1_result':'Every geometric h1 point is KoszulAS4 on both Nakayama signs,with H=(1-z)^-4;no remaining Q/R or coefficient-discriminant/norm exceptions inside this domain.','R_normalization':{'n':str(nr),'t':str(tr),'generic_inverse':'xi=((2T-9)n-(2T^3-21T^2+73T-87))/(t(T-4)(2T-7));u=(t+xi)/2','T7over2_special':'n3/2;both finite roots2u4-3u2+2 lift the point.','T9over2_special':'n35/6;u^2=2 is the finite branch,u^2=1/2 is a pole and not lost finite data.','kappa_positive':str(k),'theta_rational':str(theta0),'quadratic_rho_square':str(delta)},'all_six_exact_raw_source_norm_charts':items,'positive_Bezout_atlases':records,'bridge_loci':{'2u2+1':'Aline0;112 applies','4u6-4u4+u2+1':'first discriminant0;114 applies','4u8-4u6+u4+1':'Q0;116 applies'},'h1_geometric_point_counts':'2 length2 points iff n^2-6n+4T-7=0;otherwise4 distinct points.','h1_same_fiber_classification':'For n!=0 exactly1 class/sign on the ramification curve,otherwise2;allAutGm,no nonidentity unipotents.At n0 retain full finite12-matrix iso/Aut criterion.','expanded_original_classification_open':'U109 intersect pi(V111remaining),with NO extra h1 norm/discriminant condition.All closed original Punit candidates equal constructed flat12 geometric points and allAS;full finite12 iso/Aut criterion.','complete_new_rational_fiber':{'u':2,'n':'669/28','t':'5/2','proper_place':{'p':p,'n':132,'t':507,'h':571},'all_remaining_seven_norm_operators':norms,'remaining_quartic_trace_discriminants':discs,'fresh_original1132_471_330minors':[d,e,f],'conclusion':'12 DISTINCT original candidates,6classes per scalar sign,allAutGm,no nonidentity unipotents.'},'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Completion is only the constructed h1 simultaneous-all4-Punit coefficient domain.','Individual Punit points on L/G0,other marked roots/source complements,other forms and fullAS4remainOPEN.']};signal.alarm(0);print('PASS full all-closed h1 simultaneous4-Punit AS and original-classification-open extension','minors',d,e,f,'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'global h1 all simultaneous-unit closed AS mismatch'
