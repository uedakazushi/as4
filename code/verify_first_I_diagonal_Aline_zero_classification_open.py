"""Nonempty all-closed original AS-classification open on the boundary curve.

120s/2GiB: fresh original coverage minors,new proper-place evaluations of
retained exact rank8 norm operators,and fresh symbolic h1 reflection.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_h1_Aline_zero_remaining_seed_probe import EncodedFinite,check_at
from first_I_diagonal_h1_polynomial_plane import frame
from first_I_diagonal_original_finite_source import selected_minor,conditional_minors
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_Aline_zero_classification_open.json.gz'
OLD='certificates/first_I_diagonal_indexed_closed_AS_classification.json.gz'
H1='certificates/first_I_diagonal_h1_Aline_zero_all_closed_AS.json.gz'


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=archive(OLD);assert archive(H1)['status']=='ALL_CLOSED_ALINE_ZERO_H1_FOUR_POINTS_KOSZUL_AS4';norms=check_at(r,1,686);p=1009;assert(686**2-5*686+1)%p==0 and 21%p and not sp.sqrt(21).is_Rational
    discs=[];table=r['coefficient_atlas']['coefficient_algebra']['multiplication_table']
    for im in[469,540]:
        f=EncodedFinite(table,686,1,p,im);trace=[sum(f.table[a][j][j]for j in range(4))%p for a in range(4)];g=[[sum(f.table[a][b][k]*trace[k]for k in range(4))%p for b in range(4)]for a in range(4)];disc=int(nmod_mat(g,p).det());assert disc;discs.append({'i':im,'trace_matrix':g,'determinant':disc})
    one=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');two=archive('certificates/first_I_simple_xy_one_generic_exhaustion.json.gz')['fresh_full_original_necessary_source_and_restricted_dual_quotient'];d,*_=selected_minor(p,6,1,one);e,f=conditional_minors(p,6,1,two);assert d and e and f
    n,t,S,F,W=sp.symbols('n t S F W');values=[n,t,S,F,W];data=frame();ev=lambda lit:sp.expand(sum(sp.Rational(c)*sp.prod(z**e for z,e in zip(values,m))for m,c in lit));top=[ev(q)for q in data['top_coordinate_numerators']];den=ev(data['common_denominator']);x,y=sp.symbols('x y');j=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');Jtop=[sp.cancel(sum(sp.sympify(c).subs({x:n,y:n})*a for c,a in zip(row,top))/den)for row in j['reflection_T']];sub={S:S+t*F,F:-F,W:4*(n-2)*S+2*(n-2)*t*F-W};expected=[sp.cancel(q.subs(sub,simultaneous=True)/den)for q in top];assert all(not sp.cancel(a-b)for a,b in zip(Jtop,expected));T=t*t;fixed_value=sp.expand((t*t*S*S+t**3*S+(3*t*t-8)).subs(S,-t/2));assert not sp.expand(fixed_value+(T-4)*(T-8)/4)
    pins=[OLD,H1,'code/first_I_diagonal_h1_Aline_zero_remaining_seed_probe.py','code/first_I_finite_module_norm_witnesses.py','code/first_I_diagonal_original_finite_source.py','code/first_I_diagonal_h1_polynomial_plane.py','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json','certificates/first_I_diagonal_closed_reflection_and_iso_group.json.gz'];out={'status':'NONEMPTY_ALINE_ZERO_ALL_CLOSED_ORIGINAL_AS_CLASSIFICATION_OPEN_AND_COMPLETE_RATIONAL_FIBER','curve_open':'n=7-t^2,t(T-4)(T-8)!=0,intersect U109 and pi(V111_remaining).','nonempty_rational_point':{'n':6,'t':1,'T':1},'proper_marker_place':{'p':1009,'h':686,'h_minpoly':[1,-5,1]},'fresh_original1132_471_330minors':[d,e,f],'both_Gaussian_all_seven_norm_operators':norms,'remaining_quartic_etale_trace_forms':discs,'fresh_all12_symbolic_h1_reflection_coordinates':list(map(str,Jtop)),'h1_marker_reflection_formula':['Sprime=S+tF','Fprime=-F','Wprime=4(n-2)S+2(n-2)tF-W'],'all_Aline_h1_J_orbits':'J swaps the two infinity points and separately the two finite points throughout t(T-4)(T-8)!=0.','h1_same_fiber_iso_Aut_for_nonzero_n':'Exactly two isomorphism classes per sign among the four h1 points;each Aut=Gm,no nontrivial unipotents.','all_closed_on_curve_open':'Original Punit zero-commutator candidates equal constructed flat12 geometric points,and all are KoszulAS4;full12-matrix ordinary-iso/fullAut criterion from111 applies.','complete_rational_fiber':'At n6,t1 all12 points distinct,6classes per scalar sign,allAutGm,no nontrivial unipotents.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The complement of this explicit curve open is finite but not all resolved.','No expanded alpha/beta or source minors claimed.','At n0 the full finite12-matrix Aut criterion is retained;Gm simplification asserted only for n!=0.','Other coefficients,forms,and fullAS4remainOPEN.']};signal.alarm(0);print('PASS boundary curve classification open and complete n6,t1 fiber','minors',d,e,f,'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'Aline zero classification open replay mismatch'
