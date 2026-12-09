"""Entire ramification-curve h1 AS proof,positive Bezout and full seed.

600s/2GiB,120s stages,coordinate100/40000bit/1m products;
final scalar elimination1600/250000bit retained,never field coordinates.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_diagonal_h1_D1_zero_chart_norm_discovery import run as chart
from first_I_diagonal_h1_Aline_zero_remaining_seed_probe import EncodedFinite,check_at
from first_I_diagonal_original_finite_source import selected_minor,conditional_minors
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_h1_D1_zero_all_closed_AS.json.gz'
OLD='certificates/first_I_diagonal_indexed_closed_AS_classification.json.gz'


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));n,T,u=sp.symbols('n T u');tc=(-n*n+6*n+7)/4;A=n+T-7;a=-(T-4)*(n*n*T-3*n*n-8*n*T+26*n+T*T+7*T-35)/A**2;ac=-(n-3)**2*(3*n-5)/(4*(n-7));assert not sp.cancel(a.subs(T,tc)-ac);assert not sp.expand(A.subs(T,tc)+(n-3)*(n-7)/4);G=-T*T+(2*n*n-6*n+8)*T-9*n*n+30*n-25;assert not sp.expand(G.subs(T,tc)+(n-3)**2*(3*n-5)**2/16);nu=(7-u*u)/(1+u*u);tu=4*u/(1+u*u);assert not sp.cancel((nu-3)**2+4*tu*tu-16);assert not sp.cancel(2*tu/(nu+1)-u);theta2=4*(1-u*u)**2*(2-u*u)/(u*u*(1+u*u)**2);assert not sp.cancel(ac.subs(n,nu)-theta2)
    rr=[chart('ramified',j)for j in[0,1]];ds=[fmpq_poly([fmpq(c)for c in r['D']])for r in rr];g,v,w=ds[0].xgcd(ds[1]);lc=g.leading_coefficient();g,v,w=[q/lc for q in[g,v,w]];x=fmpq_poly([0,1]);allowed=x*(x*x-1)*(x*x+1)*(x*x-2);assert g==allowed and v*ds[0]+w*ds[1]==g
    old=archive(OLD);p=1009;nr=3*pow(5,-1,p)%p;tr=8*pow(5,-1,p)%p;assert(5*49**2+2*49+5)%p==0;norms=check_at(old,tr,49,p);discs=[];table=old['coefficient_atlas']['coefficient_algebra']['multiplication_table']
    for im in[469,540]:
        f=EncodedFinite(table,49,tr,p,im);trace=[sum(f.table[a][j][j]for j in range(4))%p for a in range(4)];gram=[[sum(f.table[a][b][k]*trace[k]for k in range(4))%p for b in range(4)]for a in range(4)];disc=int(nmod_mat(gram,p).det());assert disc;discs.append({'i':im,'trace_Gram_matrix':gram,'determinant':disc})
    one=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');two=archive('certificates/first_I_simple_xy_one_generic_exhaustion.json.gz')['fresh_full_original_necessary_source_and_restricted_dual_quotient'];d,*_=selected_minor(p,nr,tr,one);e,f=conditional_minors(p,nr,tr,two);assert d and e and f
    pins=['code/first_I_diagonal_h1_D1_zero_tensors.py','code/first_I_diagonal_h1_D1_zero_chart_Koszul_witnesses.py','code/first_I_diagonal_h1_D1_zero_chart_norm_discovery.py','code/first_I_diagonal_h1_Aline_zero_remaining_seed_probe.py','code/first_I_primitive_tower_rows.py','code/first_I_diagonal_original_finite_source.py',OLD,'certificates/first_I_diagonal_h1_indexed_closed_Koszul_open.json.gz','certificates/first_I_diagonal_Aline_zero_classification_open.json.gz'];out={'status':'ENTIRE_D1_ZERO_PUNIT_H1_RAMIFIED_POINTS_KOSZUL_AS4_AND_NONEMPTY_ORIGINAL_CLASSIFICATION_OPEN','domain':'n^2-6n+4t^2-7=0,t*(n+1)*(n-3)*(3n-5)!=0','rational_parameterization':{'n':str(nu),'t':str(tu),'u_inverse':'2t/(n+1)','allowed_u':'u(u^2-1)(u^2+1)(u^2-2)!=0'},'h1_flat_length_and_geometric_points':{'length':4,'distinct_points':2,'local_length_each':2,'nilradical':'(kappa),kappa^2=0,theta^2=a+b*kappa,a unit','a_on_curve':str(ac),'theta2_parameterized':str(theta2)},'both_chart_all_original_Koszul_identities_and_scalar_norms':rr,'positive_Bezout':{'Ddegrees':[q.degree()for q in ds],'g':list(map(str,g.coeffs())),'v':list(map(str,v.coeffs())),'w':list(map(str,w.coeffs())),'identity':'v*D0+w*D1=u(u^2-1)(u^2+1)(u^2-2)'},'all_closed_h1_AS_sufficiency':'Both geometric h1 points at every stated closed coefficient are KoszulAS4,on both Nakayama signs.','full_h1_isomorphisms':'J sends theta->-theta and swaps the two points.For n!=0 exactly1 class per sign,allAutGm;for n0 retain the finite12-matrix criterion.No nontrivial unipotents.','original_classification_curve_open':'Intersect the stated ramification curve domain with U109 and pi(V111_remaining);all closed original Punit zero-commutator candidates equal constructed flat12 geometric points and all are KoszulAS4.','complete_rational_seed':{'n':'3/5','t':'8/5','u':2,'proper_place':{'p':p,'h':49,'h_minpoly':[5,2,5]},'both_Gaussian_remaining_norms':norms,'remaining_quartic_trace_discriminants':discs,'fresh_original1132_471_330minors':[d,e,f],'conclusion':'Exactly10 DISTINCT original candidates,5 classes per scalar sign,allAutGm,no nonidentity unipotents.The h1 flat length4 consists of2 double points.'},'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Not12 distinct points on the ramification curve.','The finite complement of the original classification curve open is unresolved.','Pzero values n5/3 and all other source/norm complements,other forms and fullAS4remainOPEN.']};signal.alarm(0);print('PASS entire ramification h1 curve and complete10-point rational fiber','minors',d,e,f,'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'ramification closed AS proof replay mismatch'
