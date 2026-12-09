"""Entire Q-curve h1 AS proof,reflection-patched positive norm atlases.

600s/2GiB,120s stages;field100/40000bits/1m products unchanged;
raw scalar norms1600/250000bit/100000terms,QQ-norm3200.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly,nmod_mat
from first_I_diagonal_h1_Q_zero_scalar_norm_discovery import run as chart
from first_I_diagonal_h1_Aline_zero_remaining_seed_probe import EncodedFinite,check_at
from first_I_diagonal_original_finite_source import selected_minor,conditional_minors
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_h1_Q_curve_all_closed_AS.json.gz'
OLD='certificates/first_I_diagonal_indexed_closed_AS_classification.json.gz'


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);u=sp.Symbol('u');t=4*u/(1+u*u);n=3+8*u*(1-u*u)/(1+u*u)**2;T=t*t;A=n+T-7;d1=(T-4)*(n*n-6*n+4*T-7);k=8*(u*u-1)**3/(1+u*u)**3;delta=u**4-8*u**3+2*u*u+8*u+1;ap=-(T-4)*(n*n*T-3*n*n-8*n*T+26*n+T*T+7*T-35)/A**2;b=t*(n-3)*(T-4)/A**2;theta_plus=2*(u*u-1)*(u*u-2*u-1)/((1+u*u)*(u*u+2*u-1));theta_minus_square=4*(u*u-1)**2*delta/(1+u*u)**4;assert not sp.cancel((n-3)**2+T*(T-4));assert not sp.cancel(d1-k*k)and not sp.cancel(ap+b*k-theta_plus**2)and not sp.cancel(ap-b*k-theta_minus_square)
    items={}
    for mode,j in[('rational_plus',0),('rational_plus',1),('rational_minus',1),('quadratic',0),('quadratic',1)]:items[mode+str(j)]=chart(mode,j)
    x=fmpq_poly([0,1]);allowed=x*(x*x-1)*(x*x+1)*(x**4-2*x**3+2*x*x+2*x+1)*(x*x+2*x-1)*(x*x-2*x-1)*(x**4-8*x**3+2*x*x+8*x+1);records=[]
    for name,keys in[('two_rational_points_via_actual_J',['rational_plus0','rational_plus1','rational_minus1']),('two_quadratic_points',['quadratic0','quadratic1'])]:
        ds=[fmpq_poly([fmpq(c)for c in items[k]['D']])for k in keys];g=ds[0];co=[fmpq_poly([1])]
        for d in ds[1:]:gg,v,w=g.xgcd(d);co=[v*c for c in co]+[w];g=gg
        lc=g.leading_coefficient();g/=lc;co=[c/lc for c in co];assert g==allowed and sum((c*d for c,d in zip(co,ds)),fmpq_poly([]))==g;records.append({'cover':name,'chart_keys':keys,'Ddegrees':[d.degree()for d in ds],'positive_Bezout_coefficients':[list(map(str,c.coeffs()))for c in co],'gcd':list(map(str,g.coeffs()))})
    old=archive(OLD);p=1009;nr=387*pow(289,-1,p)%p;tr=16*pow(17,-1,p)%p;assert(nr,tr)==(340,179);norms=check_at(old,tr,689,p);discs=[];table=old['coefficient_atlas']['coefficient_algebra']['multiplication_table']
    for im in[469,540]:
        f=EncodedFinite(table,689,tr,p,im);trace=[sum(f.table[a][j][j]for j in range(4))%p for a in range(4)];gram=[[sum(f.table[a][b][k]*trace[k]for k in range(4))%p for b in range(4)]for a in range(4)];disc=int(nmod_mat(gram,p).det());assert disc;discs.append({'i':im,'trace_matrix':gram,'determinant':disc})
    one=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');two=archive('certificates/first_I_simple_xy_one_generic_exhaustion.json.gz')['fresh_full_original_necessary_source_and_restricted_dual_quotient'];d,*_=selected_minor(p,nr,tr,one);e,f=conditional_minors(p,nr,tr,two);assert d and e and f
    pins=['code/first_I_diagonal_h1_Q_zero_tensors.py','code/first_I_diagonal_h1_Q_zero_chart_Koszul_witnesses.py','code/first_I_diagonal_h1_Q_zero_scalar_norm_discovery.py','code/first_I_diagonal_h1_Aline_zero_remaining_seed_probe.py','code/first_I_diagonal_original_finite_source.py','certificates/first_I_diagonal_h1_Aline_zero_all_closed_AS.json.gz','certificates/first_I_diagonal_h1_two_explicit_exception_curves.json.gz','certificates/first_I_diagonal_Aline_zero_classification_open.json.gz',OLD];out={'status':'ENTIRE_Q_CURVE_H1_ALL_CLOSED_AS_AND_GLOBAL_H1_REMAINING_SUPPORT_ONLY_R','domain':'Q=(n-3)^2+T(T-4)=0,t(n+1)(n-3)(T-4)L*G!=0,T=t^2;simultaneous all4 Punit coefficient domain','parameterization':{'n':str(n),'t':str(t),'kappa_positive':str(k),'theta_rational':str(theta_plus),'quadratic_rho_square':str(delta),'quadratic_theta_square':str(theta_minus_square)},'all_five_exact_chart_norm_data':items,'positive_Bezout_covers':records,'Aline_zero_intersection':'u^2+2u-1=0 gives n5,T2;all4 points already AS by112.','all_closed_h1_conclusion':'Four DISTINCT geometric h1 points at every stated closed coefficient are KoszulAS4 on both scalar Nakayama signs.','reflection_patch':'Actual J fixes kappa and flips theta,so either rational-sign chart proves both rational points.','positive_combination_rank_witnesses':'A unit linear combination of actual maximal minors proves the required rank,with every coefficient and source index retained.','global_h1_sufficiency':'On t(n+1)(n-3)(T-4)L*G!=0,if R!=0 all h1 geometric points are KoszulAS4;Q0 itself is now entirely solved.','expanded_original_classification_open':'U109 intersect pi(V111remaining) intersect D(R),all closed original Punit candidates equal constructed flat12 geometric points and allAS;full finite12 iso/Aut test.','complete_new_rational_fiber':{'u':4,'n':'387/289','t':'16/17','proper_place':{'p':p,'h':689,'n':nr,'t':tr},'all_remaining_seven_norm_operators':norms,'remaining_quartic_trace_discriminants':discs,'fresh_original1132_471_330minors':[d,e,f],'conclusion':'12 DISTINCT original points,6 classes per sign,allAutGm,no nonidentity unipotents.'},'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Only R remains unresolved WITHIN the simultaneous all4-Punit h1 coefficient domain.','Individual Punit points on L/G0,other marked roots/source opens,other forms and fullAS4remainOPEN.']};signal.alarm(0);print('PASS entire Q curve closed h1 AS and global remaining support R;new full12 fiber','minors',d,e,f,'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'Q curve all closed AS replay mismatch'
