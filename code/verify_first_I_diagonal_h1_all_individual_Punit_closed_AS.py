"""Pointwise Punit h1 AS completion,including both L/G boundary divisors.

Fresh original Pf branches,balanced G0 source parity,4 exact source-norm
charts,positive Bezout,and a number-field Q-chart bridge.All caps retained.
600s/2GiB,120s stages;no NONAS claim from Pzero/minor-zero observations.
"""
import argparse,hashlib,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_diagonal_h1_L_zero_tensors import construct as L_tensor
from first_I_diagonal_h1_G_zero_balanced_tensors import construct as G_tensor
from first_I_diagonal_h1_Q_zero_tensors import construct as Q_tensor
from first_I_diagonal_h1_L_zero_raw_norms import run as L_chart
from first_I_diagonal_h1_G_zero_balanced_raw_norms import run as G_chart
from first_I_diagonal_original_finite_source import selected_minor,conditional_minors
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_h1_all_individual_Punit_closed_AS.json.gz'


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);branches=[]
    for mode in['kappa_plus','kappa_minus']:
        B,F,E,t,tt,n,xi,rho,v,C,W,R,P,src=L_tensor(mode)
        if mode=='kappa_plus':assert not P
        else:assert P==-tt**4*(tt*tt-4)**3*rho/4
        branches.append(src)
    for mode in['Pzero','Punit']:
        B,F,E,r,one,n,eta,rho,v,C,W,R,P,src=G_tensor(mode);rb=one*B(B.native.parameters[0]);D=rb*rb-6*rb+1
        if mode=='Pzero':assert not P
        else:assert P==-(rb-3)**3*(rb-1)**4*D**3*rho/(16*rb**3*(rb+1)**3)
        branches.append(src)
    charts={'L0':L_chart('kappa_minus',0),'L1':L_chart('kappa_minus',1),'G0':G_chart('Punit',0),'G1':G_chart('Punit',1)};x=fmpq_poly([0,1]);qextra=x*x-4*x+1;records=[]
    for name,keys in[('L',['L0','L1']),('G',['G0','G1'])]:
        ds=[fmpq_poly([fmpq(c)for c in charts[k]['D']])for k in keys];g,v,w=ds[0].xgcd(ds[1]);lc=g.leading_coefficient();g,v,w=[p/lc for p in[g,v,w]];allowed=fmpq_poly([fmpq(c)for c in charts[keys[0]]['allowed_model_domain']]);allowed=allowed//allowed.gcd(allowed.derivative());allowed/=allowed.leading_coefficient();assert g==allowed*(qextra if name=='G'else 1)and v*ds[0]+w*ds[1]==g;records.append({'divisor':name,'chart_keys':keys,'Ddegrees':[d.degree()for d in ds],'gcd':list(map(str,g.coeffs())),'positive_Bezout_coefficients':[list(map(str,p.coeffs()))for p in[v,w]]})
    f=x**4-8*x**3+2*x*x+8*x+1;assert len(f.factor()[1])==1;bridge=[]
    def unit(poly,label):
        poly=poly%f;d,v,w=poly.xgcd(f);assert d.degree()==0 and d[0],label;iv=v/d[0]%f;assert(poly*iv)%f==1;return{'label':label,'value':list(map(str,poly.coeffs())),'inverse_mod_f4':list(map(str,iv.coeffs()))}
    old=archive('certificates/first_I_diagonal_h1_Q_curve_all_closed_AS.json.gz');q=old['all_five_exact_chart_norm_data']['rational_plus0']
    for rec in q['units']:
        for key in['Gaussian_QQ_norm_numerator','Gaussian_norm_denominator']:bridge.append(unit(fmpq_poly([fmpq(c)for c in rec['norm'][key]]),rec['label']+':'+key))
    for j,lit in enumerate(q['all_regular_scalar_denominators']):bridge.append(unit(fmpq_poly([fmpq(c)for c in lit]),'final_pole'+str(j)))
    B,F,E,u,tt,n,xi,rho,v,C,W,R,P,src=Q_tensor('rational_plus');assert not P.a.b and not P.b;pp=P.a.a
    def polynomial(p):
        dd=p.to_dict();return fmpq_poly([dd.get((j,),0)for j in range(max((int(m[0])for m in dd),default=-1)+1)])
    bridge.append(unit(polynomial(pp.real)**2+polynomial(pp.imag)**2,'actual_Q_rational_point_P_Gaussian_numerator'));bridge.append(unit(polynomial(pp.den),'actual_Q_rational_point_P_denominator'))
    uu=sp.Symbol('u');nq=3+8*uu*(1-uu*uu)/(1+uu*uu)**2;tq=4*uu/(1+uu*uu);fq=uu**4-8*uu**3+2*uu*uu+8*uu+1
    for expr in[nq-2,tq**4-4*tq*tq+1]:assert not sp.rem(sp.fraction(sp.cancel(expr))[0],fq,uu)
    one=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');two=archive('certificates/first_I_simple_xy_one_generic_exhaustion.json.gz')['fresh_full_original_necessary_source_and_restricted_dual_quotient'];d,*_=selected_minor(1009,8,3,one);e,b=conditional_minors(1009,8,3,two);assert[d,e,b]==[0,0,0]
    pins=['code/first_I_diagonal_h1_L_zero_tensors.py','code/first_I_diagonal_h1_L_zero_chart_Koszul_witnesses.py','code/first_I_diagonal_h1_L_zero_raw_norms.py','code/first_I_diagonal_h1_G_zero_balanced_tensors.py','code/first_I_diagonal_h1_G_zero_balanced_witnesses.py','code/first_I_diagonal_h1_G_zero_balanced_raw_norms.py','code/first_I_diagonal_h1_Q_zero_tensors.py','code/first_I_diagonal_original_finite_source.py','certificates/first_I_diagonal_h1_all_simultaneous_Punit_closed_AS.json.gz','certificates/first_I_diagonal_h1_Q_curve_all_closed_AS.json.gz','certificates/first_I_diagonal_indexed_closed_coverage_open.json.gz','certificates/first_I_diagonal_generic_original_exhaustion.json.gz'];out={'status':'ALL_CLOSED_CONSTRUCTED_H1_INDIVIDUAL_PUNIT_POINTS_KOSZUL_AS4_COMPLETE','base_domain':'t(n+1)(n-3)(T-4)!=0,T=t^2;P(w)!=0 is individual,not simultaneous all4','L_divisor':'n=T-1,kappa_plus hasP0;kappa_minus hasP=-t4(T-4)^3rho/4,rho2=-(T-4)(T-2)/2.Exactly2Punit points iff T!=2;otherwise0.','G_divisor':'n=(r2+1)/(2r),T=(r-3)^2/2,r=(T-4)/(n-3).Zero-theta branchP0;other2points havePbalanced=-(r-3)^3(r-1)^4D^3rho/[16r3(r+1)^3],rho2=-(3r-1)(r-3)D,D=r2-6r+1.Exactly2Punit points forr(r+1)(r-3)D(r-1)(3r-1)!=0;otherwise noPunit points within base.','all_four_fresh_original_P_branch_reports':branches,'four_exact_source_norm_charts':charts,'positive_Bezout_covers':records,'G_extra_quadratic_bridge':{'r_minpoly':list(map(str,qextra.coeffs())),'equivalent_original_coefficients':'n2,t^4-4t^2+1=0','Q_parameter_minpoly':list(map(str,f.coeffs())),'retained_actual_Q_rational_point_chart':'rational_plus0,applied via actual final norm and pole units,not via the narrower simultaneous-Punit Q theorem','all_exact_number_field_unit_inverses':bridge,'actual_Q_point_Punit_verified':True,'other_Punit_point':'actual J reflection'},'all_closed_h1_result':'Every individual Punit geometric point of the full h1 cover is KoszulAS4,on both Nakayama signs,H=(1-z)^-4;Pzero points are not declared NONAS.','P_localized_kernel_coverage_lemma':'On the raw source-minor open V=t(n+1)(n-3)(T-4)delta1132delta471beta330!=0,Aflat24 andclosedC=K12flat12.Generically A=CxD12 withD supportedP0,soP^12 ker(A->C)=0 by torsionfreeness;henceA[P^-1]=C[P^-1],stableunderallbasechange.No CRT disjointness or D109 factor needed.','raw_coverage_scope':'This conditional open formula does not assert that the chosen minor open actually meets every mainPdivisor.','fresh_original_fixed_minors_at_L0_n8_t3':[d,e,b],'fixed_minor_zero_is_not_NONAS_or_original_exhaustion':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['Only the constructed h1 individual-Punit branch is completed.','Pzero AS recognition,other marked roots,original source-minor complement,other forms and fullAS4remainOPEN.','No original exhaustive classification at n8,t3 is inferred from the two constructed AS points.']};signal.alarm(0);print('PASS all individual h1 Punit closed AS including L/G boundaries;conditional localized coverage lemma','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();out=compute()
    if args.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'individual h1 Punit all closed AS mismatch'
