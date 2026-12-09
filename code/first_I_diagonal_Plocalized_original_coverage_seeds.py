"""Fresh source minor seeds on the old L/M/G/H Pfaffian divisor.

Only nonemptiness/strictness of the indexed source open is tested here;
allclosed coverage needs the separate written torsionfree localization
lemma. Original1132/471/330 minors,120s stages/600s/2GiB.
"""
import json,signal,time,resource,gc
import sympy as sp
from flint import fmpq
from first_I_diagonal_original_finite_source import selected_minor,conditional_minors
from first_I_reflected_regular_points import ROOT,archive


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));p=1009;old=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');nine=archive('certificates/first_I_simple_xy_one_generic_exhaustion.json.gz')['fresh_full_original_necessary_source_and_restricted_dual_quotient'];q=int(sp.sqrt_mod(2,p,all_roots=True)[0]);points=[('L','8','3',8,3),('M','4','3',4,3),('H','-17/5','14/5',-17*pow(5,-1,p)%p,14*pow(5,-1,p)%p),('G','5/4','sqrt(2)/2',5*pow(4,-1,p)%p,q*pow(2,-1,p)%p)];out=[]
    for name,ns,ts,n,t in points:
        signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));nn=sp.sympify(ns);tt=sp.sympify(ts);T=tt*tt;polys={'L':nn+1-T,'M':(nn-1)**2-T,'G':-T*T+(2*nn*nn-6*nn+8)*T-9*nn*nn+30*nn-25,'H':T*T+(nn*nn-3*nn-8)*T+(nn-5)**2*(nn+1)};assert sp.simplify(polys[name])==0 and sp.simplify(tt*(nn+1)*(nn-3)*(T-4))!=0;delta,*unused=selected_minor(p,n,t,old);del unused;signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));d471,b330=conditional_minors(p,n,t,nine);rec={'old_P_divisor_component':name,'characteristic_zero_point':{'n':ns,'t':ts},'p':p,'n_residue':n,'t_residue':t,'fresh_original1132minor':delta,'fresh_original471minor':d471,'fresh_original_boundary330minor':b330,'all_three_nonzero':bool(delta and d471 and b330),'old_D_zero_exact':True}
        if name=='G':rec['proper_number_field_place']={'field':'QQ[q]/(q2-2)','q_modp':q,'denominator2_unit':True,'q2_equals2_modp':q*q%p==2}
        out.append(rec);print('FRESH_OLD_DIVISOR_SOURCE_OPEN_SEED',rec,'seconds',time.monotonic()-start,flush=True);gc.collect()
    report={'status':'FRESH_ORIGINAL_INDEXED_SOURCE_MINOR_SEEDS_ON_OLD_PFAFFIAN_DIVISOR_NO_ALL_CLOSED_CLAIM','seeds':out,'source_open_meets_old_D_zero':any(r['all_three_nonzero']for r in out),'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_Plocalized_original_coverage_seeds.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);return report


if __name__=='__main__':run()
