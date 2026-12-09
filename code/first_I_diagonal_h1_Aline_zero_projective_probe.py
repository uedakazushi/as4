"""New boundary n+t^2-7=0: exact homogeneous conics and chart components.

120s/2GiB,degree100/100000terms/40000bits;no AS assertion.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz');B=fmpq_mpoly_ctx.get(('t','S','F','W'));t,S,F,W=B.gens();n=7-t*t;zero=B.constant(0);qs=[]
    def bound(p):
        dd=p.to_dict();assert len(dd)<=100000 and all(max(m)<=100 for m in dd);assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in dd.values());return p
    enc=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())]
    for literal in old['source_conics']:
        q=zero
        for m,co in literal:
            coefficient=sum((fmpq(c)*n**a*t**b for(a,b),c in co),zero);q+=coefficient*S**m[0]*F**m[1]*W**m[2]
        qs.append(bound(q))
    inf=[q.compose(t,S,zero,W)for q in qs];print('EXACT_ALINE_CONICS',[str(q.factor())for q in qs],flush=True);print('F_ZERO',[str(q.factor())for q in inf],flush=True)
    assert not inf[1];combo=qs[1];linear=combo//F;assert linear*F==combo;print('FINITE_LINEAR_WITH_CONTENT',str(linear.factor()),flush=True);T=t*t;L=n+1-T;G=-T*T+(2*n*n-6*n+8)*T-9*n*n+30*n-25;M=(n-1)**2-T;H=T*T+(n*n-3*n-8)*T+n**3-9*n*n+15*n+25;assert L==-2*(T-4)and G==2*(T-4)**2*(T-8)and M==(T-9)*(T-4)and H==2*(T-4)**2;D=(T-4)*L*M*G*H;assert D==-8*(T-4)**7*(T-8)*(T-9)
    r={'status':'EXACT_ALINE_ZERO_PROJECTIVE_CONIC_STRUCTURE_DISCOVERY_NO_AS_CLAIM','n':'7-t^2','original_conics':[enc(q)for q in qs],'Fzero_conics':[enc(q)for q in inf],'Fzero_factors':[str(q.factor())for q in inf],'full_conic_combination':enc(combo),'finite_linear_with_parameter_contents':enc(linear),'finite_linear_factorization':str(linear.factor()),'h1_main_P_all4_unit_on_entire_domain':'(T-4)*L*G!=0 iff T!=4,8;n!=-1,3','full12_Punit_divisor_on_curve':'-8*(T-4)^7*(T-8)*(T-9)','exact_divisor_pullbacks_verified':True};(ROOT/'work/first_I_diagonal_h1_Aline_zero_projective_probe_report.json').write_text(json.dumps(r,indent=2)+'\n');print('DONE',time.monotonic()-start,flush=True);return r


if __name__=='__main__':compute()
