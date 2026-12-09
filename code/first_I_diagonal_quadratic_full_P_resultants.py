"""Full factorized projective Pfaffian resultant on the remaining diagonal cover."""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_quadratic_P_canceled_Macaulay import compute as quadratic_resultant


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=quadratic_resultant();signal.alarm(max(1,int(600-(time.monotonic()-start))));G=fmpq_mpoly_ctx.get(('h','t','S','F','U'));h,t,S,F,U=G.gens();B=fmpq_mpoly_ctx.get(('h','t'));bh,bt=B.gens();z=G.constant(0);zero=B.constant(0);decode=lambda p:G.from_dict({tuple(m):fmpq(c)for m,c in p});L=decode(r['linear_factor']);A=-2*h*h;other=(h-1)**2*(h+1)*S+h*h*t*F;assert L==other+A*U;old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');qs=[]
    for literal in old['source_conics_after_exact_content_divisions']:
        p=z
        for mon,coefficients in literal:
            for(a,b),co in coefficients:p+=fmpq(co)*h**a*t**b*S**mon[0]*F**mon[1]*U**mon[2]
        out=z
        for m,c in p.to_dict().items():out+=c*h**int(m[0])*t**int(m[1])*S**int(m[2])*F**int(m[3])*(-other)**int(m[4])*A**(2-int(m[4]))
        qs.append([B.from_dict({tuple(map(int,m[:2])):c for m,c in out.to_dict().items()if m[2]==2-j and m[3]==j})for j in range(3)])
    a,b,c=qs[0];d,e,f=qs[1];M=[[a,b,c,zero],[zero,a,b,c],[d,e,f,zero],[zero,d,e,f]];det=zero
    for pm in itertools.permutations(range(4)):
        value=B.constant(1)
        for i,j in enumerate(pm):value*=M[i][j]
        det+=(-1 if sum(pm[i]>pm[j]for i in range(4)for j in range(i+1,4))%2 else 1)*value
    coefficient=-2*bh*bh;result=det//coefficient**4;assert result*coefficient**4==det;print('QUADRATIC_BRANCH_LINEAR_PFACTOR_RESULTANT',str(result.factor()),flush=True);enc=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())];report={'status':'EXACT_FULL_DIAGONAL_QUADRATIC_P_FACTOR_PROJECTIVE_RESULTANTS','quadratic_Macaulay_resultant':r,'linear_factor_cleared_binary_quadrics':[[enc(v)for v in q]for q in qs],'linear_factor_cleared_Sylvester_determinant':enc(det),'linear_factor_projective_resultant':enc(result)};print('DONE_FULL_QUADRATIC_P_RESULTANTS',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=compute();(ROOT/'work/first_I_diagonal_quadratic_full_P_resultants.json').write_text(json.dumps(r,indent=2)+'\n')
