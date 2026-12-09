"""Remaining diagonal branch: exact conic-pencil cubic;bounded discovery."""
import itertools,json,signal,resource,time
from flint import fmpq_mpoly_ctx,fmpq
from first_I_reflected_regular_points import ROOT,archive


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));parent=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');B=fmpq_mpoly_ctx.get(('h','t','r'));h,t,r=B.gens();zero=B.constant(0);encode=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())];mats=[]
    for q in parent['source_conics_after_exact_content_divisions']:
        A=[[zero]*3 for j in range(3)]
        for m,co in q:
            p=B.from_dict({tuple(e)+(0,):fmpq(c)for e,c in co});ix=[i for i in range(3)for _ in range(m[i])];a,b=ix;A[a][b]=p if a==b else p/2;A[b][a]=A[a][b]
        mats.append(A)
    M=[[mats[0][i][j]+r*mats[1][i][j]for j in range(3)]for i in range(3)];det=zero
    for pm in itertools.permutations(range(3)):
        term=B.constant(1)
        for i,j in enumerate(pm):term*=M[i][j]
        det+=(-1 if sum(pm[i]>pm[j]for i in range(3)for j in range(i+1,3))%2 else 1)*term
    assert all(max(m)<=100 for m in det.to_dict());factors=det.factor();report={'status':'EXACT_REMAINING_DIAGONAL_CONIC_PENCIL_DISCOVERY_ONLY','determinant':encode(det),'factors':[[encode(q),e]for q,e in factors[1]],'factor_string':str(factors)};(ROOT/'work/first_I_diagonal_quadratic_pencil_probe.json').write_text(json.dumps(report,indent=2)+'\n');print('PENCIL_FACTORS',str(factors),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':compute()
