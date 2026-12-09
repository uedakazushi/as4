from pathlib import Path
import json,itertools,time,sys,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat,fmpq_mat
st=time.monotonic();path=sys.argv[1];prefix=sys.argv[2];s=json.load(open(path));ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12)));Z=ctx.gens();Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];P=fmpq_mpoly(s['P'],ctx);source=[q*z for q in Q for z in Z];mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),3)})
def vec(p):
 d=p.to_dict();assert all(c.denominator==1 for c in d.values());return[int(d.get(e,0))for e in mons]
V=list(map(vec,source+[P]));prime=1000000007;R,rank=nmod_mat([[V[j][i]%prime for j in range(180)]for i in range(len(mons))],prime).rref();ids=[next(j for j in range(180)if R[i,j])for i in range(rank)];aug=nmod_mat([[V[j][i]%prime for j in range(181)]for i in range(len(mons))],prime).rank();out={'status':'FINITE_CUBIC_P_MEMBERSHIP_NOT_FOUND'if aug>rank else'FINITE_CUBIC_P_MEMBERSHIP_SELECTOR_ONLY','k':s['k'],'tau':s['tau'],'source_rank':rank,'augmented_rank':aug,'cubic_rows':len(mons)}
if aug==rank:
 RR,rr=nmod_mat([[c%prime for c in V[j]]for j in ids],prime).rref();assert rr==rank;rows=[next(j for j in range(len(mons))if RR[i,j])for i in range(rank)];A=fmpq_mat([[V[j][i]for j in ids]for i in rows]);B=fmpq_mat([[V[180][i]]for i in rows]);sol=A.solve(B);D=math.lcm(*(int(sol[i,0].denominator)for i in range(rank)));N=[int(D*sol[i,0])for i in range(rank)]
 for i in range(len(mons)):assert D*V[180][i]==sum(c*V[j][i]for c,j in zip(N,ids)),('CUBIC_P_ALLROWS_FAILED',i)
 out.update(status='PASS_FIXED_FIBRE_P_IN_ORIGINAL_Q_IDEAL_ALL364_INTEGER_ROWS_EMPTY_PUNIT_CHART',selected_source_indices=ids,positive_integer_denominator=str(D),integer_numerators=list(map(str,N)),all_rows_checked=len(mons))
out['seconds']=time.monotonic()-st;Path(prefix+'.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
