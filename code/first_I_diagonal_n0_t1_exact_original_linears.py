"""Positive original rational PL identities at n0,t1;600s/2GiB.
Selection pivots are finite;acceptance uses ALL1365 QQ original rows.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_mat,nmod_mat
from first_I_diagonal_L0_exact_original_linears import rational_source,pivots
from first_I_reflected_regular_points import ROOT

def run():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,Q,raw,mons,P,targets=rational_source(0,1);dd=[q.to_dict()for q in raw];td=[q.to_dict()for q in targets];p=1009
    def mod(c):return int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p if c else 0
    M=nmod_mat([[mod(q.get(m,0))for q in dd]for m in mons],p);cols=pivots(M);rows=pivots(nmod_mat([[M[i,j]for i in range(M.nrows())]for j in cols],p));assert len(cols)==len(rows) and len(rows)<=1365;print('N0_T1_ORIGINAL_QQ_SOLVE',len(rows),'source_seconds',time.monotonic()-start,flush=True);A=fmpq_mat([[dd[j].get(mons[i],0)for j in cols]for i in rows]);T=fmpq_mat([[q.get(mons[i],0)for q in td]for i in rows]);Y=A.solve(T,algorithm='dixon');assert A*Y==T;print('N0_T1_ORIGINAL_QQ_DIXON_DONE',time.monotonic()-start,flush=True)
    AA=fmpq_mat([[dd[j].get(m,0)for j in cols]for m in mons]);TT=fmpq_mat([[q.get(m,0)for q in td]for m in mons]);assert AA*Y==TT,'selected rational solution fails original rows';changed=TT+fmpq_mat([[int(i==0 and j==0)for j in range(3)]for i in range(len(mons))]);assert AA*Y!=changed;out={'status':'EXACT_QQ_ALL_ORIGINAL_1365_ROWS_PL_MEMBERSHIP','n':0,'t':1,'coefficient_ring':'QQ','source_columns':cols,'pivot_rows':rows,'Y':[[str(Y[i,j])for j in range(3)]for i in range(Y.nrows())],'all_original_rows':1365,'actual_changed_original_target_coefficient_rejected':True,'source_count':1665,'selection_prime':1009,'seconds':time.monotonic()-start,'no_rank_upper_bound_or_AS_claim':True};(ROOT/'work/first_I_diagonal_n0_t1_exact_original_linears.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],flush=True);signal.alarm(0);return out

if __name__=='__main__':run()
