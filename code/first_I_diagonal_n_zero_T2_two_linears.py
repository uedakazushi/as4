"""Positive original PL0,PL2 identities over QQ[s]/(s^2-2),n0.

600s whole,120s/block,2GiB;C3 blocks<=455 rows,norm squares<=2m cells.
Every original1365 field coefficient is multiplied back.No L1 necessity
is asserted;the two extra points prove it false for the necessary scheme.
"""
import json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,nmod_mat
from first_I_diagonal_n_zero_T2_coefficient_source import construct
from first_I_diagonal_L0_exact_original_linears import pivots
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=construct(False);dd=[r['coeffs'](q)for q in r['raw']];targets=[r['coeffs'](q)for q in r['targets']];mons=r['monomials'](4);where={m:j for j,m in enumerate(mons)};weights=r['weights_mod3'];g=fmpq_poly([-2,0,1]);zero=fmpq_poly([]);p=103;s0=38
    def mod(q):return sum(int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(s0,j,p)for j,c in enumerate(q.coeffs()))%p
    sw=[]
    for q in dd:
        w={sum(a*b for a,b in zip(m,weights))%3 for m in q};assert len(w)<=1;sw.append(next(iter(w))if w else None)
    output=[]
    for j in[0,2]:
        signal.alarm(120);tw={sum(a*b for a,b in zip(m,weights))%3 for m in targets[j]};assert len(tw)==1;weight=next(iter(tw));mm=[m for m in mons if sum(a*b for a,b in zip(m,weights))%3==weight];cc=[i for i,w in enumerate(sw)if w==weight];MP=nmod_mat([[mod(dd[k][m])if m in dd[k]else 0 for k in cc]for m in mm],p);pc=pivots(MP);rr=pivots(nmod_mat([[MP[i,k]for i in range(len(mm))]for k in pc],p));cols=[cc[k]for k in pc];rank=len(cols);assert len(rr)==rank and(2*rank)**2<=2000000;A=fmpq_mat(2*rank,2*rank);B=fmpq_mat(2*rank,1)
        for a,i in enumerate(rr):
            for b,k in enumerate(cols):
                q=dd[k].get(mm[i],zero);A[2*a,2*b]=q[0];A[2*a,2*b+1]=2*q[1];A[2*a+1,2*b]=q[1];A[2*a+1,2*b+1]=q[0]
            q=targets[j].get(mm[i],zero);B[2*a,0]=q[0];B[2*a+1,0]=q[1]
        Y=A.solve(B,algorithm='dixon');assert A*Y==B;yy=[fmpq_poly([Y[2*a,0],Y[2*a+1,0]])for a in range(rank)];res={}
        for k,c in zip(cols,yy):
            if c:
                for m,q in dd[k].items():res[m]=(res.get(m,zero)+q*c)%g
        assert all(res.get(m,zero)==targets[j].get(m,zero)for m in set(res)|set(targets[j]));maxbits=max((max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())for q in yy for c in q.coeffs()),default=0);assert maxbits<=40000;output.append({'target_L_index':j,'weight_mod3':weight,'selected_original_source_columns':cols,'selected_original_monomial_rows':[where[mm[i]]for i in rr],'source_field_rank':rank,'norm_QQ_operator_order':2*rank,'positive_weights':[list(map(str,q.coeffs()))for q in yy],'all1365_original_field_coefficients_checked':True,'max_weight_coefficient_bits':maxbits});print('PASS_T2_ORIGINAL_TWO_L',j,'sourcefieldrank',rank,'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);out={'status':'EXACT_ORIGINAL_PL0_AND_PL2_MEMBERSHIP_AT_n0_T2','coefficient_ring':'QQ[s]/(s^2-2)','identities':output,'L1_not_imposed':True,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_n_zero_T2_two_linears.json').write_text(json.dumps(out,indent=2)+'\n');return out

if __name__=='__main__':run()
