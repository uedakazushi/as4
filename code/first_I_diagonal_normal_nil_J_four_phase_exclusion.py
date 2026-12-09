"""Positive four-variable Q/Pf identities exclude the full nil branch.

The five linear equations used earlier came from Pf=P*linear, not threeL.
Scalar1600degree/250000bits/100000terms/1000000products,120s/600s/2GiB.
"""
import itertools,json,resource,signal,sys,time
from flint import nmod_mat,fmpz_poly
from first_I_diagonal_LM_normal_nil_positive_exclusion import Scalar,S,decode,encode
from first_I_reflected_regular_points import ROOT


def run(component='L'):
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));Scalar.products=0;Scalar.maxdegree=0;Scalar.maxbits=0;Scalar.poles=set();r=json.load(open(ROOT/f'work/first_I_diagonal_{component}_normal_nil_J_four_phase_source.json'));Q=[{tuple(m):decode(c)for m,c in q}for q in r['Q']];Pf=[{tuple(m):decode(c)for m,c in q}for q in r['SchurPf8']];P={tuple(m):decode(c)for m,c in r['main_P']};zero=S();one=S(1);mons=[tuple(w.count(j)for j in range(4))for w in itertools.combinations_with_replacement(range(4),2)];p=1009
    def sample(c):
        a=int(c.x.num(3))%p;b=int(c.x.den(3))%p;assert b;return a*pow(b,-1,p)%p
    M=nmod_mat([[sample(q.get(m,zero))for q in Q]for m in mons],p);R,rank=M.rref();cols=[next(j for j in range(len(Q))if R[i,j])for i in range(rank)];assert rank==6;N=nmod_mat([[sample(Q[j].get(m,zero))for m in mons]for j in cols],p);RN,rank2=N.rref();piv=[next(j for j in range(10)if RN[i,j])for i in range(rank2)];A=[[Q[j].get(m,zero)for m in mons]for j in cols];T=[[S(int(i==j))for j in range(6)]for i in range(6)]
    for k,j in enumerate(piv):
        h=next(i for i in range(k,6)if A[i][j]);A[k],A[h]=A[h],A[k];T[k],T[h]=T[h],T[k];a=A[k][j];A[k]=[b/a for b in A[k]];T[k]=[b/a for b in T[k]]
        for i in range(6):
            if i!=k and A[i][j]:
                a=A[i][j];A[i]=[b-a*c for b,c in zip(A[i],A[k])];T[i]=[b-a*c for b,c in zip(T[i],T[k])]
    assert all(sum((T[i][j]*Q[cols[j]].get(m,zero)for j in range(6)),zero)==A[i][k]for i in range(6)for k,m in enumerate(mons));G=[{m:c for m,c in zip(mons,row)if c}for row in A];heads=[max(q)for q in G];assert heads==[mons[j]for j in piv];assert all(len(q)<=2 for q in G),'exact Q basis differs from six binomial pattern'
    def add(a,b,s=one):
        out=dict(a)
        for m,c in b.items():out[m]=out.get(m,zero)+s*c
        return{m:c for m,c in out.items()if c}
    def shift(q,nn):return{tuple(a+b for a,b in zip(m,nn)):c for m,c in q.items()}
    def nf(q):
        q=dict(q);out={};steps=0
        while q:
            m=max(q);c=q[m];j=next((j for j,h in enumerate(heads)if all(a<=b for a,b in zip(h,m))),None)
            if j is None:out[m]=c;del q[m]
            else:q=add(q,shift(G[j],tuple(b-a for a,b in zip(heads[j],m))),-c);steps+=1
        return out,steps
    rp,ps=nf(P);assert all(m==(0,0,0,3)for m in rp);selected=None
    for j in [2]+[i for i in range(len(Pf))if i!=2]:
        q=Pf[j]
        rr,steps=nf(q)
        if rr and set(rr)=={(0,0,0,4)}:selected=j;co=rr[(0,0,0,4)];pfsteps=steps;break
    assert selected is not None;factor=one/co;G.append({(0,0,0,4):one});heads.append((0,0,0,4));square={}
    for m,c in P.items():
        for nn,d in P.items():
            mm=tuple(a+b for a,b in zip(m,nn));square[mm]=square.get(mm,zero)+c*d
    rem,ss=nf(square);assert not rem;D=fmpz_poly([1])
    for pp in sorted(Scalar.poles):
        q=fmpz_poly(list(pp));q=q//q.gcd(q.derivative());D=D*(q//D.gcd(q));assert D.degree()<=24000 and all(abs(int(a)).bit_length()<=40000 for a in D.coeffs())
    assert time.monotonic()-start<120;signal.alarm(0);ep=lambda q:[[list(m),encode(c)]for m,c in sorted(q.items())];out={'status':'EXACT_THREEL_FREE_NORMAL_NIL_PUNIT_EXCLUSION_FROM_FIVE_PF_LINEAR_CONSEQUENCES_AND_POSITIVE_P2_IDENTITY','component':component,'threeL_not_assumed':True,'selected6_original_J_descended_quadric_indices':cols,'positive_Q2_transform':[[encode(c)for c in row]for row in T],'positive_six_binomial_quadrics':[ep(q)for q in G[:6]],'P_cubic_normal_form':ep(rp),'P_cubic_reduction_steps':ps,'quartic_Pf_index':selected,'quartic_normal_form_nonzero_coefficient':encode(co),'quartic_positive_normalization_factor':encode(factor),'quartic_reduction_steps':pfsteps,'P_squared_reduction_steps':ss,'P_squared_remainder_exact_zero':True,'all60_original_Q_transform_coefficients_exact':True,'all_scalar_denominator_support':list(map(str,D.coeffs())),'all_scalar_denominator_degree':D.degree(),'scalar_max_degree':Scalar.maxdegree,'scalar_max_bits':Scalar.maxbits,'scalar_products':Scalar.products,'seconds':time.monotonic()-start};(ROOT/f'work/first_I_diagonal_{component}_normal_nil_J_four_phase_exclusion.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],component,'seconds',time.monotonic()-start,'scalarmax',Scalar.maxdegree,'poledegree',D.degree(),flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'L')
