"""Two-parameter positive four-phase exclusion without threeL.

ScalarQQ(i)(n,s):1600degree each/250000bits/100000terms/1000000products.
120s stages/600s whole/2GiB. No global closed-value assertion by this probe.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=ScalarField(*sp.symbols('n s'));zero,one=K.zero,K.one;r=json.load(open(ROOT/'work/first_I_diagonal_GEN_normal_nil_J_four_phase_source.json'))
    def decode(c):
        pol=lambda d:K.context.from_dict({tuple(m):fmpq(a)for m,a in d});return K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
    Q=[{tuple(m):decode(c)for m,c in q}for q in r['Q']];Pf=[{tuple(m):decode(c)for m,c in q}for q in r['SchurPf8']];P={tuple(m):decode(c)for m,c in r['main_P']};mons=[tuple(w.count(j)for j in range(4))for w in itertools.combinations_with_replacement(range(4),2)];p=1009
    def sample(c):
        assert not c.imag
        ev=lambda a:sum(int(x.numerator)%p*pow(int(x.denominator)%p,-1,p)*pow(2,int(m[0]),p)*pow(3,int(m[1]),p)for m,x in a.to_dict().items())%p
        den=ev(c.den);assert den;return ev(c.real)*pow(den,-1,p)%p
    M=nmod_mat([[sample(q.get(m,zero))for q in Q]for m in mons],p);R,rank=M.rref();cols=[next(j for j in range(len(Q))if R[i,j])for i in range(rank)];assert rank==6;N=nmod_mat([[sample(Q[j].get(m,zero))for m in mons]for j in cols],p);RN,rank2=N.rref();piv=[next(j for j in range(10)if RN[i,j])for i in range(rank2)];A=[[Q[j].get(m,zero)for m in mons]for j in cols];T=[[K(int(i==j))for j in range(6)]for i in range(6)]
    for k,j in enumerate(piv):
        h=next(i for i in range(k,6)if A[i][j]);A[k],A[h]=A[h],A[k];T[k],T[h]=T[h],T[k];a=A[k][j];A[k]=[b/a for b in A[k]];T[k]=[b/a for b in T[k]]
        for i in range(6):
            if i!=k and A[i][j]:
                a=A[i][j];A[i]=[b-a*c for b,c in zip(A[i],A[k])];T[i]=[b-a*c for b,c in zip(T[i],T[k])]
    assert all(sum((T[i][j]*Q[cols[j]].get(m,zero)for j in range(6)),zero)==A[i][k]for i in range(6)for k,m in enumerate(mons));G=[{m:c for m,c in zip(mons,row)if c}for row in A];heads=[max(q)for q in G];assert all(len(q)<=2 for q in G)
    def add(a,b,s=one):
        out=dict(a)
        for m,c in b.items():out[m]=out.get(m,zero)+s*c
        return{m:c for m,c in out.items()if c}
    def shift(q,mm):return{tuple(a+b for a,b in zip(m,mm)):c for m,c in q.items()}
    def nf(q):
        q=dict(q);out={};steps=0
        while q:
            m=max(q);c=q[m];j=next((j for j,h in enumerate(heads)if all(a<=b for a,b in zip(h,m))),None)
            if j is None:out[m]=c;del q[m]
            else:q=add(q,shift(G[j],tuple(b-a for a,b in zip(heads[j],m))),-c);steps+=1
        return out,steps
    rp,ps=nf(P);assert rp and set(rp)=={(0,0,0,3)};selected=None
    for j in[2]+[j for j in range(len(Pf))if j!=2]:
        rr,steps=nf(Pf[j])
        if rr and set(rr)=={(0,0,0,4)}:selected=j;co=rr[(0,0,0,4)];pfsteps=steps;break
    assert selected is not None;factor=one/co;G.append({(0,0,0,4):one});heads.append((0,0,0,4));square={}
    for m,c in P.items():
        for mm,d in P.items():
            at=tuple(a+b for a,b in zip(m,mm));square[at]=square.get(at,zero)+c*d
    rem,ss=nf(square);assert not rem;ep=lambda q:[[list(m),encode(c)]for m,c in sorted(q.items())];out={'status':'EXACT_TWO_PARAMETER_ORIGINAL_NORMAL_NIL_POSITIVE_P2_IDENTITY_ON_UNAUDITED_POLE_OPEN','threeL_not_assumed':True,'selected6_original_Q_indices':cols,'positive_Q2_transform':[[encode(c)for c in row]for row in T],'positive_six_binomial_quadrics':[ep(q)for q in G[:6]],'P_cubic_normal_form':ep(rp),'quartic_Pf_index':selected,'quartic_nonzero_normal_form_coefficient':encode(co),'quartic_positive_normalization_factor':encode(factor),'P_squared_remainder_exact_zero':True,'P_cubic_steps':ps,'quartic_steps':pfsteps,'P_squared_steps':ss,'scalar_max_degrees':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-start};assert time.monotonic()-start<120;signal.alarm(0);(ROOT/'work/first_I_diagonal_general_normal_nil_four_phase_exclusion.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-start,'scalar',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
