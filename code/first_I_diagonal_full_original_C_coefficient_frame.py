"""A smaller actual-C coefficient frame for the original twelve phases.

Exact positive original phase/frame identities. General parameter frame;
no unverified closed specialization. Native100/40000bit/100000terms/1mproducts,
120s/600s/2GiB.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
    st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.load(open(ROOT/'work/first_I_diagonal_full_original_J_descended_source.json'));K=Field(*sp.symbols('n s'));z,o=K.zero,K.one;pairs=list(itertools.combinations(range(12),2))
    def dec(c):
        f=lambda q:K.context.from_dict({tuple(m):fmpq(v)for m,v in q});return K(GaussianMultivariateFraction(K.native,f(c['real']),f(c['imag']),f(c['den'])))
    Cb=[[[dec(c)for c in row]for row in C]for C in r['actual_descended_C_basis']];A=[[C[a][b]for a,b in pairs]+[K(int(i==j))for j in range(12)]for i,C in enumerate(Cb)];pivs=[];steps=[]
    def score(c):return(len(c.real.to_dict())+len(c.imag.to_dict())+len(c.den.to_dict()),max(c.real.degrees()+c.imag.degrees()+c.den.degrees()))
    for k in range(12):
        _,i,col=min((score(A[i][j]),i,j)for i in range(k,12)for j in range(66)if j not in pivs and A[i][j]);A[k],A[i]=A[i],A[k];a=A[k][col];pivs.append(col);steps.append(encode(a));A[k]=[c/a for c in A[k]]
        for i in range(12):
            if i!=k and A[i][col]:
                a=A[i][col];A[i]=[c-a*d for c,d in zip(A[i],A[k])]
        print('ORIGINAL_C_FRAME_STEP',k,'Centry',pairs[col],'seconds',time.monotonic()-st,'native',K.max_degrees,flush=True)
    T=[row[66:]for row in A];assert all(sum((T[i][j]*Cb[j][a][b]for j in range(12)),z)==A[i][h]for i in range(12)for h,(a,b)in enumerate(pairs));new=[]
    for row in A:
        C=[[z]*12 for j in range(12)]
        for h,(a,b)in enumerate(pairs):C[a][b]=row[h];C[b][a]=-row[h]
        new.append(C)
    out={'status':'EXACT_ORIGINAL_TWELVE_PHASE_REFRAME_BY_ACTUAL_C_COEFFICIENTS','parameters':['n','s'],'selected_actual_C_entries':[list(pairs[j])for j in pivs],'new_C_basis':[[[encode(c)for c in row]for row in C]for C in new],'new_phase_to_old_descended_phase':[[encode(T[j][i])for j in range(12)]for i in range(12)],'all792_original_phase_identity_coefficients_exact_zero':True,'native_max_degree':K.max_degrees,'native_products':K.multiplications,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<120;(ROOT/'work/first_I_diagonal_full_original_C_coefficient_frame.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run()
