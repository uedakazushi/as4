"""Exact six-dimensional Punit coefficient algebra at (n,t)=(0,1).

Uses positive rational border identities; tests all original conditional
source matrices,commutativity,cyclicity and invertibility of actualP.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly
from first_I_diagonal_L0_exact_original_linears import rational_source
from first_I_reflected_regular_points import ROOT


def run(r=None):
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=r or json.loads((ROOT/'work/first_I_diagonal_n0_t1_exact_border_algebra.json').read_text());ix=r['P_linear_basis_indices'];pairs=[tuple(q)for q in r['P_quadratic_pairs']];where={q:j for j,q in enumerate(pairs)};Y=fmpq_mat([[fmpq(c)for c in row]for row in r['P_quadratic_weights']]);L=fmpq_mat([[fmpq(c)for c in row]for row in r['P_linear_weights']]);N=6;I=fmpq_mat([[int(i==j)for j in range(N)]for i in range(N)]);T=[fmpq_mat([[Y[a,where[tuple(sorted((j,k)))]]for k in ix]for a in range(N)])for j in range(9)];assert T[8]==I;assert all(A*B==B*A for A,B in itertools.combinations(T,2));v=fmpq_mat([[L[a,8]]for a in range(N)]);assert all(T[j]*v==fmpq_mat([[L[a,j]]for a in range(N)])for j in range(9));assert fmpq_mat([[int(i==j)for j in range(N)]for i in range(N)])==fmpq_mat([[L[a,k]for k in ix]for a in range(N)]);assert fmpq_mat([[ (T[k]*v)[a,0]for k in ix]for a in range(N)])==I
    B,Q,raw,mons,P,_=rational_source(0,1,conditional=True);Z=fmpq_mat(N,N);cache={}
    def mon(m):
        if m not in cache:
            R=I
            for j,e in enumerate(m):
                if e:R=R*(T[j]**e)
            cache[m]=R
        return cache[m]
    def evaluate(q):
        R=fmpq_mat(N,N)
        for m,c in q.to_dict().items():R+=c*mon(m)
        return R
    assert all(evaluate(q)==Z for q in Q);assert all(evaluate(q)==Z for q in raw[675:]);PP=evaluate(P);assert PP.det();char=[]
    for j,A in enumerate(T):
        C=A.charpoly();fac=C.factor();char.append({'variable':j,'charpoly':list(map(str,C.coeffs())),'factorization':[[list(map(str,f.coeffs())),e]for f,e in fac[1]]});print('N0_T1_PUNIT_CHAR',j,str(C),str(fac),flush=True)
    # A monogenic squarefree generator gives all6 distinct geometric points.
    chosen=next((j for j,A in enumerate(T)if A.charpoly().gcd(A.charpoly().derivative()).degree()==0),None);assert chosen is not None;A=T[chosen];cyc=[v]
    for _ in range(5):cyc.append(A*cyc[-1])
    K=fmpq_mat([[cyc[j][i,0]for j in range(6)]for i in range(6)]);assert K.det();images=[]
    for TT in T:
        cc=K.solve(TT*v,algorithm='dixon');assert K*cc==TT*v;images.append([str(cc[j,0])for j in range(6)])
    out={'status':'EXACT_ORIGINAL_PUNIT_CANDIDATE_ALGEBRA_SIX_REDUCED_POINTS_AT_0_1','n':0,'t':1,'coefficient_ring':'QQ','dimension':6,'coordinate_matrices':[[[str(TT[i,j])for j in range(N)]for i in range(N)]for TT in T],'one_vector':[str(v[i,0])for i in range(N)],'all36_commutators_zero':True,'all15_quadrics_and495_Pf8_zero':True,'actual_P_determinant':str(PP.det()),'characteristic_polynomials':char,'monogenic_variable_index':chosen,'monogenic_images':images,'monogenic_cyclic_determinant':str(K.det()),'no_AS_sufficiency_claim':True,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_n0_t1_Punit_representation.json').write_text(json.dumps(out,indent=2)+'\n');signal.alarm(0);print(out['status'],'seconds',out['seconds'],flush=True);return out

if __name__=='__main__':run()
