"""Actual Ore data of the two-parameter nil branch specialized to T2.

QQ(i)(n)[s]/(s2-2); original threeL absent. This constructs relations,
not an AS proof. Native100degree/40000bits/100000terms/1000000products,
120s/600s/2GiB. The possible exceptional scalar poles must be audited.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def construct():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B=Field(sp.Symbol('n'));n=B(B.parameters[0]);E=NativeQuadraticFunctionField(B,2);s=E.generator;xi=E(B('I'))*s;zero,one=E.zero,E.one;r=json.load(open(ROOT/'work/first_I_diagonal_GEN_normal_nil_J_descended_source.json'));four=json.load(open(ROOT/'work/first_I_diagonal_GEN_normal_nil_J_four_phase_source.json'));pos=json.load(open(ROOT/'work/first_I_diagonal_general_normal_nil_four_phase_exclusion.json'));powers_n={};powers_s={}
    def parpoly(a):
        for m,c in a:
            if int(m[0])not in powers_n:powers_n[int(m[0])]=n**int(m[0])
            if int(m[1])not in powers_s:powers_s[int(m[1])]=s**int(m[1])
        return sum((E(B(c))*powers_n[int(m[0])]*powers_s[int(m[1])]for m,c in a),zero)
    def val(c):return(parpoly(c['real'])+E(B('I'))*parpoly(c['imag']))/parpoly(c['den'])
    def quadratic(c):return val(c[0])+xi*val(c[1])
    point=[None,None,None,one]
    for q in pos['positive_six_binomial_quadrics']:
        d={tuple(m):c for m,c in q}
        for j in range(3):
            h=tuple(int(k==j)+int(k==3)for k in range(4))
            if h in d:assert val(d[h])==one;point[j]=-val(d[(0,0,0,2)])
    assert all(c is not None for c in point)
    def pol(q,values):
        out=zero
        for m,c in q:
            a=val(c)
            for v,e in zip(values,m):
                if e:a*=v**e
            out+=a
        return out
    assert all(not pol(q,point)for q in four['Q']+four['SchurPf8']);P=pol(four['main_P'],point);assert P;z9=[sum((val(c)*v for c,v in zip(row,point)),zero)for row in four['positive_linear_kernel_basis']];phi=[sum((val(c)*v for c,v in zip(row,z9)),zero)for row in r['normal_kernel_basis']];top=[sum((quadratic(c)*v for c,v in zip(row,phi)),zero)for row in r['original_phase_to_descended_phase']];C=[[pol(q,z9)for q in row]for row in r['actual_descended_C_in_nine_phase_coordinates']];F=[[val(c)for c in row]for row in r['actual_descended_frame']];R=[[sum((F[a][j]*C[j][k]for j in range(12)if F[a][j]),zero)for a in range(16)]for k in range(6)];print('GENERAL_T2_ACTUAL_R6',time.monotonic()-start,'native',B.max_degrees,'products',B.multiplications,flush=True)
    # New generators b0=g0,b1=g2,b2=g1+(2-s)g3,X=g3.
    H=[[one,zero,zero,zero],[zero,zero,one,zero],[zero,one,zero,zero],[zero,s-2,zero,one]];RR=[[sum((H[a][i]*H[b][j]*row[4*i+j]for i,j in itertools.product(range(4),repeat=2)if H[a][i]and H[b][j]),zero)for a,b in itertools.product(range(4),repeat=2)]for row in R];assert all(not row[15]for row in RR)
    for k,col in enumerate([12,13,14]):
        j=next(j for j in range(k,6)if RR[j][col]);RR[k],RR[j]=RR[j],RR[k];a=RR[k][col];RR[k]=[c/a for c in RR[k]]
        for i in range(6):
            if i!=k and RR[i][col]:
                a=RR[i][col];RR[i]=[b-a*c for b,c in zip(RR[i],RR[k])]
    assert all(not RR[i][j]for i in range(3,6)for j in[3,7,11,12,13,14,15]);R3=[[row[4*a+b]for a,b in itertools.product(range(3),repeat=2)]for row in RR[3:]];pivs=[]
    for col in range(9):
        j=next((j for j in range(len(pivs),3)if R3[j][col]),None)
        if j is None:continue
        k=len(pivs);R3[k],R3[j]=R3[j],R3[k];a=R3[k][col];R3[k]=[c/a for c in R3[k]]
        for i in range(3):
            if i!=k and R3[i][col]:
                a=R3[i][col];R3[i]=[b-a*c for b,c in zip(R3[i],R3[k])]
        pivs.append(col)
        if len(pivs)==3:break
    assert len(pivs)==3;sigma=[[-RR[j][4*i+3]for j in range(3)]for i in range(3)];delta=[[-RR[i][4*a+b]for a,b in itertools.product(range(3),repeat=2)]for i in range(3)];M=[row+[E(int(i==j))for j in range(3)]for i,row in enumerate(sigma)]
    for k in range(3):
        j=next(j for j in range(k,3)if M[j][k]);M[k],M[j]=M[j],M[k];a=M[k][k];M[k]=[c/a for c in M[k]]
        for i in range(3):
            if i!=k and M[i][k]:
                a=M[i][k];M[i]=[b-a*c for b,c in zip(M[i],M[k])]
    inv=[row[3:]for row in M];assert all(sum((sigma[i][k]*inv[k][j]for k in range(3)),zero)==int(i==j)for i in range(3)for j in range(3));constant=all(all(p.total_degree()<=0 for p in[c.real,c.imag,c.den])for row in R3 for z in row for c in[z.a,z.b]);report={'status':'EXACT_GENERAL_N_T2_NORMAL_NIL_ORE_CANDIDATE_DATA_NOT_YET_FULL_ORE_OR_AS_PROOF','field':'QQ(i)(n)[s]/(s2-2),xi=i*s','four_phase_point':[encode(c)for c in point],'original_top':[encode(c)for c in top],'actual_P':encode(P),'actual_relations4':[[encode(c)for c in row]for row in R],'Ore_generator_inverse_change':[[encode(c)for c in row]for row in H],'Ore_row_normalized_relations4':[[encode(c)for c in row]for row in RR],'actual_internal_relations3':[[encode(c)for c in row]for row in R3],'internal_relation_head_columns':pivs,'internal_relations_independent_of_n':constant,'sigma':[[encode(c)for c in row]for row in sigma],'sigma_inverse':[[encode(c)for c in row]for row in inv],'delta':[[encode(c)for c in row]for row in delta],'native_max_degree':B.max_degrees,'native_products':B.multiplications,'seconds':time.monotonic()-start};assert time.monotonic()-start<120;signal.alarm(0);(ROOT/'work/first_I_diagonal_general_T2_normal_Ore_family.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,'constantB',constant,'native',B.max_degrees,'products',B.multiplications,flush=True);return B,E,n,s,R3,sigma,inv,delta,R,report


if __name__=='__main__':construct()
