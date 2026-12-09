"""Actual all-degree Koszul witness construction on each Aline-zero cover.

600s/2GiB,120s stages,fielddegree100/40000bits/1m products unchanged.
No all-closed claim is made until every localization scalar is accounted for.
"""
import itertools,json,signal,time
import sympy as sp
from flint import nmod_mat
from first_I_diagonal_h1_Aline_zero_quadratic_tensors import construct
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run(mode,chart=0):
    start=time.monotonic();B,F,E,t,tt,n,xi,rho,v,C,W,R,P,source=construct(mode);stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();zero,one=E.zero,E.one;total=lambda xs:sum(xs,zero);sig=lambda c:NativeQuadraticFraction(E,c.a.conjugate(),-c.b.conjugate());assert all(sig(c)==c for row in R for c in row);up=[zero,one,(-tt+xi)/2,zero];um=[sig(c)for c in up];eu=[one,zero,1-n,(tt+xi)/2];em=[sig(c)for c in eu];p=1009;im=469;xr=244;rr=int(sp.sqrt_mod(-2,p,all_roots=True)[0])if mode=='infinity'else 1
    def evbase(c):
        def ev(q):return sum(int(a.numerator)%p*pow(int(a.denominator)%p,-1,p)*pow(3,int(m[0]),p)for m,a in q.to_dict().items())%p
        d=ev(c.den);assert d;return(ev(c.real)+im*ev(c.imag))*pow(d,-1,p)%p
    def evF(c):return(evbase(c.a)+xr*evbase(c.b))%p
    def sample(c):return(evF(c.a)+rr*evF(c.b))%p
    assert xr*xr%p==evbase(F.square)and rr*rr%p==evF(E.square)
    def det(A):
        out=zero
        for pm in itertools.permutations(range(len(A))):
            term=one
            for i,j in enumerate(pm):term*=A[i][j]
            out+=(-1 if sum(pm[i]>pm[j]for i in range(len(A))for j in range(i+1,len(A)))%2 else 1)*term
        return out
    def prim(xs):
        out,scalar=primitive(dict(enumerate(xs)),B);return[out[i]for i in range(len(xs))]
    def mu(x):return[[total(R[k][4*b+c]*x[c]for c in range(4))for b in range(4)]for k in range(6)]
    M=mu(up);order=list(range(6));order=order[chart%6:]+order[:chart%6];mod=nmod_mat([[sample(c)for c in M[i]]for i in order],p);rrm,rank=mod.transpose().rref();assert rank==3;ix=[order[next(j for j in range(6)if rrm[i,j])]for i in range(3)];A=[[M[i][j]for j in[0,2,3]]for i in ix];d=det(A);ann=[]
    for free in range(6):
        if free in ix:continue
        row=[zero]*6;row[free]=d
        for j,index in enumerate(ix):AA=[r[:]for r in A];AA[j]=[M[free][k]for k in[0,2,3]];row[index]=-det(AA)
        ann.append(row)
    vals=prim([c for row in ann for c in row]);ann=[vals[6*i:6*i+6]for i in range(3)];assert all(not total(row[k]*M[k][j]for k in range(6))for row in ann for j in range(4));print('ALINE_NIL_ANN',mode,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);stage();canon=[[total(z[k]*total(R[k][4*b+c]*eu[c]for c in range(4))for k in range(6))/P for b in range(4)]for z in ann];assert all(not total(x*y for x,y in zip(row,up))for row in canon);chosen=None
    for i,j in itertools.combinations(list(range(3))[chart%3:]+list(range(3))[:chart%3],2):
        delta=canon[i][2]*canon[j][3]-canon[i][3]*canon[j][2]
        if sample(delta):chosen=i,j,delta;break
    assert chosen;i,j,dd=chosen;a=[dd,zero,-canon[i][0]*canon[j][3]+canon[i][3]*canon[j][0],-canon[i][2]*canon[j][0]+canon[i][0]*canon[j][2]];a=prim(a);assert all(not total(x*y for x,y in zip(row,a))for row in canon);amin=[sig(c)for c in a];print('ALINE_SECOND_PLANE',mode,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
    for tag,y in[('opposite_nil',um),('opposite_canonical',em)]:
        stage();K=[[total(z[k]*total(R[k][4*b+c]*y[b]for b in range(4))for k in range(6))/P for c in range(4)]for z in ann];assert all(not total(x*y for x,y in zip(row,a))for row in K);print('ALINE_SECONDARY_KERNEL',mode,tag,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
    stage();part=[[[total(up[i]*W[4*i+j][4*b+c]for i in range(4))for c in range(4)]for b in range(4)]for j in range(4)];K=[[total(part[j][b][c]*eu[c]for c in range(4))for j in range(4)]for b in range(4)];chosen=None
    for i,j in itertools.combinations(list(range(4))[chart%4:]+list(range(4))[:chart%4],2):
        vals=[K[i][2]*K[j][3]-K[i][3]*K[j][2],zero,K[i][3]*K[j][0]-K[i][0]*K[j][3],K[i][0]*K[j][2]-K[i][2]*K[j][0]]
        if any(sample(c)for c in vals):chosen=i,j,vals;break
    assert chosen;i,j,x=chosen;x=prim(x);assert all(not total(c*d for c,d in zip(row,x))for row in K);L=[[total(part[j][b][c]*x[j]for j in range(4))for c in range(4)]for b in range(4)];assert all(not total(L[b][c]*z[c]for c in range(4))for b in range(4)for z in[up,eu]);assert all(not total(z[b]*L[b][c]for b in range(4))for c in range(4)for z in[um,em]);pair=[[total(y[b]*L[b][c]*z[c]for b in range(4)for c in range(4))for z in[um,em]]for y in[up,eu]];assert sample(det(pair));other=[[sig(c)for c in row]for row in pair];trace=-other[1][1]*pair[0][0]+other[1][0]*pair[1][0]+other[0][1]*pair[0][1]-other[0][0]*pair[1][1];assert not trace
    r={'status':'EXACT_ALINE_ZERO_FOUR_PLANES_AND_INTRINSIC_PAIRINGS_NO_CLOSED_NORM_ADOPTION_YET','mode':mode,'nil_rows':ix,'chart':chart,'ann':[[encode(c)for c in row]for row in ann],'a':[encode(c)for c in a],'canonical_quotient':[[encode(c)for c in row]for row in canon],'functional_x':[encode(c)for c in x],'L':[[encode(c)for c in row]for row in L],'pairing':[[encode(c)for c in row]for row in pair],'trace_zero_exact':True,'base_max_degree':B.max_degrees,'base_products':B.multiplications,'proper_sample':{'p':p,'t':3,'i':im,'xi':xr,'rho':rr}};(ROOT/f'work/first_I_diagonal_h1_Aline_zero_{mode}_chart{chart}_Koszul_witnesses_report.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],mode,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);return B,F,E,t,tt,n,xi,rho,R,W,P,up,um,eu,em,a,amin,ann,canon,L,pair,sig,sample,r


if __name__=='__main__':
    import sys
    mode=sys.argv[1];start=time.monotonic()
    try:run(mode,int(sys.argv[2])if len(sys.argv)>2 else 0)
    except Exception as e:(ROOT/f'work/first_I_diagonal_h1_Aline_zero_{mode}_Koszul_witnesses_STOP.json').write_text(json.dumps({'status':'ALINE_ZERO_KOSZUL_WITNESSES_BOUNDED_STOP','mode':mode,'seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
