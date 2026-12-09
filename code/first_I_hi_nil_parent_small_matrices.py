#!/usr/bin/env python3
"""Division-free nil-parent E2 quotient matrices over the actual quartic field.

600s/2GiB,unchanged degree100/40000bit/one million product gates.
Only3x3 and2x2 determinants are used;no stopped full-minor RREF is resumed.
"""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_hi_quartic_actual_tensor import construct
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from first_I_hi_native_quotient import encode_field


def run():
    start=time.monotonic();B,F,T,ii,W,R=construct();Q=NativeQuadraticFunctionField(F,T*(T-4));ell=Q.generator;lift=lambda c:Q(F(c));R=[[lift(c)for c in row]for row in R];one,zero=Q.one,Q.zero;up=[zero,one,(-lift(T)+ell)/2,zero];um=[zero,one,(-lift(T)-ell)/2,zero]
    def total(values):return sum(values,zero)
    def det(M):
        n=len(M);out=zero
        for p in itertools.permutations(range(n)):
            v=one
            for i,j in enumerate(p):v*=M[i][j]
            out+=(-1 if sum(p[i]>p[j]for i in range(n)for j in range(i+1,n))%2 else 1)*v
        return out
    def encode(c):return[[encode_field(v)for v in x.values]for x in[c.a,c.b]]
    reports=[];internal=[]
    for name,v in[('up',up),('um',um)]:
        mu=[[total(R[k][4*a+b]*v[b]for b in range(4))for a in range(4)]for k in range(6)];assert all(not total(a*b for a,b in zip(row,v))for row in mu)
        chosen=None
        for rows in itertools.combinations(range(6),3):
            for cols in itertools.combinations(range(4),3):
                M=[[mu[i][j]for j in cols]for i in rows];d=det(M)
                if d:chosen=rows,cols,M,d;break
            if chosen:break
        assert chosen;rows,cols,M,d=chosen;adj=[[(-1 if(i+j)%2 else 1)*det([[M[a][b]for b in range(3)if b!=i]for a in range(3)if a!=j])for j in range(3)]for i in range(3)]
        assert all(total(M[i][k]*adj[k][j]for k in range(3))==d*int(i==j)for i,j in itertools.product(range(3),repeat=2))
        ann=[]
        for j in range(6):
            if j in rows:continue
            z=[zero]*6;z[j]=d;co=[total(mu[j][cols[k]]*adj[k][l]for k in range(3))for l in range(3)]
            for k,orig in enumerate(rows):z[orig]=-co[k]
            assert all(not total(z[k]*mu[k][a]for k in range(6))for a in range(4));ann.append(z)
        left=[[total(R[k][4*i+a]*v[i]for i in range(4))for a in range(4)]for k in range(6)];N=[[total(z[k]*left[k][a]for k in range(6))for a in range(4)]for z in ann]
        minors=[det([[N[i][j]for j in cs]for i in range(3)])for cs in itertools.combinations(range(4),3)];zero3=all(not m for m in minors)
        print('NIL_PARENT_DIVISION_FREE_E2_QUOTIENT',name,'rank_at_most2',zero3,'quarticproducts',F.multiplications,'seconds',time.monotonic()-start,flush=True)
        reports.append({'nil':name,'original_product_minor_rows':rows,'original_product_minor_columns':cols,'all_scaled_original_annihilator_rows':[[encode(c)for c in row]for row in ann],'same_nil_left_preimage_matrix':[[encode(c)for c in row]for row in N],'all_four3x3_minors_zero':zero3,'actual_four3x3_minors':[encode(c)for c in minors]});internal.append((ann,N))
    signal.alarm(0);return {'status':'HI_NIL_PARENT_SMALL_MATRIX_RANK_DISCOVERY','reports':reports,'products':F.multiplications,'limits':['This is a new small-matrix structural probe,not a Koszul theorem.']},(B,F,Q,up,um,R,W,internal)


if __name__=='__main__':
    r,data=run();p=ROOT/'work/first_I_hi_nil_parent_small_matrices.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
