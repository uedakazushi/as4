"""Restriction-of-scalars division by a quartic element with exact Cramer data.

Returned coefficient coordinates keep degree100/40000bits. Only the 4x4
scalar determinants/cofactors use the retained scalar-elimination bounds:
both-variable degree1600/250000bits/100000terms,1m scalar products.
Every result is reconstructed against the original multiplication matrix.
"""
import itertools
from first_I_diagonal_quadratic_monogenic_algebra import Element
from first_I_diagonal_bounded_gaussian import Element as BaseElement


def prepare(E,denominator):
    B=E.base;K=B.native;count=0;maxdegrees=[0,0];M=list(map(list,zip(*[(denominator*b).values for b in E.basis])));MM=[[c.raw for c in row]for row in M]
    def bound(c):
        for p in[c.real,c.imag,c.den]:
            data=p.to_dict();assert len(data)<=100000,'scalarelimination100000terms'
            for j,d in enumerate(p.degrees()):maxdegrees[j]=max(maxdegrees[j],int(d));assert d<=1600,'scalareliminationdegree1600'
            assert all(abs(int(v.numerator)).bit_length()<=250000 and int(v.denominator).bit_length()<=250000 for v in data.values()),'scalarelimination250000bit'
        return c
    def mul(a,b):
        nonlocal count
        count+=1;assert count<=1000000,'scalarelimination1mproducts';return bound(a*b)
    def add(a,b):return bound(a+b)
    def det(A):
        out=K.zero
        for pm in itertools.permutations(range(len(A))):
            v=K.one
            for i,j in enumerate(pm):v=mul(v,A[i][j])
            out=add(out,-v if sum(pm[i]>pm[j]for i in range(len(A))for j in range(i+1,len(A)))%2 else v)
        return out
    adj=[[(-1)**(i+j)*det([[MM[a][b]for b in range(4)if b!=i]for a in range(4)if a!=j])for j in range(4)]for i in range(4)];d=K.zero
    for k in range(4):d=add(d,mul(MM[0][k],adj[k][0]))
    assert d
    def solve(rhs):
        values=[]
        for row in adj:
            out=K.zero
            for a,b in zip(row,rhs.values):out=add(out,mul(a,b.raw))
            values.append(bound(out/d))
        for i in range(4):
            out=K.zero
            for a,b in zip(MM[i],values):out=add(out,mul(a,b))
            assert out==rhs.values[i].raw,'scalar_Cramer_full_original_product_reconstruction'
        return Element(E,[BaseElement(B,c)for c in values])
    def info():return{'scalar_max_degrees':list(maxdegrees),'scalar_products':count,'returned_coordinate_max_degrees':list(B.max_degrees),'all_solutions_reconstructed_against_original_4matrix':True}
    return solve,d,info
