"""Fresh eight-coordinate source and complete small graded quotient replay."""
import itertools,signal
from functools import lru_cache
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from verify_first_I_simple_tau2_graded_P2_linear import fresh_nine,monomials


def fresh_eight(work):
    old,Q,Pf,P,metadata=fresh_nine(work);Z=old.gens()
    E=fmpq(5,2)*Z[0]-Z[1]+3*Z[2]-2*Z[3]+7*Z[4]-8*Z[5]-7*Z[6]+6*Z[7]+Z[8]
    ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(8)));W=ctx.gens()
    images=[fmpq(2,5)*(W[0]-3*W[1]+2*W[2]-7*W[3]+8*W[4]+7*W[5]-6*W[6]-W[7])]+list(W)
    assert not E.compose(*images)
    return ctx,[q.compose(*images)for q in Q],[q.compose(*images)for q in Pf],P.compose(*images),metadata


class Quotient:
    def __init__(self,ctx,Q,Pf,saved,verify=True):
        self.ctx=ctx;self.n=len(ctx.names());self.basis={};self.B={};self.where={};self.reports=[]
        n=self.n
        for record in saved['stages']:
            d=record['degree'];signal.alarm(120)
            if d<=4:
                labels=monomials(n,d);self.where[d]={m:i for i,m in enumerate(labels)}
                S=Q if d==2 else([q*ctx.gen(i)for q in Q for i in range(n)]if d==3 else[q*ctx.gen(i)*ctx.gen(j)for q in Q for i in range(n)for j in range(i,n)]+Pf)
                dictionaries=[q.to_dict()for q in S]
                if verify:M=fmpq_mat([[q.get(m,0)for m in labels]for q in dictionaries])
            else:
                width=len(self.basis[d-1])*n;assert width<=500
                labels=[tuple(m[j]+int(j==i)for j in range(n))for m in self.basis[d-1]for i in range(n)];raw=[]
                if verify:
                    for b in self.basis[d-2]:
                        products=[self.nf(d-1,tuple(b[j]+int(j==i)for j in range(n)))for i in range(n)]
                        for i,j in itertools.combinations(range(n),2):
                            row=[fmpq(0)]*width
                            for h in range(len(self.basis[d-1])):row[h*n+j]+=products[i][h];row[h*n+i]-=products[j][h]
                            raw.append(row)
                    M=fmpq_mat(raw)
            B=fmpq_mat([[fmpq(c)for c in row]for row in record['projection']]);base=[tuple(m)for m in record['basis_monomials']];dim=record['dimension']
            assert B.nrows()==len(labels)and B.ncols()==dim and len(base)==len(set(base))==dim
            self.B[d]=B;self.basis[d]=base
            if verify:
                assert M.nrows()<=1665 and M.nrows()*M.ncols()<=1000000
                assert M.nrows()==record['source_rows']and M.ncols()==record['coefficient_columns']
                assert M*B==fmpq_mat(M.nrows(),dim)and B.rank()==dim
                assert M.rank()==record['rank']==M.ncols()-dim
                for j,m in enumerate(base):
                    rows=[i for i,a in enumerate(labels)if a==m];assert rows
                    assert all(tuple(B[i,k]for k in range(dim))==tuple(fmpq(int(j==k))for k in range(dim))for i in rows)
                if d>=5:assert all(self.nf(d,m)==tuple(B[i,j]for j in range(dim))for i,m in enumerate(labels))
            self.reports.append({'degree':d,'dimension':dim,'rank':record['rank'],'relations':record['source_rows'],'all_original_relation_products_and_complete_quotient_verified':verify})

    @lru_cache(None)
    def nf(self,d,m):
        if d<=4:return tuple(self.B[d][self.where[d][m],j]for j in range(len(self.basis[d])))
        i=next(i for i,c in enumerate(m)if c);a=list(m);a[i]-=1;v=self.nf(d-1,tuple(a));B=self.B[d]
        return tuple(sum((c*B[h*self.n+i,j]for h,c in enumerate(v)if c),fmpq(0))for j in range(B.ncols()))

    def evaluate(self,poly,d):
        result=[fmpq(0)]*len(self.basis[d])
        for m,c in poly.to_dict().items():
            assert sum(m)==d
            for j,a in enumerate(self.nf(d,tuple(map(int,m)))):result[j]+=c*a
        return result


def clear_affine(poly,P,ctx):
    terms=poly.to_dict();B=max(int(m[-1])for m in terms);K=max(0,max(sum(map(int,m[:-1]))-3*int(m[-1])for m in terms));H=ctx.constant(0)
    for m,c in terms.items():
        a=sum(map(int,m[:-1]));b=int(m[-1]);mon=tuple(map(int,m[:-1]))+(K-a+3*b,)
        assert min(mon)>=0;H+=c*ctx.from_dict({mon:1})*P**(B-b)
    return H,3*B+K,B,K
