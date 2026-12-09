"""Small exact coefficient-field and source-quotient helpers for pencil boundaries."""
import hashlib,itertools,math
from flint import fmpq,fmpq_poly,fmpz_poly,fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly_ctx,fmpz_mpoly
from first_I_reflected_regular_points import ROOT,archive

SOURCE='research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz'

def fresh_quotients():
    frozen=archive('research_inputs/first_I_pencil_quotient_discovery.json.gz');tab=frozen['all15_quotient_probe'];assert hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest()==tab['source_sha256'];geom=archive(SOURCE);qc=fmpq_mpoly_ctx.get(('k','tau','u'));zc=fmpz_mpoly_ctx.get(('k','tau','u'));E=[];constants=[]
    for row in geom['matrix_E6x8']:
        rr=[fmpq_mpoly(s,qc)for s in row];den=math.lcm(*(int(c.denominator)for p in rr for c in p.to_dict().values()));E.append([zc.from_dict({e:int(c*den)for e,c in p.to_dict().items()})for p in rr]);constants.append(den)
    assert constants==frozen['two_quotient_probe']['cleared_original_row_integer_constants'];assert all(not E[5][j]for j in range(2,8));a,b=E[5][:2];first=[b*E[i][0]-a*E[i][1]for i in range(5)];product=fmpz_mpoly(frozen['two_quotient_probe']['known_root_product'],zc)
    def det(M):
        A=[row[:]for row in M];n=len(A);previous=zc.constant(1);sign=1
        for k in range(n-1):
            if not A[k][k]:
                options=[i for i in range(k+1,n)if A[i][k]]
                if not options:return zc.constant(0)
                at=options[0];A[k],A[at]=A[at],A[k];sign=-sign
            pivot=A[k][k]
            for i in range(k+1,n):
                for j in range(k+1,n):v=pivot*A[i][j]-A[i][k]*A[k][j];q,r=divmod(v,previous);assert not r and q*previous==v;A[i][j]=q
                A[i][k]=zc.constant(0)
            previous=pivot
        return sign*A[-1][-1]
    for rec,cols in zip(tab['records'],itertools.combinations(range(2,8),4)):
        assert rec['columns']==[0,1]+list(cols);raw=det([[first[i]]+[E[i][j]for j in cols]for i in range(5)]);q=fmpz_mpoly(rec['raw_integer_quotient'],zc);prim=fmpz_mpoly(rec['primitive_quotient'],zc);content=fmpz_mpoly(rec['parameter_content'],zc);assert raw==q*product and q==content*prim
    # These six zero identities cover every maximal minor omitting a marker.
    for cols in itertools.combinations(range(2,8),5):assert not det([[E[i][j]for j in cols]for i in range(5)])
    return geom,tab,{'fresh15_quotient_identities':True,'fresh6_zero_minor_identities':True,'source_sha256':tab['source_sha256']}

class Field:
    def __init__(self,record):
        self.record=record;g=fmpz_poly(record['field_polynomial']);self.G=fmpq_poly(g)/g.leading_coefficient();self.zero=fmpq_poly([]);self.one=fmpq_poly([1]);self.k=fmpq_poly([0,1]);self.A=fmpq_poly(record['tau_numerator'])%self.G;self.B=fmpq_poly(record['tau_denominator'])%self.G;self.qc=fmpq_mpoly_ctx.get(('k','tau','u'));self.cache={};self.pc={};self.inverse_cache={}
    def mul(self,a,b):return(a*b)%self.G
    def inv(self,a):
        key=tuple(map(str,a.coeffs()))
        if key not in self.inverse_cache:
            g,s,t=a.xgcd(self.G);assert g.degree()==0;v=(s/g[0])%self.G;assert self.mul(a,v)==self.one;self.inverse_cache[key]=v
        return self.inverse_cache[key]
    def power(self,a,n):
        result=self.one
        while n:
            if n&1:result=self.mul(result,a)
            a=self.mul(a,a);n//=2
        return result
    def parameter(self,a,b,D):
        key=a,b,D
        if key not in self.cache:self.cache[key]=self.mul(self.k**a,self.mul(self.power(self.A,b),self.power(self.B,D-b)))
        return self.cache[key]
    def homogeneous(self,text,D):
        p=fmpq_mpoly(text,self.qc);out=[self.zero]*max(1,int(p.degrees()[2])+1)
        for(a,b,u),c in p.to_dict().items():assert b<=D;out[int(u)]+=c*self.parameter(int(a),int(b),D)
        return[v%self.G for v in out]
    def encode(self,a):return list(map(str,a.coeffs()))
    def at(self,a,point):
        q=a(point.k);assert int(q.denominator)%point.p;return int(q.numerator)%point.p*pow(int(q.denominator),-1,point.p)%point.p
    def determinant(self,M):
        n=len(M);cache={}
        def det(rows,cols):
            key=rows,cols
            if key in cache:return cache[key]
            if not rows:return self.one
            ans=self.zero
            for j,c in enumerate(cols):ans+=(-1 if j%2 else 1)*self.mul(M[rows[0]][c],det(rows[1:],cols[:j]+cols[j+1:]))
            cache[key]=ans%self.G;return cache[key]
        return det(tuple(range(n)),tuple(range(n)))
