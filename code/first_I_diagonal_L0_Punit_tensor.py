"""Original tensor at (8,3) over the exact six-degree candidate field.

Fixed NF degree<=6; all operations reduce modulo the given primitive g.
No AS conclusion is inferred from the tensor or low-degree ranks.
"""
import itertools,json
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive


def construct(rep=None,sector=6):
    rep=rep or json.loads((ROOT/'work/first_I_diagonal_L0_Punit_representation.json').read_text());factors=rep['characteristic_polynomials'][0]['factorization'];literal=rep['characteristic_polynomials'][0]['charpoly']if sector==8 else next(q for q,e in factors if len(q)-1==sector);g=fmpq_poly([fmpq(c)for c in literal]);g=g/g.leading_coefficient();zero=fmpq_poly([]);one=fmpq_poly([1]);images=[fmpq_poly([fmpq(c)for c in row])%g for row in rep['monogenic_images']];D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'))
    def parameter(text):return sum((c*8**int(m[0]+m[1])*3**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),fmpq(0))
    L=[[parameter(text)for text in row]for row in D['linear_rows']];G=[[fmpq(0)]*3 for _ in range(12)];G[0][0]=fmpq(-1,2);G[2][0]=4;G[7][0]=fmpq(1,4);G[2][1]=fmpq(3,2);G[10][2]=1;free=[0,1,3,4,5,6,8,9,11];v=[sum(((int(i==j)-sum(G[i][k]*L[k][j]for k in range(3)))*images[a]for a,j in enumerate(free)),zero)%g for i in range(12)];assert all(not sum((c*x for c,x in zip(row,v)),zero)%g for row in L);C=[[zero]*12 for _ in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):
        val=sum((parameter(text)*x for text,x in zip(row,v)),zero)%g;C[i][j]=val;C[j][i]=-val
    FR=[[fmpq(0)]*16 for _ in range(12)];FI=[[fmpq(0)]*16 for _ in range(12)];specs=[[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,fmpq(1,2)),(13,fmpq(1,2)),(0,-1)],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,1),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,1),(10,1),(0,8),(2,4),(8,4),(6,fmpq(3,2)),(9,fmpq(3,2))]]
    for i,row in enumerate(specs):
        for j,c in row:FR[i][j]=fmpq(c)
    for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):FI[i][4*a+b]=1;FI[i][4*b+a]=-1
    def contract(F):return[[sum((F[i][a]*C[i][j]for i in range(12)if F[i][a]),zero)%g for j in range(12)]for a in range(16)]
    AR,AI=contract(FR),contract(FI);WR=[[sum((AR[a][j]*FR[j][b]-AI[a][j]*FI[j][b]for j in range(12)),zero)%g for b in range(16)]for a in range(16)];WI=[[sum((AR[a][j]*FI[j][b]+AI[a][j]*FR[j][b]for j in range(12)),zero)%g for b in range(16)]for a in range(16)]
    for word in itertools.product(range(4),repeat=4):
        cyc=word[-1:]+word[:-1];a,b=4*word[0]+word[1],4*word[2]+word[3];c,d=4*cyc[0]+cyc[1],4*cyc[2]+cyc[3];assert WR[a][b]==-WI[c][d]and WI[a][b]==WR[c][d]
    # actual principal Pfaffian,not a fitted polynomial.
    def pf(ix):
        if not ix:return one
        return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)%g
    P=pf(tuple(range(6)));assert P.xgcd(g)[0].degree()==0
    return {'g':g,'top':v,'C':C,'Wreal':WR,'Wimag':WI,'Rreal':[[AR[a][j]for a in range(16)]for j in range(6)],'Rimag':[[AI[a][j]for a in range(16)]for j in range(6)],'P':P}


def encode(r):
    def enc(v):return list(map(str,v.coeffs()))if isinstance(v,fmpq_poly)else[enc(c)for c in v]
    return {k:enc(v)for k,v in r.items()}


if __name__=='__main__':
    r=construct();(ROOT/'work/first_I_diagonal_L0_Punit_sextic_tensor.json').write_text(json.dumps(encode(r),indent=2)+'\n');print('EXACT_L0_SEXTIC_TENSOR_READY')
