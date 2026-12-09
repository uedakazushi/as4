"""Finite discovery only: actual nil multiplication cubic spans on the h1 plane."""
import itertools,json,time,signal,resource,functools
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import ROOT,archive


def compute(n=1,t=3):
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));p,im=1009,469;assert(im*im+1)%p==0;D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');parent=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz');B=nmod_mpoly_ctx.get(('S','F','W'),p);zero=B.constant(0);top=[]
    for literal in parent['original_polynomial_plane']['top_coordinate_numerators']:
        out={}
        for m,c in literal:
            value=fmpq(c);co=int(value.numerator)%p*pow(int(value.denominator)%p,-1,p)*pow(n,m[0],p)*pow(t,m[1],p)%p;at=tuple(m[2:]);out[at]=(out.get(at,0)+co)%p
        top.append(B.from_dict(out))
    pc=fmpq_mpoly_ctx.get(('x','y','t'))
    def ev(text):return sum(int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)*pow(n,int(m[0]+m[1]),p)*pow(t,int(m[2]),p)for m,c in fmpq_mpoly(text,pc).to_dict().items())%p
    C=[[zero]*12 for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=sum((ev(text)*v for text,v in zip(row,top)),zero);C[j][i]=-C[i][j]
    F=[[0]*16 for i in range(12)];inv2=pow(2,-1,p);specs=[[(1,inv2),(4,inv2)],[(3,inv2),(12,inv2)],[(7,inv2),(13,inv2),(0,-1)],[(11,inv2),(14,inv2)],[(15,1),(2,-inv2),(8,-inv2)],[(5,1),(10,1),(0,n),(2,n*inv2),(8,n*inv2),(6,t*inv2),(9,t*inv2)]]
    for i,row in enumerate(specs):
        for j,c in row:F[i][j]=c%p
    for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):F[i][4*a+b]=im;F[i][4*b+a]=-im%p
    R=[[sum((F[r][word]*C[r][i]for r in range(12)),zero)for word in range(16)]for i in range(6)]
    @functools.cache
    def pf(ids):
        if not ids:return B.constant(1)
        return sum(((-1 if k%2==0 else 1)*C[ids[0]][ids[k]]*pf(ids[1:k]+ids[k+1:])for k in range(1,len(ids))),zero)
    P=pf(tuple(range(6))).to_dict();qmix=[]
    for literal in parent['source_conics']:
        q={}
        for m,coeffs in literal:
            co=0
            for(a,b),c in coeffs:
                value=fmpq(c);co=(co+int(value.numerator)*pow(int(value.denominator),-1,p)*pow(n,a,p)*pow(t,b,p))%p
            q[tuple(m)]=co
        poly=B.from_dict(q)
        for v in B.gens():qmix.append((poly*v).to_dict())
    roots=[z for z in range(p)if(z*z+t*z+1)%p==0];assert len(roots)==2;mons=[tuple(w.count(j)for j in range(3))for w in itertools.combinations_with_replacement(range(3),3)];out=[]
    for z in roots:
        for side in['left','right']:
            M=[[row[4*a+1]+z*row[4*a+2]if side=='right'else row[4+a]+z*row[8+a]for a in range(4)]for row in R];assert all(not(row[1]+z*row[2])for row in M);minors=[]
            for rows in itertools.combinations(range(6),3):
                value=zero
                for pm in itertools.permutations(range(3)):
                    term=B.constant(p-1 if sum(pm[i]>pm[j]for i in range(3)for j in range(i+1,3))%2 else 1)
                    for i,j in enumerate(pm):term*=M[rows[i]][[0,2,3][j]]
                    value+=term
                minors.append(value.to_dict())
            rank=nmod_mat([[int(q.get(m,0))for m in mons]for q in minors],p).rank();full=nmod_mat([[int(q.get(m,0))for m in mons]for q in minors+qmix],p).rank();aug=nmod_mat([[int(q.get(m,0))for m in mons]for q in minors+qmix+[P]],p).rank();print('FINITE_NIL_CUBIC_SPAN',n,t,z,side,rank,full,aug,'of10','seconds',time.monotonic()-start,flush=True);out.append({'z':z,'side':side,'finite_minor_rank':rank,'finite_with_conic_multiples_rank':full,'finite_with_P_rank':aug})
    report={'status':'FINITE_DISCOVERY_ONLY_NO_CHAR0_NIL_RANK_CLAIM','p':p,'n':n,'t':t,'i':im,'nil_roots':roots,'spans':out};(ROOT/'work/first_I_diagonal_h1_nil_rank_span_probe.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':compute()
