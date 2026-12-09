#!/usr/bin/env python3
"""Original noncommutative cubic ranks over the exact candidate fields.

Generator substitution (a,b,c,d)=(A,tB,C,tD) removes t using t^2=2;
the full frame/top phase is checked on every original coefficient.
120s/field,2GiB;no low-degree sufficiency assertion.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive


def source_relations(g,h,maps):
    Z=fmpq_poly([]);O=fmpq_poly([1]);theta=fmpq_poly([0,1]);mod=lambda a:a%g
    small=fmpq_mpoly_ctx.get(tuple('w'+str(j)for j in range(8)));W=small.gens()
    z=[fmpq(2,5)*(W[0]-3*W[1]+2*W[2]-7*W[3]+8*W[4]+7*W[5]-6*W[6]-W[7])]+list(W)
    u=[fmpq(5,2)*z[0]-3*z[2]-6*z[3]-5*z[4]+8*z[5]+5*z[6]-2*z[7]-3*z[8]]+z
    top=[small.constant(0)]*12
    for j,q in zip([0,1,2,3,4,5,6,8,9,11],u):top[j]=q
    top[7]=-top[1]+top[11]+top[3]/2+3*top[4]/2+top[5]-top[6]-2*top[8]+top[9]
    top[10]=-top[3]+top[4]-2*top[5]+6*top[6]+4*top[8]-2*top[9]
    wm=maps[:7]+[O]
    def evaluate(p):
        out=Z
        for m,c in p.to_dict().items():
            term=fmpq_poly([c])
            for q,e in zip(wm,m):
                if e:term=mod(term*(q**int(e)))
            out=mod(out+term)
        return out
    values=[evaluate(q)for q in top]
    raw=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qc=fmpq_mpoly_ctx.get(('x','y','t'))
    b=[0,1,0,1,1,0,1,0,1,0,0,1];fw=[1,1,0,1,0,0,1,0,1,1,0,1];C=[[Z for j in range(12)]for i in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),raw['global_kernel_numerator']):
        out=Z
        for l,text in enumerate(row):
            for m,c in fmpq_mpoly(text,qc).to_dict().items():
                exponent=int(m[2])+b[l]+fw[i]+fw[j];assert exponent%2==0
                out+=c*(2**(exponent//2))*values[l]
        C[i][j]=mod(out);C[j][i]=-C[i][j]
    F=[[Z for j in range(16)]for i in range(12)]
    specs=[[(1,fmpq(1,2)),(4,fmpq(1,2))],[(3,fmpq(1,2)),(12,fmpq(1,2))],[(7,1),(13,1),(0,-1)],[(11,fmpq(1,2)),(14,fmpq(1,2))],[(15,2),(2,fmpq(-1,2)),(8,fmpq(-1,2))],[(5,2),(10,1),(0,1),(2,fmpq(1,2)),(8,fmpq(1,2)),(6,1),(9,1)]]
    for i,row in enumerate(specs):
        for j,c in row:F[i][j]=fmpq_poly([c])
    genweights=[0,1,0,1]
    for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):
        exponent=genweights[a]+genweights[b]-fw[i];assert exponent in[0,2]
        F[i][4*a+b]=mod((2**(exponent//2))*h);F[i][4*b+a]=-F[i][4*a+b]
    R=[[mod(sum((F[i][r]*C[i][j]for i in range(12)),Z))for r in range(16)]for j in range(6)]
    return R,{'all_original_top_phase_coefficients_even':True,'actual_generator_change':'(a,b,c,d)=(A,tB,C,tD)','all_original12_top_polynomials':list(map(str,values))}


def field_rank(M,g):
    d=g.degree();nr=len(M);nc=len(M[0]);assert nr*d*nc*d<=1000000
    A=fmpq_mat(nr*d,nc*d)
    theta=fmpq_poly([0,1])
    for i,row in enumerate(M):
        for j,c in enumerate(row):
            if not c:continue
            for k in range(d):
                v=(c*theta**k)%g
                for l in range(d):A[d*i+l,d*j+k]=v[l]
    rank=A.rank();assert rank%d==0;return rank//d


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_actual_cubic';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    cert=archive('certificates/first_I_simple_tau2_finite_candidate_algebra.json.gz');maps=[fmpq_poly([fmpq(0)])for j in range(8)]
    # Parse the fixed polynomial maps through a one-variable FLINT context.
    pc=fmpq_mpoly_ctx.get(('x',))
    for j,text in enumerate(cert['all_coordinate_polynomial_maps']):
        p=fmpq_mpoly(text,pc);D=p.to_dict();maps[j]=fmpq_poly([D.get((k,),0)for k in range(8)])
    fields=[fmpq_poly([2,2,1]),fmpq_poly([54569318257,27869994632,3055631712,-47767296,124934144,-2310144,32768])/32768];records=[]
    theta=fmpq_poly([0,1]);Z=fmpq_poly([])
    for g in fields:
        if g.degree()==2:h=(theta+1)%g
        else:
            real=theta**3-fmpq(141,4)*theta**2-fmpq(4527,16)*theta-fmpq(261035,256)
            imag=-56*theta**2+fmpq(5533,32)*theta+fmpq(202483,256)
            gcd,inverse,_=imag.xgcd(g);assert gcd.degree()==0;h=(-real*inverse/gcd[0])%g
        assert not(h*h+1)%g
        for sign in[1,-1]:
            signal.alarm(120);R,meta=source_relations(g,sign*h,[q%g for q in maps]);r2=field_rank(R,g)
            words=list(itertools.product(range(4),repeat=3));where={w:i for i,w in enumerate(words)};rows=[]
            for r in R:
                for side in[0,1]:
                    for a in range(4):
                        row=[Z]*64
                        for j,c in enumerate(r):
                            if c:word=(j//4,j%4);word=(a,)+word if side==0 else word+(a,);row[where[word]]=c
                        rows.append(row)
            r3=field_rank(rows,g);record={'field_polynomial':list(map(str,g.coeffs())),'field_degree':g.degree(),'i_polynomial':str(sign*h),'geometric_candidates_with_fixed_i':g.degree()//2,'relation_rank':r2,'actual_A3_relation_span_rank':r3,'actual_A3_dimension':64-r3,'relations':[[str(c)for c in row]for row in R],'source_metadata':meta};records.append(record)
            print('ACTUAL_CUBIC_FIELD',g.degree(),'i_sign',sign,'ranks',r2,r3,'A3dim',64-r3,'seconds',time.monotonic()-begin,flush=True)
    report={'status':'EXACT_ORIGINAL_CUBIC_RANK_DISCOVERY_FOR_ALL_EIGHT_CANDIDATES','records':records,'seconds':time.monotonic()-begin,'limits':['Cubic dimension20 is necessary,not AS sufficiency.','Fresh original tensor and relation containment must accompany independent adoption.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report


if __name__=='__main__':run()
