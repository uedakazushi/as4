"""Exact factorized main Pfaffian and three projective line resultants.

600s/2GiB,degree100/100000terms/40000bits;no AS implication alone.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from first_I_reflected_regular_points import ROOT,archive


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');r=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz');G=fmpq_mpoly_ctx.get(('n','t','S','F','W'));n,t,S,F,W=G.gens();P=fmpq_mpoly_ctx.get(('x','y','t'));zero=G.constant(0);top=[G.from_dict({tuple(m):fmpq(c)for m,c in q})for q in r['original_polynomial_plane']['top_coordinate_numerators']];C=[[zero]*6 for j in range(6)]
    def bound(p):
        data=p.to_dict();assert len(data)<=100000 and all(max(m)<=100 for m in data);assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in data.values());return p
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):
        if j>=6:continue
        value=zero
        for txt,v in zip(row,top):
            for(a,b,c),co in fmpq_mpoly(txt,P).to_dict().items():value+=co*n**int(a+b)*t**int(c)*v
        C[i][j]=bound(value);C[j][i]=-value
    @functools.cache
    def pf(ix):
        if not ix:return G.constant(1)
        return bound(sum(((-1 if k%2==0 else 1)*C[ix[0]][ix[k]]*pf(ix[1:k]+ix[k+1:])for k in range(1,len(ix))),zero))
    p=pf(tuple(range(6)));unit,factors=p.factor();lines=[a for a,e in factors if any(any(m[2:])for m in a.to_dict())for j in range(e)];assert len(lines)==3 and p==8*(n+1)*lines[0]*lines[1]*lines[2];B=fmpq_mpoly_ctx.get(('n','t'));nn,tt=B.gens();enc=lambda a:[[list(map(int,m)),str(c)]for m,c in sorted(a.to_dict().items())];records=[]
    # Conics have coefficients in QQ[n,t];embed them in the five-variable context.
    quadrics=[]
    for literal in r['source_conics']:
        q=zero
        for m,co in literal:
            for(a,b),c in co:q+=fmpq(c)*n**a*t**b*S**m[0]*F**m[1]*W**m[2]
        quadrics.append(q)
    for index,L in enumerate(lines):
        coeff=[]
        for j in range(3):coeff.append(B.from_dict({m[:2]:c for m,c in L.to_dict().items()if m[2+j]==1}))
        e=0 if not coeff[2]else 2;A=coeff[e];other=[j for j in range(3)if j!=e];bc=fmpq_mpoly_ctx.get(('n','t','X','Y'));bn,bt,X,Y=bc.gens();lift=lambda a:bc.from_dict({m+(0,0):c for m,c in a.to_dict().items()});linear=-lift(coeff[other[0]])*X-lift(coeff[other[1]])*Y;qs=[]
        for q in quadrics:
            z=bc.constant(0)
            for m,c in q.to_dict().items():z+=c*bn**int(m[0])*bt**int(m[1])*linear**int(m[e+2])*X**int(m[other[0]+2])*Y**int(m[other[1]+2])*lift(A)**(2-int(m[e+2]))
            qs.append([B.from_dict({m[:2]:c for m,c in z.to_dict().items()if m[2]==2-j and m[3]==j})for j in range(3)])
        a,b,c=qs[0];d,e2,f=qs[1];z=B.constant(0);mat=[[a,b,c,z],[z,a,b,c],[d,e2,f,z],[z,d,e2,f]];det=B.constant(0)
        for pm in itertools.permutations(range(4)):
            value=B.constant(1)
            for i,j in enumerate(pm):value*=mat[i][j]
            det+=(-1 if sum(pm[i]>pm[j]for i in range(4)for j in range(i+1,4))%2 else 1)*value
        value=det//A**4;assert value*A**4==det;bound(value);print('H1_PROJECTIVE_LINE_RESULTANT',index,'line',str(L),'factorization',str(value.factor()),flush=True);records.append({'line':enc(L),'eliminated_coordinate':e,'coefficient':enc(A),'cleared_binary_quadrics':[[enc(c)for c in q]for q in qs],'cleared_binary_resultant':enc(det),'projective_resultant_after_exact_A4_division':enc(value)})
    out={'status':'EXACT_MAIN_P_FACTOR_AND_LINE_RESULTANTS_DISCOVERY_NOT_YET_CLASSIFICATION','original_denominator_cleared_P':enc(p),'lines':[enc(L)for L in lines],'line_resultants':records};print('DONE',time.monotonic()-start,flush=True);return out


if __name__=='__main__':
    r=compute();(ROOT/'work/first_I_diagonal_h1_Plinear_resultants.json').write_text(json.dumps(r,indent=2)+'\n')
