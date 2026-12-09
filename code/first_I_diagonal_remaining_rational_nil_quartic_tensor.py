"""Two-parameter marked quartic with rational nils t=u+1/u; discovery only.

No AS or whole-candidate exhaustion claim. All returned coordinates keep
both parameter degrees100/40000bits/100000terms/1m products;120s stages,
600s whole/2GiB. Invert P on the full quartic only on the LMH-unit locus.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_L_zero_remaining_cubic_tensor import Algebra,Element
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT,archive


def construct():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));hs,us=sp.symbols('h u');B=Field(hs,us);h,u=B(hs),B(us);n=h+1+1/h;t=u+1/u;zero,one=B.zero,B.one;mons=[(2,0,0),(1,1,0),(1,0,1),(0,2,0),(0,1,1),(0,0,2)];old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');qs=[]
    for row in old['source_conics_after_exact_content_divisions']:
        q={tuple(m):sum((B(sp.Rational(c))*h**a*t**b for(a,b),c in terms),zero)for m,terms in row};qs.append([q.get(m,zero)for m in mons])
    aa,bb,cc,dd,ee,ff=qs[0];a,b,c,d,e,f=qs[1];assert not f and ff==2*h**5;A=[d,b,a];BB=[e,c]
    def mul(a,b):
        out=[zero]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):out[i+j]+=x*y
        return out
    raw=[x-y+z for x,y,z in zip(mul([dd,bb,aa],mul(BB,BB)),mul([ee,cc],mul(A,BB)),[ff*x for x in mul(A,A)])];raw,scale=primitive(dict(enumerate(raw)),B);raw=[raw[j]for j in range(5)];assert raw[-1];E=Algebra(B,[c/raw[-1]for c in raw]);k=E.generator;Af=E.from_poly(A);Bf=E.from_poly(BB);Y=[k*Bf,Bf,-Af]
    for row in qs:assert not sum((E(c)*Y[0]**m[0]*Y[1]**m[1]*Y[2]**m[2]for c,m in zip(row,mons)),E.zero)
    print('TWO_PARAMETER_RATIONAL_NIL_QUARTIC_CONICS','degrees',B.max_degrees,'seconds',time.monotonic()-start,flush=True);signal.alarm(120);S,F,U=Y;frame=old['pole_free_original_marker_plane'];assert frame['common_denominator']==[[[8,0,0,0,0],'60']];v=[]
    for lit in frame['top_coordinate_numerators']:v.append(sum((E(B(sp.Rational(c)/60))*E(h)**(m[0]-8)*E(t)**m[1]*S**m[2]*F**m[3]*U**m[4]for m,c in lit),E.zero))
    assert v[4]==S and v[5]==F and E(t)*v[5]-v[6]==U
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[E.zero]*12 for _ in range(12)]
    def parameter(text):return sum((E(B(sp.Rational(str(c))))*E(n)**int(m[0]+m[1])*E(t)**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),E.zero)
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=sum((parameter(c)*a for c,a in zip(row,v)),E.zero);C[j][i]=-C[i][j]
    print('TWO_PARAMETER_RATIONAL_NIL_ORIGINAL_C','degrees',B.max_degrees,'seconds',time.monotonic()-start,flush=True);signal.alarm(120);fframe=[[E.zero]*16 for _ in range(12)];ii=E(B(sp.I));specs=[[(1,E.one/2),(4,E.one/2)],[(3,E.one/2),(12,E.one/2)],[(7,E.one/2),(13,E.one/2),(0,-E.one)],[(11,E.one/2),(14,E.one/2)],[(15,E.one),(2,-E.one/2),(8,-E.one/2)],[(5,E.one),(10,E.one),(0,E(n)),(2,E(n)/2),(8,E(n)/2),(6,E(t)/2),(9,E(t)/2)]]
    for j,row in enumerate(specs):
        for a,c in row:fframe[j][a]=c
    for j,(a,b)in enumerate(itertools.combinations(range(4),2),6):fframe[j][4*a+b]=ii;fframe[j][4*b+a]=-ii
    FC=[[sum((fframe[r][word]*C[r][j]for r in range(12)if fframe[r][word]),E.zero)for j in range(12)]for word in range(16)];R=[[FC[word][j]for word in range(16)]for j in range(6)];W=[[sum((FC[a][r]*fframe[r][b]for r in range(12)if fframe[r][b]),E.zero)for b in range(16)]for a in range(16)];co=lambda w:W[4*w[0]+w[1]][4*w[2]+w[3]];assert all(co(w)==ii*co(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4));up=[E.zero,E.one,E(-1/u),E.zero];um=[E.zero,E.one,E(-u),E.zero];ep=[E.one,E.zero,E(h-n),E(u/h)];em=[E.one,E.zero,E(h-n),E(1/(u*h))]
    enc=lambda c:[encode(a)for a in c.values];report={'status':'EXACT_TWO_PARAMETER_RATIONAL_NIL_MARKED_FREE_QUARTIC_ORIGINAL_TENSOR_ONLY_NO_NEW_AS_CLAIM','parameters':'n=h+1+h^-1,t=u+u^-1,xi=u-u^-1','base_domain':'h(h2-1)u(u4-1)!=0;full-quartic P inversion is authorized only on LMH!=0','quartic_raw':[encode(c)for c in raw],'quartic_monic':[encode(c)for c in E.q],'Y':[enc(c)for c in Y],'top':[enc(c)for c in v],'C':[[enc(c)for c in row]for row in C],'R':[[enc(c)for c in row]for row in R],'W':[[enc(c)for c in row]for row in W],'nil_and_parent_vectors':[[enc(c)for c in row]for row in[up,um,ep,em]],'all_original_conics_and_cyclic_coefficients_exact':True,'accepted_parameter_degrees':B.max_degrees,'base_products':B.multiplications,'coefficient_algebra_products':E.products,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_quartic_tensor.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'degrees',B.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,E,h,u,n,t,Y,v,C,R,W,report


if __name__=='__main__':construct()
