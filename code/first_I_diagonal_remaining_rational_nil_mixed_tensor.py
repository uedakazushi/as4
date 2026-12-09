"""Rational-nil base change of the retained mixed quartic and candidates.

Reuses the exact old mixed-basis product reconstruction and pinned positive
nil-plane input. No new AS claim. Accepted h/u coordinates100/40000bits;
integer Laurent clearing24000/100000terms,120s stages/600s whole/2GiB.
"""
import itertools,json,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_diagonal_quadratic_mixed_basis import make as oldmake,Algebra,Element
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def construct():
    start=time.monotonic();B0,E0,h0,t0,S0,U0,oldreport=oldmake();signal.alarm(120);hs,us=sp.symbols('h u');B=Field(hs,us);h,u=B(hs),B(us);t=u+1/u;hp,up=B.context.gens();zero_poly=B.context.constant(0);one_poly=B.context.constant(1);cache={}
    def power(p,k):
        key=(str(p),k)
        if key not in cache:cache[key]=p**k
        return cache[key]
    def substitute(real,imag,den):
        data=[dict(real),dict(imag),dict(den)];d=max((int(m[1])for row in data for m in row),default=0)
        def pol(row):
            out=zero_poly
            for m,c in row.items():out+=fmpq(c)*power(hp,int(m[0]))*power(up*up+1,int(m[1]))*power(up,d-int(m[1]))
            dd=out.to_dict();assert len(dd)<=100000 and all(max(m)<=24000 for m in dd);assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in dd.values());return out
        return B(GaussianMultivariateFraction(B.native,*map(pol,data)))
    def change(c):return substitute(c.real.to_dict().items(),c.imag.to_dict().items(),c.den.to_dict().items())
    def encoded(c):return substitute([(tuple(m),fmpq(v))for m,v in c['real']],[(tuple(m),fmpq(v))for m,v in c['imag']],[(tuple(m),fmpq(v))for m,v in c['den']])
    table=[[[change(c)for c in row]for row in rows]for rows in E0.table];E=Algebra(B,table,[change(c)for c in E0.q]);S,U=E.basis[3],E.basis[1];one,zero=E.one,E.zero;n=h+1+1/h;assert U*U==E.basis[2];old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz')
    for co in old['source_conics_after_exact_content_divisions']:
        assert not sum((E(B(sp.Rational(c)))*E(h)**a*E(t)**b*S**m[0]*U**m[2]for m,terms in co for(a,b),c in terms),zero)
    frame=old['pole_free_original_marker_plane'];v=[sum((E(B(sp.Rational(c)/60))*E(h)**(m[0]-8)*E(t)**m[1]*S**m[2]*U**m[4]for m,c in lit),zero)for lit in frame['top_coordinate_numerators']];assert v[4]==S and v[5]==one and E(t)*v[5]-v[6]==U
    data=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for _ in range(12)]
    def parameter(text):return sum((E(B(sp.Rational(str(c))))*E(n)**int(m[0]+m[1])*E(t)**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero)
    for(i,j),row in zip(itertools.combinations(range(12),2),data['global_kernel_numerator']):C[i][j]=sum((parameter(c)*a for c,a in zip(row,v)),zero);C[j][i]=-C[i][j]
    ff=[[zero]*16 for _ in range(12)];ii=E(B(sp.I));specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,E(n)),(2,E(n)/2),(8,E(n)/2),(6,E(t)/2),(9,E(t)/2)]]
    for j,row in enumerate(specs):
        for a,c in row:ff[j][a]=c
    for j,(a,b)in enumerate(itertools.combinations(range(4),2),6):ff[j][4*a+b]=ii;ff[j][4*b+a]=-ii
    FC=[[sum((ff[r][word]*C[r][j]for r in range(12)if ff[r][word]),zero)for j in range(12)]for word in range(16)];R=[[FC[word][j]for word in range(16)]for j in range(6)];W=[[sum((FC[a][r]*ff[r][b]for r in range(12)if ff[r][b]),zero)for b in range(16)]for a in range(16)];co=lambda w:W[4*w[0]+w[1]][4*w[2]+w[3]];assert all(co(w)==ii*co(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4));candidate=archive('research_inputs/first_I_diagonal_quadratic_nil_plane_candidate_input.json.gz');xi=u-1/u
    def element(c):return Element(E,[encoded(a)+xi*encoded(b)for a,b in zip(c[0],c[1])])
    a=list(map(element,candidate['a']));ann=[list(map(element,row))for row in candidate['ann']];assert a[0] and not a[1];assert all(ann[i][3+j]==(ann[0][3]if i==j else zero)for i in range(3)for j in range(3));upoint=[zero,one,E(-1/u),zero];um=[zero,one,E(-u),zero];ep=[one,zero,E(h-n),E(u/h)];em=[one,zero,E(h-n),E(1/(u*h))]
    enc=lambda c:[encode(x)for x in c.values];report={'status':'EXACT_RATIONAL_NIL_MIXED_QUARTIC_ORIGINAL_TENSOR_AND_REUSED_CANDIDATES_ONLY_NO_NEW_AS_CLAIM','coefficient_basis':['1','U','U2','S'],'old_mixed_basis_reconstruction':oldreport,'q':[encode(c)for c in E.q],'table':[[[encode(c)for c in row]for row in rows]for rows in E.table],'C':[[enc(c)for c in row]for row in C],'R':[[enc(c)for c in row]for row in R],'W':[[enc(c)for c in row]for row in W],'a':[enc(c)for c in a],'ann':[[enc(c)for c in row]for row in ann],'nil_and_parents':[[enc(c)for c in row]for row in[upoint,um,ep,em]],'point_map':'F=1 exactly,S and U generate the free4 algebra since the basis is1,U,U2,S.Original conics checked;all actual final coefficient poles must be retained.','candidate_status':'Only coefficients and free components reconstructed here;fresh original kernel products and all required norms remain obligations.','accepted_parameter_degrees':B.max_degrees,'base_products':B.multiplications,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_mixed_tensor.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'degrees',B.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,E,h,u,n,t,C,R,W,upoint,um,ep,em,a,ann,report


if __name__=='__main__':construct()
