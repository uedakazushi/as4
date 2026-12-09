"""Bounded scalar norm discovery on the rational-nil mixed quartic.

No all-closed AS claim. Every norm is the determinant of the actual
four-dimensional multiplication matrix. Actual input coordinates retain
100/40000bits; scalar formulas1600/250000bits;120s stages/600s/2GiB.
"""
import itertools,json,signal,time,resource
from flint import fmpq,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_diagonal_quadratic_mixed_basis import Algebra,Element
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import encode,primitive
from first_I_mixed_quartic_finite_norm import Finite
from first_I_reflected_regular_points import ROOT


def determinant(A,F):
    """Exact scalar Bareiss, with each division in the bounded field."""
    a=[list(row)for row in A];n=len(a);previous=F.one;sgn=1
    for k in range(n-1):
        p=next((i for i in range(k,n)if a[i][k]),None)
        if p is None:return F.zero
        if p!=k:a[k],a[p]=a[p],a[k];sgn=-sgn
        pivot=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):a[i][j]=(pivot*a[i][j]-a[i][k]*a[k][j])/previous
            a[i][k]=F.zero
        previous=pivot
    return sgn*a[-1][-1]


def run(label='ann',chart=0):
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=Algebra(K,[[[lift(c)for c in row]for row in rows]for rows in E.table],[lift(c)for c in E.q]);cv=lambda c:Element(G,[lift(x)for x in c.values]);RR=[[cv(c)for c in row]for row in R];nn=[[cv(c)for c in row]for row in ann];aa=list(map(cv,a));vp,vm,eplus,eminus=[list(map(cv,v))for v in[up,um,ep,em]];total=lambda xs:sum(xs,G.zero)
    def decode(c):
        pol=lambda data:K.context.from_dict({tuple(m):fmpq(v)for m,v in data});return K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
    def element(c):return Element(G,[decode(x)for x in c])
    if label=='second_normalized':
        data=json.loads((ROOT/'work/first_I_diagonal_remaining_rational_nil_mixed_a0_rescaling_probe.json').read_text());scaled=[element(c)for c in data['a_scaled']]
        assert scaled[0]==G.one and not scaled[1]and all(aa[0]*b==c for b,c in zip(scaled,aa))
        # These are actual projective generator coordinates, not scalar-only
        # intermediary formulas. Check them in the retained native100 field.
        for c in scaled:
            for x in c.values:B(GaussianMultivariateFraction(B.native,x.real,x.imag,x.den))
        aa=scaled;print('RATIONAL_NIL_MIXED_NORMALIZED_A_FRESH_PRODUCT_EXACT','seconds',time.monotonic()-start,flush=True)
    if label=='ann':z=nn[0][3];indices={'row':0,'column':3}
    elif label=='a':z=aa[0]+chart*aa[2]+chart*chart*aa[3];indices={'functional':[1,0,chart,chart*chart]}
    elif label=='pair':
        d=json.loads((ROOT/f'work/first_I_diagonal_remaining_rational_nil_mixed_chart{chart}_witnesses.json').read_text());p=[[element(c)for c in row]for row in d['pairing']];z=p[0][0]*p[1][1]-p[0][1]*p[1][0];indices={'rows':[0,1],'columns':[0,1]}
    else:
        def right(x):return[[total(RR[k][4*b+c]*x[c]for c in range(4))for b in range(4)]for k in range(6)]
        M=right(vp)
        if label=='right':A=M;size=3;colsets=[(0,2,3)]
        elif label=='second_normalized':
            # The other two columns are controlled by the exact opposite
            # nil/parent kernels. Four actual entries suffice for a lower bound.
            N=[[total(RR[k][4*b+c]*aa[c]for c in[0,2,3])for b in[2,3]]for k in range(6)];A=[[total(nn[j][k]*N[k][b]for k in range(6))for b in range(2)]for j in range(2)];size=2;colsets=[(0,1)]
        else:
            N=right(eplus if label=='canonical'else aa);A=[[total(row[k]*N[k][b]for k in range(6))for b in range(4)]for row in nn];size=2;colsets=list(itertools.combinations([0,2,3],2));assert label in['canonical','second']
        ff=Finite(G,2,628,1009,469)
        def value(c):return tuple(ff.base(x)for x in c.values)
        def finite_det(mat):
            if len(mat)==2:return tuple((x-y)%1009 for x,y in zip(ff.mul4(value(mat[0][0]),value(mat[1][1])),ff.mul4(value(mat[0][1]),value(mat[1][0]))))
            v=[0]*4
            for p in itertools.permutations(range(len(mat))):
                sgn=(-1)**sum(p[i]>p[j]for i in range(len(p))for j in range(i+1,len(p)));q=(1,0,0,0)
                for i in range(len(p)):q=ff.mul4(q,value(mat[i][p[i]]))
                v=[(x+sgn*y)%1009 for x,y in zip(v,q)]
            return tuple(v)
        def unit(v):return nmod_mat(list(map(list,zip(*[ff.mul4(v,tuple(int(i==j)for i in range(4)))for j in range(4)]))),1009).det()
        order=list(range(len(A)));order=order[chart%len(A):]+order[:chart%len(A)];choice=next(( (ix,jx)for ix in itertools.combinations(order,size)for jx in colsets if unit(finite_det([[A[i][j]for j in jx]for i in ix]))),None);assert choice;ix,jx=choice;mat=[[A[i][j]for j in jx]for i in ix];z=G.zero
        for p in itertools.permutations(range(size)):
            q=G.one
            for i in range(size):q*=mat[i][p[i]]
            z+=(-1)**sum(p[i]>p[j]for i in range(size)for j in range(i+1,size))*q
        indices={'rows':list(ix),'columns':list(jx)}
    print('RATIONAL_NIL_MIXED_ACTUAL_SCALAR_SELECTED',label,indices,'seconds',time.monotonic()-start,'scalar',K.max_degrees,flush=True);stage();out,scale=primitive(dict(enumerate(z.values)),K);zp=Element(G,[out[i]for i in range(4)]);assert zp*G(scale)==z;M=list(map(list,zip(*[(zp*b).values for b in G.basis])));print('RATIONAL_NIL_MIXED_MULTIPLICATION_MATRIX_READY',label,'seconds',time.monotonic()-start,'scalar',K.max_degrees,flush=True);stage();v=determinant(M,K);assert v;print('RATIONAL_NIL_MIXED_NORM_EXPANDED',label,'seconds',time.monotonic()-start,'scalar',K.max_degrees,flush=True);stage();records=[]
    # Keep polynomial Gaussian content factored. Expanding its square before
    # cancellation exceeded the retained100000term cap on a raw quotient.
    # This is an exact factored QQ norm, not an increased polynomial budget.
    vg=v.real.gcd(v.imag);sg=scale.real.gcd(scale.imag);vr,vi=v.real//vg,v.imag//vg;sr,si=scale.real//sg,scale.imag//sg
    assert vg*vr==v.real and vg*vi==v.imag and sg*sr==scale.real and sg*si==scale.imag
    for name,p,multiplicity in[('norm_QQ_primitive_numerator',vr*vr+vi*vi,1),('norm_Gaussian_content',vg,2),('norm_den',v.den,1),('common_scale_QQ_primitive_numerator',sr*sr+si*si,1),('common_scale_Gaussian_content',sg,2),('common_scale_den',scale.den,1)]:
        K.bound(GaussianMultivariateFraction(K.native,p,K.native.polynomial_zero,K.native.polynomial_one))
        if not p:records.append({'name':name,'zero':True});continue
        fac=p.factor();rebuild=K.native.polynomial_one*fac[0]
        for f,e in fac[1]:rebuild*=f**int(e)
        assert rebuild==p
        records.append({'name':name,'outer_multiplicity':multiplicity,'unit':str(fac[0]),'factors':[{'polynomial':str(f),'powers':int(e),'degrees':list(map(int,f.degrees())),'terms':len(f.to_dict())}for f,e in fac[1]]});print('RATIONAL_NIL_MIXED_FACTOR',label,name,[(x['degrees'],x['terms'],x['powers'])for x in records[-1]['factors']],flush=True);stage()
    report={'status':'EXACT_ACTUAL_MIXED_FOUR_DIMENSIONAL_MULTIPLICATION_NORM_ONLY_NO_CLOSED_COVER_CLAIM','label':label,'chart':chart,'indices':indices,'z':[encode(x)for x in z.values],'primitive_z':[encode(x)for x in zp.values],'primitive_scale':encode(scale),'norm4':encode(v),'multiplication_matrix':[[encode(c)for c in row]for row in M],'factorizations':records,'scalar_degrees':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-start};(ROOT/f'work/first_I_diagonal_remaining_rational_nil_mixed_{label}_chart{chart}_norm_probe.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print('RATIONAL_NIL_MIXED_NORM_PROBE_PASS',label,'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    import sys
    run(sys.argv[1]if len(sys.argv)>1 else 'ann',int(sys.argv[2])if len(sys.argv)>2 else 0)
