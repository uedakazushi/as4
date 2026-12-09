"""New factored scalar determinant for the secondary plane rank.

The raw and projectively normalized rational4 determinants timed out.
Here only four actual entries are formed, all scalar matrix rows/columns
are made primitive over the real coefficient ring, and the resulting
polynomial Gaussian4 determinant uses24 exact terms. No cap is raised:
actual a/a0 coordinates100/40000bits, scalar formulas1600/250000bits,
100000terms/1mproducts,120s stages/600s/2GiB.
"""
import itertools,json,resource,signal,time
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_remaining_rational_nil_mixed_tensor import construct
from first_I_diagonal_quadratic_mixed_basis import Algebra,Element
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT,archive


def run(rows=(0,1)):
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic();B,E,h,u,n,t,C,R,W,up,um,ep,em,a,ann,source=construct();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=Algebra(K,[[[lift(c)for c in row]for row in rows]for rows in E.table],[lift(c)for c in E.q]);cv=lambda c:Element(G,[lift(x)for x in c.values]);RR=[[cv(c)for c in row]for row in R];nn=[[cv(c)for c in row]for row in ann];aa=list(map(cv,a));total=lambda xs:sum(xs,G.zero)
    def decode(c):
        pol=lambda data:B.context.from_dict({tuple(m):fmpq(v)for m,v in data});actual=B(GaussianMultivariateFraction(B.native,pol(c['real']),pol(c['imag']),pol(c['den'])));return lift(actual)
    assert rows in[(0,1),(0,2),(1,2)];suffix=''if rows==(0,1)else '_rows'+''.join(map(str,rows));scaled=[Element(G,[decode(x)for x in c])for c in archive('research_inputs/first_I_diagonal_remaining_rational_nil_normalized_plane_candidate.json.gz')['a_scaled']];assert scaled[0]==G.one and not scaled[1]and all(aa[0]*b==c for b,c in zip(scaled,aa));stage();N=[[total(RR[k][4*b+c]*scaled[c]for c in[0,2,3])for b in[2,3]]for k in range(6)];A=[[total(nn[j][k]*N[k][b]for k in range(6))for b in range(2)]for j in rows];z=A[0][0]*A[1][1]-A[0][1]*A[1][0];out,zscale=primitive(dict(enumerate(z.values)),K);zp=Element(G,[out[j]for j in range(4)]);assert zp*G(zscale)==z;mat=list(map(list,zip(*[(zp*b).values for b in G.basis])));scales=[];print('SECOND_PLANE_FOUR_ORIGINAL_ENTRIES_AND_MULTIPLICATION_MATRIX','rows',rows,'seconds',time.monotonic()-start,'scalar',K.max_degrees,flush=True);stage()
    for direction in['row','column']:
        if direction=='column':mat=list(map(list,zip(*mat)))
        new=[]
        for row in mat:
            p,s=primitive(dict(enumerate(row)),K);new.append([p[j]for j in range(4)]);scales.append(s);assert all(p[j]*s==row[j]for j in range(4))
        mat=new
        if direction=='column':mat=list(map(list,zip(*mat)))
    assert all(c.den.is_one()for row in mat for c in row)
    prefix={'status':'EXACT_SECONDARY_RANK_MINOR_AND_PRIMITIVE_POLYNOMIAL_MULTIPLICATION_MATRIX_NORM_PENDING','source_rows':list(rows),'source_columns':[2,3],'normalized_generator':[ [encode(c)for c in x.values]for x in scaled],'z':[encode(c)for c in z.values],'z_primitive':[encode(c)for c in zp.values],'z_scale':encode(zscale),'matrix_row_column_scales':[encode(s)for s in scales],'polynomial_matrix':[[encode(c)for c in row]for row in mat]};(ROOT/f'work/first_I_diagonal_remaining_rational_nil_parent_rank_factored_norm{suffix}_prefix.json').write_text(json.dumps(prefix,indent=2)+'\n');print('SECOND_PLANE_PRIMITIVE_POLYNOMIAL_MATRIX_READY','degrees',[[[max(c.real.degrees()),max(c.imag.degrees())]for c in row]for row in mat],'seconds',time.monotonic()-start,flush=True);stage();v=K.zero
    for p in itertools.permutations(range(4)):
        term=K.one
        for i in range(4):term*=mat[i][p[i]]
        v+=(-1)**sum(p[i]>p[j]for i in range(4)for j in range(i+1,4))*term
    assert v and v.den.is_one();print('SECOND_PLANE_POLYNOMIAL_DETERMINANT_EXACT','seconds',time.monotonic()-start,'scalar',K.max_degrees,flush=True);stage();records=[]
    def factors(name,c):
        g=c.real.gcd(c.imag);re,im=c.real//g,c.imag//g
        for kind,p,power in[('Gaussian_content',g,2),('QQ_primitive',re*re+im*im,1),('denominator',c.den,1)]:
            assert p;K.bound(GaussianMultivariateFraction(K.native,p,K.native.polynomial_zero,K.native.polynomial_one));unit,ff=p.factor();q=K.native.polynomial_one*unit
            for f,e in ff:q*=f**int(e)
            assert q==p;records.append({'name':name,'part':kind,'outer_power':power,'unit':str(unit),'factors':[[str(f),int(e)]for f,e in ff]})
        print('SECOND_PLANE_EXACT_FACTORED_NORM_PIECE',name,'seconds',time.monotonic()-start,flush=True);stage()
    factors('polynomial_determinant',v);factors('source_z_scale',zscale)
    for j,s in enumerate(scales):factors(f'matrix_scale{j}',s)
    report={'status':'EXACT_SECONDARY_PLANE_RANK2_MINOR_FACTORED_QUARTIC_QQ_NORM_ONLY_NO_ALL_CLOSED_AS_CLAIM','prefix':prefix,'primitive_polynomial_determinant':encode(v),'norm4_identity':'Norm4(source rank2 minor) = z_scale^4 * product(eight matrix real row/column scales) * polynomial_determinant. Every factor is exact; no product expansion is required.','all_factorizations':records,'scalar_degrees':K.max_degrees,'scalar_products':K.multiplications,'seconds':time.monotonic()-start};(ROOT/f'work/first_I_diagonal_remaining_rational_nil_parent_rank_factored_norm{suffix}_probe.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    import sys
    run(tuple(map(int,sys.argv[1]))if len(sys.argv)>1 else(0,1))
