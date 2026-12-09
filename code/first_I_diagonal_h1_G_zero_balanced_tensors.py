"""Actual G0 h1 tensors after the invertible balanced generator change.

Gdiag=(1,1/t,1,t),t^2=T eliminates the square root ofT from every
coefficient.Termwise parity and all original conics/cyclic coefficients
are checked.120s/2GiB,field100/40000bits/1m products unchanged.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_diagonal_h1_polynomial_plane import frame
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive


def construct(mode='Punit'):
    assert mode in('Punit','Pzero');start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));rs=sp.Symbol('r');B=Field(rs);r=B(rs);n=(r*r+1)/(2*r);T=(r-3)**2/2;D=r*r-6*r+1;delta=-(3*r-1)*(r-3)*D;F=NativeQuadraticFunctionField(B,D);E=NativeQuadraticFunctionField(F,F(delta if mode=='Punit'else 1));eb=lambda c:NativeQuadraticFraction(E,F(B(c)),F.zero);rb=eb(r);nn=eb(n);TT=eb(T);one,zero=E.one,E.zero;zeta=NativeQuadraticFraction(E,F.generator,F.zero);eta=zeta/(rb-3);rho=E.generator;kbar=-(3*rb-1)*(rb*rb-6*rb+1)/(2*rb*(rb-3));theta=rho/((rb-3)*(rb+1))if mode=='Punit'else zero
    if mode=='Pzero':kbar=-kbar
    cbar=-(3*rb-1)*(rb*rb-6*rb+1)/(8*rb*rb);ee=(rb+1)/(4*rb);S=(theta-one)/2;Fc=one;W=2*(nn-2)*S-cbar+ee*kbar;bweights=[0,1,0,1,1,0,1,0,1,0,0,1];fw=[1,1,0,1,0,0,1,0,1,1,0,1];data=frame()
    def top_poly(lit,weight):
        out=zero
        for m,c in lit:
            ex=int(m[1]+m[2]+m[4]-weight);assert ex>=0 and ex%2==0,'exact balanced top parity';out+=eb(sp.Rational(c))*nn**int(m[0])*TT**(ex//2)*S**int(m[2])*Fc**int(m[3])*W**int(m[4])
        return out
    den=top_poly(data['common_denominator'],0);v=[top_poly(lit,w)/den for lit,w in zip(data['top_coordinate_numerators'],bweights)];assert v[4]==S and v[5]==one and v[11]==W;old=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz');conic_terms=0
    for literal in old['source_conics']:
        value=zero
        for m,cs in literal:
            for (a,b),c in cs:
                ex=int(b+m[0]+m[2]);assert ex%2==0,'exact balanced conic parity';value+=eb(sp.Rational(c))*nn**int(a)*TT**(ex//2)*S**int(m[0])*Fc**int(m[1])*W**int(m[2]);conic_terms+=1
        assert not value
    src=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for _ in range(12)];source_terms=0
    for(i,j),row in zip(itertools.combinations(range(12),2),src['global_kernel_numerator']):
        out=zero
        for k,text in enumerate(row):
            for m,c in fmpq_mpoly(text,pc).to_dict().items():
                ex=int(m[2])+bweights[k]+fw[i]+fw[j];assert ex%2==0,'exact balanced original kernel parity';out+=eb(sp.Rational(str(c)))*nn**int(m[0]+m[1])*TT**(ex//2)*v[k];source_terms+=1
        C[i][j]=out;C[j][i]=-out
    ff=[[zero]*16 for _ in range(12)];ii=eb(sp.I);specs=[[(1,one/(2*TT)),(4,one/(2*TT))],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,TT),(2,-one/2),(8,-one/2)],[(5,one/TT),(10,one),(0,nn),(2,nn/2),(8,nn/2),(6,one/2),(9,one/2)]]
    for j,row in enumerate(specs):
        for k,c in row:ff[j][k]=c
    for j,(a,b)in enumerate(itertools.combinations(range(4),2),6):c=ii/TT if j in(6,9)else ii;ff[j][4*a+b]=c;ff[j][4*b+a]=-c
    FC=[[sum((ff[j][word]*C[j][k]for j in range(12)if ff[j][word]),zero)for k in range(12)]for word in range(16)];R=[[FC[word][j]for word in range(16)]for j in range(6)];tensor=[[sum((FC[a][j]*ff[j][b]for j in range(12)if ff[j][b]),zero)for b in range(16)]for a in range(16)];co=lambda w:tensor[4*w[0]+w[1]][4*w[2]+w[3]];assert all(co(w)==ii*co(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4))
    @functools.cache
    def pf(ids):
        if not ids:return one
        return sum(((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    P=pf(tuple(range(6)));report={'status':'EXACT_G0_BALANCED_ORIGINAL_TENSOR_NO_AS_CLAIM','mode':mode,'physical_generator_change':'diag(1,1/t,1,t),t^2=T','n':'(r^2+1)/(2r)','T':'(r-3)^2/2','nil':'eta=zeta/(r-3),zeta^2=r^2-6r+1','effective_nil_parent_vectors':'vpm=(0,1,(-1+/-eta)/2,0),epm=(1,0,1-n,(1+/-eta)/2)','all_termwise_parities_checked':{'original_kernel_terms':source_terms,'conic_terms':conic_terms},'all_original_conics_and_256_cyclic_components_exact':True,'P':encode(P),'native_max_degree':B.max_degrees,'native_products':B.multiplications};(ROOT/f'work/first_I_diagonal_h1_G_zero_{mode}_balanced_tensor_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],mode,'Pnonzero',bool(P),'degrees',B.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,F,E,r,one,nn,eta,rho,v,C,tensor,R,P,report


if __name__=='__main__':
    import sys
    construct(sys.argv[1]if len(sys.argv)>1 else'Punit')
