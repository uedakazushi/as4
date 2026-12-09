"""Actual rational Pzero points on L0/M0, full flattening relation basis.

Pzero does not by itself imply NONAS.120s/2GiB stages,coordinate100degree,
40000bits/100000terms/1m products;no first-six-column relation assumption.
"""
import functools,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_bounded_gaussian import Field
from first_I_reflected_regular_points import ROOT,archive
from first_I_primitive_tower_rows import encode


def rref(A,B):
    M=[r[:]for r in A];order=list(range(len(M)));pivs=[];pivot_values=[];r=0
    for j in range(len(M[0])):
        k=next((k for k in range(r,len(M))if M[k][j]),None)
        if k is None:continue
        M[r],M[k]=M[k],M[r];order[r],order[k]=order[k],order[r];a=M[r][j];pivot_values.append(a);M[r]=[x/a for x in M[r]]
        for k in range(len(M)):
            if k!=r and M[k][j]:a=M[k][j];M[k]=[x-a*y for x,y in zip(M[k],M[r])]
        pivs.append(j);r+=1
        if r==len(M):break
    assert all(not any(row)for row in M[r:]);return M[:r],pivs,order[:r],pivot_values


def construct(mode='L'):
    assert mode in('L','M','Lh1');start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));us=sp.Symbol('u');B=Field(us);u=B(us);t=u+1/u;T=t*t
    if mode=='L':h=u*u;n=T-1;S=-1/u;F=B.one;U=(2*u**4+u*u-1)/(2*u**5)
    elif mode=='M':h=u;n=t+1;S=B(-1);F=B.one;U=(u*u+2*u-1)/(2*u*u)
    else:h=B.one;n=T-1;S=-1/u;F=B.one;kap=t*(T-4);cc=t*(T-4)**2/4;ee=T/4;U=2*(n-2)*S-cc+ee*kap
    zero,one=B.zero,B.one;old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');values=[h,t,S,F,U]
    if mode=='Lh1':old=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz');values=[n,t,S,F,U]
    def ev(lit):
        out=zero
        for m,c in lit:
            a=B(sp.Rational(c))
            for v,e in zip(values,m):
                if e:a*=v**e
            out+=a
        return out
    for q in old['source_conics'if mode=='Lh1'else'source_conics_after_exact_content_divisions']:
        assert not sum((sum((B(sp.Rational(c))*values[0]**a*t**b for(a,b),c in co),zero)*S**m[0]*F**m[1]*U**m[2]for m,co in q),zero)
    if mode!='Lh1':assert not((h-1)**2*(h+1)*S+h*h*t*F-2*h*h*U)
    frame=old['original_polynomial_plane'if mode=='Lh1'else'pole_free_original_marker_plane'];den=ev(frame['common_denominator']);v=[ev(c)/den for c in frame['top_coordinate_numerators']];D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for _ in range(12)]
    def parameter(text):return sum((B(sp.Rational(str(c)))*n**int(m[0]+m[1])*t**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero)
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=sum((parameter(text)*a for text,a in zip(row,v)),zero);C[j][i]=-C[i][j]
    ff=[[zero]*16 for _ in range(12)];ii=B(sp.I);specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,n),(2,n/2),(8,n/2),(6,t/2),(9,t/2)]]
    for i,row in enumerate(specs):
        for j,c in row:ff[i][j]=c
    for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):ff[i][4*a+b]=ii;ff[i][4*b+a]=-ii
    FC=[[sum((ff[r][word]*C[r][j]for r in range(12)if ff[r][word]),zero)for j in range(12)]for word in range(16)];W=[[sum((FC[a][r]*ff[r][b]for r in range(12)if ff[r][b]),zero)for b in range(16)]for a in range(16)]
    co=lambda w:W[4*w[0]+w[1]][4*w[2]+w[3]];assert all(co(w)==ii*co(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4))
    @functools.cache
    def pf(ids):
        if not ids:return one
        return sum(((-1 if j%2==0 else 1)*C[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),zero)
    P=pf(tuple(range(6)));assert not P;cr,cp,ci,cv=rref(C,B);sr,spiv,si,sv=rref(C[:6],B);R=[[FC[word][j]for word in range(16)]for j in cp];wr,wp,wi,wv=rref(W,B);assert len(cr)==len(wr);assert len(rref(R,B)[0])==len(cr)
    report={'status':'EXACT_ORIGINAL_RATIONAL_PZERO_TENSOR_RANKS_ONLY_NO_AS_INFERENCE','mode':mode,'top':[encode(a)for a in v],'Pzero_exact':True,'full_C_rank':len(cr),'symmetric_projection_rank':len(sr),'commutator_dimension_if_rank6':6-len(sr)if len(cr)==6 else None,'actual_relation_basis_columns_from_full_C':cp,'C_rref':[[encode(c)for c in row]for row in cr],'C_pivot_rows':ci,'C_pivot_values':[encode(c)for c in cv],'symmetric_rref':[[encode(c)for c in row]for row in sr],'symmetric_pivot_rows':si,'symmetric_pivot_columns':spiv,'symmetric_pivot_values':[encode(c)for c in sv],'actual_independent_relations':[[encode(c)for c in row]for row in R],'all256_cyclic_coefficients_exact':True,'base_max_degrees':B.max_degrees,'base_products':B.multiplications};(ROOT/f'work/first_I_diagonal_{mode}_zero_Pzero_tensor.json').write_text(json.dumps(report,indent=2)+'\n');print(mode,'fullrank',len(cr),'symrank',len(sr),'commutator',report['commutator_dimension_if_rank6'],'degrees',B.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,u,h,t,n,v,C,R,W,report


if __name__=='__main__':
    import sys
    construct(sys.argv[1]if len(sys.argv)>1 else'L')
