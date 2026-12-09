"""Positive polynomial rank reduction after two bounded RF stops.

No field coordinate exceeds100degree/40000bits. Before returning a row to
that domain, exact scalar cross products use the retained1600degree domain
and common polynomial content is divided with all products checked.
120s/2GiB,1m scalar products;no cap is increased and no finite-zero inference.
"""
import json,resource,signal,time
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Element
from first_I_diagonal_h1_G_zero_balanced_tensors import construct
from first_I_diagonal_LM_zero_Pzero_tensor import rref
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,F,E,r,one,n,eta,rho,v,C,W,R,P,source=construct('Pzero');assert all(not c.a.b and not c.b for row in W for c in row);W=[[c.a.a for c in row]for row in W];wr,wp,wi,wv=rref(W,B);assert len(wr)==6;M=[];scales=[];rels=[];trace=[];products=0;maxscalar=0;maxreturned=0
    def eraw(c):return{key:[[list(map(int,m)),str(v)]for m,v in sorted(p.to_dict().items())]for key,p in[('real',c.real),('imag',c.imag),('den',c.den)]}
    def scalar_bound(c):
        nonlocal maxscalar
        for p in[c.real,c.imag,c.den]:
            dd=p.to_dict();assert len(dd)<=100000
            for d in p.degrees():maxscalar=max(maxscalar,int(d));assert d<=1600
            assert all(abs(int(v.numerator)).bit_length()<=250000 and int(v.denominator).bit_length()<=250000 for v in dd.values())
        return c
    def mul(a,b):
        nonlocal products
        products+=1;assert products<=1000000;return scalar_bound(a*b)
    def primraw(row):
        nonlocal maxreturned
        out={j:c for j,c in row.items()if c};assert all(c.den.degrees()==(0,)for c in out.values());g=B.context.constant(0)
        for c in out.values():
            for q in[c.real,c.imag]:g=g.gcd(q)
        assert g;gg=GaussianMultivariateFraction(B.native,g,B.context.constant(0),B.context.constant(1));new={}
        for j,c in out.items():
            re,im=c.real//g,c.imag//g;assert re*g==c.real and im*g==c.imag;cc=GaussianMultivariateFraction(B.native,re,im,c.den);assert gg*cc==c;new[j]=Element(B,cc)
            for q in[re,im]:maxreturned=max(maxreturned,max(map(int,q.degrees())))
        return new,gg
    for ix in wi:
        row,scale=primitive(dict(enumerate(W[ix])),B);rel=[row[j]for j in range(16)];assert all(c==scale*a for c,a in zip(W[ix],rel));rels.append(rel);scales.append(scale)
        for j in range(4):
            M.extend([{16*j+k:c for k,c in enumerate(rel)if c},{4*k+j:c for k,c in enumerate(rel)if c}])
    active=list(range(len(M)));cols=set(range(64));pivots=[]
    while active:
        nonzero=[i for i in active if M[i]]
        if not nonzero:break
        counts={j:sum(j in M[i]for i in nonzero)for j in cols};choices=[]
        for i in nonzero:
            for j,c in M[i].items():
                if j in cols:choices.append((max(max(c.real.degrees()),max(c.imag.degrees())),(len(M[i])-1)*(counts[j]-1),len(M[i])+counts[j],i,j))
        assert choices;*cost,i,j=min(choices);pivot=M[i][j];pivots.append({'row':i,'column':j,'value':encode(pivot)});affected=[k for k in active if k!=i and j in M[k]]
        for k in affected:
            a=M[k][j];keys=set(M[k])|set(M[i]);raw={ell:scalar_bound(mul(pivot.raw,M[k].get(ell,B.zero).raw)-mul(a.raw,M[i].get(ell,B.zero).raw))for ell in keys};assert not raw[j];raw.pop(j)
            if any(raw.values()):M[k],g=primraw(raw)
            else:M[k]={};g=B.native.one
            trace.append({'pivot_row':i,'pivot_column':j,'changed_row':k,'old_pivot_column_value':encode(a),'exact_divided_common_polynomial':eraw(g)})
        active.remove(i);cols.remove(j)
        if len(pivots)%10==0:print('G_ZERO_POLYNOMIAL_RANK_PIVOTS',len(pivots),'remaining',len(active),'maxscalar',maxscalar,'maxreturned',maxreturned,'seconds',time.monotonic()-start,flush=True)
    assert all(not M[i]for i in active);out={'status':'EXACT_G_ZERO_PZERO_FULL_CUBIC_RANK_BY_PRIMITIVE_POLYNOMIAL_ROW_OPERATIONS','source':source,'actual_full_W_row_basis':wi,'original_W_rank6_rref':[[encode(c)for c in row]for row in wr],'primitive_relations':[[encode(c)for c in row]for row in rels],'row_scalars':[encode(c)for c in scales],'rank':len(pivots),'generic_A3_dimension':64-len(pivots),'positive_pivot_trace':pivots,'all_exact_cross_product_and_division_steps':trace,'remaining_zero_rows':active,'scalar_products':products,'max_scalar_intermediate_degree':maxscalar,'max_returned_coordinate_degree':maxreturned,'original_B_coordinate_max':B.max_degrees};(ROOT/'work/first_I_diagonal_G_zero_Pzero_polynomial_rank.json').write_text(json.dumps(out,indent=2)+'\n');signal.alarm(0);print('G_ZERO_POLYNOMIAL_EXACT_RANK',len(pivots),'A3',64-len(pivots),'scalar',maxscalar,'returned',maxreturned,'seconds',time.monotonic()-start,flush=True);return out


if __name__=='__main__':run()
