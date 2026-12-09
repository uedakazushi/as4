"""Eight actual source rank/pairing norms on an H0 residual-cubic chart."""
import itertools,json,signal,time
from flint import fmpq,fmpq_poly,nmod_mat
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_L_zero_remaining_cubic_tensor import Algebra,Element,det
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_diagonal_H_zero_remaining_Koszul_witnesses import run as original
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(chart=0,sign=1,model=0):
    start=time.monotonic();B,E,s,R,W,up,um,eu,em,a,ann,canon,L,pair,unit0,previous=original(chart,sign,model);signal.alarm(120);K=ScalarField(*B.parameters);lift=lambda c:K(GaussianMultivariateFraction(K.native,c.real,c.imag,c.den));G=Algebra(K,[lift(c)for c in E.q]);zero,one=G.zero,G.one;total=lambda xs:sum(xs,zero)
    def convert(c):return Element(G,[lift(x)for x in c.values])
    native=[R,W,up,um,eu,em,a,ann,canon,L,pair,E.q];R=[[convert(c)for c in row]for row in R];up,um,eu,em,a=[[convert(c)for c in v]for v in[up,um,eu,em,a]];ann=[[convert(c)for c in row]for row in ann];pair=[[convert(c)for c in row]for row in pair];records=[];D=fmpq_poly([1])
    def polynomial(q):
        d=q.to_dict();return fmpq_poly([d.get((j,),0)for j in range(max((m[0]for m in d),default=-1)+1)])
    def addpoly(q):
        nonlocal D
        if not q or q.degree()<=0:return
        q=q//q.gcd(q.derivative());q/=q.leading_coefficient();D=D*q//D.gcd(q);D/=D.leading_coefficient();assert D.degree()<=3200
    def norm(c):
        M=list(map(list,zip(*[(c*b).values for b in G.basis])));v=det(M,K);re,im,den=map(polynomial,[v.real,v.imag,v.den]);num=re*re+im*im;assert num and num.degree()<=3200;addpoly(num);addpoly(den);factors=num.factor()[1];prod=fmpq_poly([1])
        for f,e in factors:prod*=f**int(e)
        assert prod*num.leading_coefficient()/prod.leading_coefficient()==num
        return{'actual_cubic_multiplication_matrix':[[encode(x)for x in row]for row in M],'expanded_norm3':encode(v),'Gaussian_QQ_norm_numerator':list(map(str,num.coeffs())),'norm_denominator':list(map(str,den.coeffs())),'QQ_norm_factorization':[[list(map(str,q.coeffs())),int(e)]for q,e in factors]}
    def unit(label,c,indices):records.append({'label':label,'source_indices':indices,'source_scalar':[encode(x)for x in c.values],'norm':norm(c)});print('H0_CUBIC_SCALAR_NORM',model,chart,sign,label,'seconds',time.monotonic()-start,'scalar',K.max_degrees,flush=True)
    p=1009;im=469;sv=4
    def base(b):
        ev=lambda q:sum(int(a.numerator)%p*pow(int(a.denominator)%p,-1,p)*pow(sv,int(m[0]),p)for m,a in q.to_dict().items())%p
        d=ev(b.den);assert d;return(ev(b.real)+im*ev(b.imag))*pow(d,-1,p)%p
    def sample(c):return[base(x)for x in c.values]
    def isunit(c):return int(nmod_mat(list(map(list,zip(*[sample(c*b)for b in G.basis]))),p).det())
    # Actual six-relation independence is an additional norm; flattened
    # coefficient-vector independence is insufficient over a cubic algebra.
    qv=list(map(base,G.q));roots=[k for k in range(p)if not sum(c*pow(k,j,p)for j,c in enumerate(qv))%p];assert roots
    kr=roots[0];rv=[[sum(c*pow(kr,j,p)for j,c in enumerate(sample(x)))%p for x in row]for row in R];cols=[];rank=0
    order=list(range(16));offset=3*chart%16;order=order[offset:]+order[:offset]
    for j in order:
        nr=nmod_mat([[row[k]for k in cols+[j]]for row in rv],p).rank()
        if nr>rank:cols.append(j);rank=nr
        if rank==6:break
    assert rank==6
    def gaussdet(mat):
        mat=[r[:]for r in mat];out=one
        for j in range(len(mat)):
            k=next(i for i in range(j,len(mat))if isunit(mat[i][j]));mat[j],mat[k]=mat[k],mat[j]
            if k!=j:out=-out
            pivot=mat[j][j];out*=pivot
            for i in range(j+1,len(mat)):
                if mat[i][j]:c=mat[i][j]/pivot;mat[i]=[x-c*y for x,y in zip(mat[i],mat[j])]
        return out
    unit('six_original_relations',gaussdet([[row[j]for j in cols]for row in R]),{'rows':previous['source']['relation_row_selection_guide']['original_W_rows'],'word_columns':cols,'proper_guide':{'p':p,'s':sv,'i':im,'cubic_root':kr}})
    def select(M,r,label,colsets):
        order=list(range(len(M)));order=order[chart%len(M):]+order[:chart%len(M)]
        for rows in itertools.combinations(order,r):
            for cols in colsets:
                c=det([[M[i][j]for j in cols]for i in rows],G)
                if isunit(c):unit(label,c,{'rows':list(rows),'columns':list(cols)});return
        raise AssertionError(('no full cubic unit minor',label))
    right=[[total(R[k][4*b+c]*up[c]for c in range(4))for b in[0,2,3]]for k in range(6)];left=[[total(R[k][4*c+b]*up[c]for c in range(4))for b in[0,2,3]]for k in range(6)];select(right,3,'right_nil',[(0,1,2)]);select(left,3,'left_nil',[(0,1,2)]);free=next(j for j in range(6)if j not in previous['nil_rows']);unit('ann_basis',ann[0][free],{'coordinate':free});weights=previous['projective_scalar_normalizations'][0]['functional'];unit('a_independence',total(c*x for c,x in zip(weights,a)),{'functional':weights})
    for label,x in[('canonical',eu),('second',a)]:
        signal.alarm(120);extra=[[total(R[k][4*b+c]*x[c]for c in range(4))for b in range(4)]for k in range(6)];M=[r+e for r,e in zip(right,extra)];select(M,5,label+'_rank5',[(0,1,2,3+i,3+j)for i,j in itertools.combinations(list(range(4))[chart%4:]+list(range(4))[:chart%4],2)])
    unit('pairing',det(pair,G),{'rows':[0,1],'columns':[0,1]});poles=set()
    def walk(c):
        if hasattr(c,'raw'):q=polynomial(c.den);poles.add(tuple(map(str,q.coeffs())));addpoly(q)
        elif hasattr(c,'values'):
            for x in c.values:walk(x)
        elif isinstance(c,(list,tuple)):
            for x in c:walk(x)
    walk(native)
    # The returned cubic coordinates and tensor are the final model. Prefix
    # scalar elimination poles are not silently declared units on this chart.
    def encoded_walk(c):
        if isinstance(c,dict):
            if all(k in c for k in ['real','imag','den']):
                d={tuple(m):fmpq(x)for m,x in c['den']};q=fmpq_poly([d.get((j,),0)for j in range(max((m[0]for m in d),default=-1)+1)]);poles.add(tuple(map(str,q.coeffs())));addpoly(q)
            else:
                for v in c.values():encoded_walk(v)
        elif isinstance(c,list):
            for v in c:encoded_walk(v)
    encoded_walk({k:v for k,v in previous['source'].items()if k!='previous'});x=fmpq_poly([0,1]);allowed=x*(x-1)*(x+1)*(x+3)*(x*x+3*x+4)*(x*x+1);addpoly(allowed)
    r={'status':'EXACT_H_ZERO_REMAINING_EIGHT_SOURCE_NORMS_AND_FINAL_MODEL_POLES','chart':chart,'sign':sign,'model':model,'original_witnesses':previous,'all8_rank_norms':records,'all_native_poles':[list(q)for q in sorted(poles)],'D':list(map(str,D.coeffs())),'Ddegree':D.degree(),'allowed':list(map(str,allowed.coeffs())),'native_coordinate_max_degree':B.max_degrees,'scalar_max_degree':K.max_degrees,'scalar_products':K.multiplications};signal.alarm(0);(ROOT/f'work/first_I_diagonal_H_zero_remaining_model{model}_chart{chart}_sign{sign}_norms.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],model,chart,sign,'Ddegree',D.degree(),'seconds',time.monotonic()-start,flush=True);return r


if __name__=='__main__':
    import sys
    run(int(sys.argv[1])if len(sys.argv)>1 else 0,int(sys.argv[2])if len(sys.argv)>2 else 1,int(sys.argv[3])if len(sys.argv)>3 else 0)
