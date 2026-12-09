"""Exact norm support and complete positive residue-rank covers on the third component.

Characteristic-zero upper ranks and containments are supplied by the pinned
parent proof. Finite arithmetic below is used only for nonzero resultants.
"""
from pathlib import Path
import json,time,functools,itertools
import sympy as S
from flint import nmod_poly,fmpq_mpoly,fmpq_mpoly_ctx,fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction,NativeQuadraticFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree2_Koszul import decode,encode
PRIME=65537
CTX=fmpq_mpoly_ctx.get(('u',))

def qqpoly(text):
    d=fmpq_mpoly(text.replace('x','u'),CTX).to_dict()
    return fmpq_poly([d.get((i,),0)for i in range(max((m[0]for m in d),default=0)+1)])

def leafpoly(value):
    d=value.to_dict()
    return fmpq_poly([d.get((i,),0)for i in range(max((m[0]for m in d),default=0)+1)])

def modular(p):
    return nmod_poly([int(c.numerator)*pow(int(c.denominator),-1,PRIME)%PRIME for c in p],PRIME)

def supported(p,D):
    assert p, 'zero polynomial cannot be a unit'
    while p.degree()>0:
        g=p.gcd(D)
        assert g.degree()>0, ('factor outside stated localization',str(p))
        p=p//g

def complete_norm(value):
    n=full_norm(value)
    nr=n.real*n.real+n.imag*n.imag
    nd=n.den*n.den
    g=nr.gcd(nd)
    return leafpoly(nr//g),leafpoly(nd//g)

def determinant(rows,zero):
    n=len(rows)
    assert n and all(len(row)==n for row in rows)
    @functools.cache
    def sub(rr,cc):
        if len(rr)==1:return rows[rr[0]][cc[0]]
        if len(rr)==2:
            i,j=rr;a,b=cc
            return rows[i][a]*rows[j][b]-rows[i][b]*rows[j][a]
        pos=min(range(len(rr)),key=lambda k:sum(bool(rows[rr[k]][j])for j in cc))
        i=rr[pos];rest=rr[:pos]+rr[pos+1:]
        return sum(((-1)**(pos+k)*rows[i][j]*sub(rest,cc[:k]+cc[k+1:])
                    for k,j in enumerate(cc)if rows[i][j]),zero)
    return sub(tuple(range(n)),tuple(range(n)))

def matrix_factory(R,W,points,Q,ref):
    zero=Q.zero
    eye=[[Q(int(i==j))for j in range(4)]for i in range(4)]
    def mul(a,b):
        return [sum((R[4*i+j][k]*a[i]*b[j]for i in range(4)for j in range(4)),zero)for k in range(6)]
    @functools.cache
    def left(j):return [mul(w,points[j])for w in eye]
    def matrix(label):
        if label.startswith('point_left_'):return left(int(label.split('_')[-1]))
        if label.startswith('point_right_'):return [mul(points[int(label.split('_')[-1])],w)for w in eye]
        if label.startswith('distinct_points_'):
            a,b=map(int,label.split('_')[-2:]);return [points[a],points[b]]
        if label.startswith('ideal_'):
            ids=ref['ideal_point_subsets'][label.split('_')[1]]
            return [points[j]for j in ids]if label.endswith('degree1')else[v for j in ids for v in left(j)]
        if label=='source_relation_columns':return R
        if label=='outer_first_flattening':return [[W[64*i+j]for j in range(64)]for i in range(4)]
        if label=='outer_second_flattening':return [[W[16*i+j]for j in range(16)]for i in range(16)]
        if label=='outer_top':return [W]
        raise ValueError(label)
    return matrix

def selected_matrix(matrix,w):
    if 'rows'in w:return [[matrix[i][j]for j in w['columns']]for i in w['rows']]
    assert w['label']=='outer_top'
    return [[matrix[0][w['word']]]]

def factorization_check(p,factors):
    product=fmpq_poly([1])
    for text,e in factors:
        assert isinstance(e,int)and e>0
        product*=qqpoly(text)**e
    assert p==product*(p.leading_coefficient()/product.leading_coefficient())

class Ring:
 def __init__(self,mod):self.mod=mod;self.zero=Elt(self,nmod_poly([],PRIME));self.one=Elt(self,nmod_poly([1],PRIME))
 def __call__(self,v):
  if isinstance(v,Elt):assert v.F is self;return v
  return Elt(self,nmod_poly([int(v)%PRIME],PRIME))
class Elt:
 def __init__(self,F,v):self.F=F;self.v=v%F.mod
 def __bool__(self):return bool(self.v)
 def __eq__(self,w):return self.v==self.F(w).v
 def __neg__(self):return Elt(self.F,-self.v)
 def __add__(self,w):return Elt(self.F,self.v+self.F(w).v)
 __radd__=__add__
 def __sub__(self,w):return self+-self.F(w)
 def __rsub__(self,w):return self.F(w)+-self
 def __mul__(self,w):return Elt(self.F,self.v*self.F(w).v)
 __rmul__=__mul__
 def __truediv__(self,w):
  w=self.F(w);g,s,t=w.v.xgcd(self.F.mod);assert g.degree()==0 and g[0];return Elt(self.F,self.v*s/int(g[0]))
 def __rtruediv__(self,w):return self.F(w)/self
 def __pow__(self,n):
  if n<0:return(self.F.one/self)**(-n)
  a=self.F.one;b=self
  while n:
   if n&1:a*=b
   b*=b;n//=2
  return a

def verify_degree40_open(root,literals,parent_literals,ref):
    st=time.monotonic()
    factors=[qqpoly(s)for s in literals['degree40_factors']]
    assert len(factors)==13
    D=fmpq_poly([1])
    for p in factors:D*=p
    assert D.degree()==40 and D.gcd(D.derivative()).degree()==0
    extras=[qqpoly(row['factor'])for row in literals['extra_covers'].values()]
    X=fmpq_poly([1])
    for p in extras:X*=p
    assert len(extras)==8 and X.degree()==342 and X.gcd(X.derivative()).degree()==0 and X.gcd(D).degree()==0
    src=construct_third_model(root)
    B,K,E,F,W,R=[src[k]for k in ['B','K','E','F','W','R']]
    assert E.square==decode(parent_literals['s_square'],K) and F.square==decode(parent_literals['f_square'],E)
    Q=IteratedQuadraticAlgebra(F,decode(parent_literals['aux_square'],F))
    points=[[Q.zero,Q.one,Q(F(S.I)),Q.zero],[Q.zero,Q.one,-Q(F(S.I)),Q.zero]]+[
        [decode(v,Q)for v in row]for row in parent_literals['four_cycle_points']]
    denoms=set()
    def regular(v):
        if isinstance(v,GaussianMultivariateFraction):
            supported(leafpoly(v.den),D);denoms.add(str(v.den))
        else:regular(v.a);regular(v.b)
    for v in W:regular(v)
    for row in R:
        for v in row:regular(v)
    for row in points:
        for v in row:regular(v)
    for v in [E.square,F.square,Q.square,src['qnorm']]:
        regular(v);a,b=complete_norm(v);supported(a,D);supported(b,D)
    # Determinant of multiplication by a+h*b+h²*c in h³=u.
    u=fmpq_poly([0,1])
    hctx=fmpq_mpoly_ctx.get(('h',))
    def hpoly(s):
        d=fmpq_mpoly(s,hctx).to_dict()
        return fmpq_poly([d.get((i,),0)for i in range(max((m[0]for m in d),default=0)+1)])
    def cubic_norm(p):
        a,b,c=[fmpq_poly([p[3*i+j]for i in range(max(0,(p.degree()-j)//3+1))])for j in range(3)]
        n=a**3+u*b**3+u*u*c**3-3*u*a*b*c
        assert n
        supported(n,D)
        return n
    for s in src['original_h_denominators']:cubic_norm(hpoly(s))
    P=src['original_P_recursive_norm'];assert P['imag']=='0'
    cubic_norm(hpoly(P['real']));cubic_norm(hpoly(P['den']))
    matrix=matrix_factory([[Q(v)for v in row]for row in R],[Q(v)for v in W],points,Q,ref)
    norms=literals['selected_norms']
    assert len(norms)==53
    for label,row in norms.items():
        assert not label.startswith(('pair_','fixed_left_kernel'))
        v=determinant(selected_matrix(matrix(label),row['minor']),Q.zero)
        a,b=complete_norm(v)
        assert a==qqpoly(row['num']) and b==qqpoly(row['den']),('EXACT_NORM_MISMATCH',label)
        factorization_check(a,row['num_factors']);factorization_check(b,row['den_factors'])
        supported(a,D*X);supported(b,D)
        cv=lambda v:int(v.numerator)*pow(int(v.denominator),-1,PRIME)%PRIME
        assert cv(a(63))*pow(cv(b(63)),-1,PRIME)%PRIME==row['minor']['full32_norm_mod_p']
        print('PASS_FRESH_EXACT53_NORM_AND_SUPPORT',label,time.monotonic()-st,flush=True)
    # The proof needs the full32 norm. Keep i,r,Y,eta,T unsplit.
    covers=literals['extra_covers'];unit_count=0
    assert S.isprime(PRIME)
    for key,record in covers.items():
        factor=qqpoly(record['factor']);mod=modular(factor)
        assert mod.degree()==factor.degree()
        mod=mod/mod.leading_coefficient();A=Ring(mod);Ai=IteratedQuadraticAlgebra(A,-1);Kr=IteratedQuadraticAlgebra(Ai,2)
        @functools.cache
        def basepoly(s):return Elt(A,modular(qqpoly(s)))
        def dec(v,Tower):
            if isinstance(v,dict):
                assert Tower is Ai
                return (Ai(basepoly(v['real']))+Ai.generator*Ai(basepoly(v['imag'])))/Ai(basepoly(v['den']))
            return NativeQuadraticFraction(Tower,dec(v[0],Tower.base),dec(v[1],Tower.base))
        Er=IteratedQuadraticAlgebra(Kr,dec(parent_literals['s_square'],Kr))
        Fr=IteratedQuadraticAlgebra(Er,dec(parent_literals['f_square'],Er))
        Qr=IteratedQuadraticAlgebra(Fr,dec(parent_literals['aux_square'],Fr))
        def norm(v):
            while isinstance(v,NativeQuadraticFraction):v=v.norm()
            return v.v
        for v in [Qr(Er.square),Qr(Fr.square),Qr(Qr.square)]:assert norm(v).gcd(mod).degree()==0
        RR=[[Qr(dec(encode(v),Fr))for v in row]for row in R]
        WW=[Qr(dec(encode(v),Fr))for v in W];ii=Qr(Ai.generator)
        pp=[[Qr.zero,Qr.one,ii,Qr.zero],[Qr.zero,Qr.one,-ii,Qr.zero]]+[
            [dec(v,Qr)for v in row]for row in parent_literals['four_cycle_points']]
        mf=matrix_factory(RR,WW,pp,Qr,ref)
        bad={label for label,row in norms.items()if qqpoly(row['num']).gcd(factor).degree()>0}
        assert bad==set(record['covers'])
        for label,w in record['covers'].items():
            rows=mf(label);nr,nc=len(rows),len(rows[0]);rank=w['rank'];left=w['left_integer_compression'];right=w['right_integer_compression']
            assert len(left)==rank and all(len(row)==nr for row in left)
            assert len(right)==nc and all(len(row)==rank for row in right)
            assert all(isinstance(v,int)for row in left+right for v in row)
            temp=[[sum((c*rows[a][j]for a,c in enumerate(row)if c),Qr.zero)for j in range(nc)]for row in left]
            compressed=[[sum((temp[i][j]*right[j][k]for j in range(nc)if right[j][k]),Qr.zero)for k in range(rank)]for i in range(rank)]
            n=norm(determinant(compressed,Qr.zero))
            assert n==nmod_poly(w['norm_remainder_mod_p'],PRIME)
            s=nmod_poly(w['bezout_norm'],PRIME);t=nmod_poly(w['bezout_modulus'],PRIME)
            assert s*n+t*mod==nmod_poly([1],PRIME)
            expected=len(norms[label]['minor']['rows'])if 'rows'in norms[label]['minor']else 1
            assert rank==expected
            unit_count+=1
            print('PASS_COMPLETE32_RESIDUE_UNIT_COVER',key,label,time.monotonic()-st,flush=True)
    assert unit_count==28
    return {'status':'PASS_THIRD_EXPLICIT_DEGREE40_OPEN_AND_ALL_EIGHT_EXTRA_FACTOR_COVERS',
        'D_degree':40,'D_squarefree':True,'D_factor_count':13,'D_factors':literals['degree40_factors'],
        'source_and_point_typed_leaf_denominators_supported_on_D':len(denoms),
        'original_h_projection_norms_original_P_and_qnorm_supported_on_D':True,
        'fresh_exact_selected_full32_norms':53,'extra_factor_count':8,'extra_total_degree':342,
        'positive_residue_unit_compressions':28,'all_extra_factors_and_all32_conjugates_covered':True,
        'finite_field_zero_never_used_for_char0_upper_rank_or_containment':True,
        'generic_upper_rank_and_colon_containment_extended_by_written_constant_rank_proof':True,
        'all_closed_D_nonzero_Koszul_AS_both_r_both_Nak_all_branches':True,
        'D_roots_or_infinite_parameter_classified':False,'third_closed_isomorphism_or_candidate_exhaustion':False,
        'full_AS4_classification':False,'seconds':time.monotonic()-st}
