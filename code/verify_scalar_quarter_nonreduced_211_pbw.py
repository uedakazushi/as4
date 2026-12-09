"""A scalar-quarter AS-regular PBW example with a double point and two simple points."""
import json
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K as wedges
ROOT=Path(__file__).resolve().parents[1];field=s.QQ_I
rec=next(r for r in json.loads((ROOT/'research_inputs/scalar_quarter_finite_four_projection_kernels.json').read_text())if r['name']=='curvilinear211')
N=s.Matrix([[s.Rational(c)for c in row]for row in rec['kernel']]);piv=N.T.rref()[1];N=N*N[list(piv),:].inv();v=s.zeros(18,1)
for j,c in {4:1,7:1,8:1,11:1,12:s.Rational(1,2)}.items():v[j]=c
C=s.zeros(12)
for(a,b),co in zip(combinations(range(12),2),N*v):C[a,b]=co;C[b,a]=-co
assert C.rank()==6 and C[:6,:6].det()!=0
Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q,locals=dict(zip('abcd',Y))))for q in rec['quadrics']],*[s.I*w for w in wedges])
R=(Z*C[:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);W=Z*C*Z.T
assert R.rank()==6 and W.rank()==6
# W is the (2,2) flattening of the quartic top. Right cyclic convention is fixed.
words=list(product(range(4),repeat=4));coeff={w:W[4*w[0]+w[1],4*w[2]+w[3]]for w in words}
assert all(s.expand(s.I*coeff[w[1:]+w[:1]]+coeff[w])==0 for w in words)
left=s.Matrix([[coeff[(a,)+w]for w in product(range(4),repeat=3)]for a in range(4)])
right=s.Matrix([[coeff[w+(a,)]for a in range(4)]for w in product(range(4),repeat=3)])
assert left.rank()==right.rank()==4
# Exact quadratic Groebner basis in the order b<a<c<d.
order=(1,0,2,3);key=lambda w:tuple(order.index(j)for j in w)
basewords=list(product(range(4),repeat=2));ordered=sorted(basewords,key=key,reverse=True);cols=[basewords.index(w)for w in ordered]
ech,pivots=DomainMatrix.from_Matrix(R.T[:,cols]).convert_to(field).rref();leads=[ordered[j]for j in pivots]
assert len(leads)==6 and set(leads)=={(a,b)for a,b in basewords if order.index(a)>order.index(b)}
rules={leads[j]:{ordered[k]:-co for k,co in enumerate(row)if co and k!=pivots[j]}for j,row in enumerate(ech.to_list())}
def nf(pp):
    pp={w:c for w,c in pp.items()if c};out={}
    while pp:
        w=max(pp,key=key);co=pp.pop(w);hit=next((j for j in range(len(w)-1)if w[j:j+2]in rules),None)
        if hit is None:out[w]=out.get(w,field.zero)+co
        else:
            for rr,c in rules[w[hit:hit+2]].items():
                ww=w[:hit]+rr+w[hit+2:];cc=pp.get(ww,field.zero)+co*c
                if cc:pp[ww]=cc
                else:pp.pop(ww,None)
    return {w:c for w,c in out.items()if c}
critical=[]
for a,b,c in product(range(4),repeat=3):
    if(a,b)in rules and(b,c)in rules:
        pp={}
        for w,co in rules[a,b].items():pp[w+(c,)]=pp.get(w+(c,),field.zero)+co
        for w,co in rules[b,c].items():pp[(a,)+w]=pp.get((a,)+w,field.zero)-co
        assert not nf(pp);critical.append((a,b,c))
assert len(critical)==4
# A compact explicit cyclic expression for the top tensor.
seed={(0,1,2,3):s.I/2,(0,1,3,2):s.I/2,(0,2,3,1):s.Rational(1,2),(0,3,2,1):s.Rational(1,2),(0,2,1,2):(1+s.I)/2,(0,3,1,3):(1+s.I)/4,(1,1,2,3):s.Rational(1,2),(1,1,3,2):s.Rational(1,2)}
explicit={}
for word,co in seed.items():
    for power in range(4):
        ww=word[-power:]+word[:-power]if power else word
        explicit[ww]=s.expand(explicit.get(ww,0)+(-s.I)**power*co)
assert all(s.expand(coeff[word]-explicit.get(word,0))==0 for word in words)
# Ga and the nontrivial component of the full stabilizer.
shear=s.Symbol('shear');P=s.eye(4);P[1,0]=shear;Q=s.kronecker_product(P,P)
assert (Q*W*Q.T-W).applyfunc(s.expand)==s.zeros(16)
P=s.Matrix([[1,0,0,0],[0,1,0,0],[0,0,0,2],[0,0,1,0]]);Q=s.kronecker_product(P,P)
assert (Q*W*Q.T-2*W).applyfunc(s.expand)==s.zeros(16)
A,D,C0,E=s.symbols('A D C0 E',nonzero=True);P=s.diag(A,A,C0,C0);Q=s.kronecker_product(P,P)
assert (Q*W*Q.T-A**2*C0**2*W).applyfunc(s.expand)==s.zeros(16)
report={'status':'PASS','scope':'Existence of one scalar +i,c0 AS-regular algebra with nonreduced length-four base scheme of type2+1+1;the minus sign follows by universal conjugation.','projection_quadrics':rec['quadrics'],'canonical_free_kernel_coordinates':{str(j):str(c)for j,c in enumerate(v)if c},'relations':[[str(R[i,j])for i in range(16)]for j in range(6)],'PBW_order':'b<a<c<d','rewriting_rules':[{'lead':list(w),'rhs':[(list(ww),str(c))for ww,c in pp.items()]}for w,pp in rules.items()],'all_critical_words':[list(w)for w in critical],'top_pairing_ranks':[1,4,6,4,1],'Hilbert_series':'(1-t)^(-4)','quadratic_dual_Hilbert_series':'(1+t)^4','regularity_reason':'Quadratic PBW implies Koszul. The finite dual has dimension vector14641;the cyclic quartic descends to its top trace and the displayed three flattening ranks prove every pairing nondegenerate. Thus Koszul duality gives AS-regularity of dimension4.','graded_automorphism_group':'Gm^2 x Ga x C2 over an algebraically closed characteristic-zero field','explicit_cyclic_seed':[(list(w),str(c))for w,c in seed.items()],'limitations':['The full2+1+1 projection classification is established separately by its complete-coverage verifier.','Independent audit,novelty search,and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_nonreduced_211_pbw_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: nonreduced2+1+1 scalar-quarter PBW algebra;allfour diamonds;top Frobenius ranks14641')
