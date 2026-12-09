"""Complete double+simple complement lambda010;one regular class,all boundaries."""
import argparse
import json
from pathlib import Path
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
from exact_multivariate_hilbert import hilbert
ROOT=Path(__file__).resolve().parents[1];D=build_model(True,'double3_lambda010');base=D['ring'];v=D['variables'];sv=D['symbols'];h=s.Symbol('h');reports=[]
def fmt(pol):
    if hasattr(pol,'ring'):return str(pol).replace('**','^')
    terms=[]
    for mon,co in s.Poly(pol,*sv,h,domain=s.QQ).terms():
        word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*sv,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
    return '+'.join(terms).replace('+-','-')or'0'
def chart(name,su,targets,timeout=30, *, pfaffian_one=False):
    subs={j:base.from_expr(s.sympify(co))for j,co in su.items()}
    def sub(pp):
        for j,co in subs.items():pp=pp.compose(v[j],co)
        return pp
    equations={}
    for pp in D['generators']:
        q=sub(pp)
        if q:q=q.monic();equations[tuple(q.terms())]=q
    pf=sub(D['pfaffian']);targets=[s.expand(pp.subs({sv[j]:co for j,co in su.items()},simultaneous=True))for pp in targets];targets=[pp for pp in targets if pp!=0];variables=[str(var)for j,var in enumerate(sv)if j not in su]+['h']
    condition = 'h*(' + fmt(pf) + ')-1'
    if pfaffian_one:
        # Adjoining z with z^3=h faithfully and freely extends the localized ring.
        # Evaluating the slice at z*v descends its two degree-two memberships.
        assert not su and all(sum(m) == 3 for m in pf)
        assert all(sum(m) == 4 for q in equations.values() for m in q)
        assert all(not t.has(h) and {sum(m) for m in s.Poly(t,*sv).monoms()} == {2} for t in targets)
        variables = [str(var) for var in sv]
        condition = '(' + fmt(pf) + ')-1'
    script='ring r=0,('+','.join(variables)+'),dp;\nideal J='+','.join(fmt(pp)for pp in equations.values())+','+condition+';\nideal G=slimgb(J);if(reduce(poly(1),G)!=1){ERROR("Nonunit control");}ideal T='+','.join(fmt(pp)for pp in targets)+';ideal RED=reduce(T,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Necessary target");}}ideal ORIG=reduce(J,G);for(int k=1;k<=ncols(ORIG);k++){if(ORIG[k]!=0){ERROR("Original");}}print("DOUBLE010_EXACT_PASS");quit;\n'
    result=replay(script,name,subdir='finite_three_double_lambda010_elimination',marker='DOUBLE010_EXACT_PASS',timeout=timeout);result.update({'substitutions':{str(j):str(co)for j,co in su.items()},'necessary_targets':list(map(str,targets))});reports.append(result)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--original-global-squares', action='store_true',
                    help='Use h*P=1 for the first check instead of the homogeneous slice P=1.')
original_chart = parser.parse_args().original_global_squares
chart('global_squares' if original_chart else 'global_squares_pf_one',
      {}, [sv[8]**2, (4*sv[1]-sv[11])**2], timeout=60, pfaffian_one=not original_chart)
a,b,c,e,f,g,m,t,j,k,l,n,w=sv[0],sv[1],sv[2],sv[3],sv[4],sv[5],sv[6],sv[7],sv[9],sv[10],sv[12],sv[13],sv[14]
targets=[b*b-c*n,3*m-2*l,2*l*l+9*k*n,3*b*k-l*n,c*j-3*c*n,b*j-3*b*n,c*t+2*c*n,b*t+2*b*n,a*n-4*c*w,e*n*n-6*b*c*w,b*g+c*w,b*f+2*c*w,e*l+9*c*w,2*l*n*n*w*h-3*k,2*b*n*n*w*h+t+j-2*n,4*f*n**3*h+8*g*n**3*h+14*b*n*n*w*h+n,e*j-3*e*n,a*j-12*c*w,2*b*c*n*w*h-c,12*c*c*w*w*h-e,8*b*c*w*w*h-a,4*f*n*n*w*h+8*g*n*n*w*h+14*b*n*w*w*h+w,2*g*j*j*h+4*g*j*n*h-8*f*n*n*h+12*b*n*w*h+1,f*j+2*g*j-4*f*n+4*b*w,3*f**3+6*f*f*g+12*f*g*g+24*g**3+16*e*w*w]
chart('reduced_necessary_form',{8:0,11:4*sv[1]},targets)
for indices in((5,9),(13,1,14)):assert s.Matrix.hstack(*[s.Matrix(D['weights'][i])for i in indices]).rank()==len(indices)
# The two algebraic boundary fibers:all parameters A!=0,B arbitrary.
A,B=s.symbols('A B');growth=[]
for eps in(1,-1):
    root=2+eps*2*s.I;values={4:A*root/4,5:A*(4-root)/8,7:2-root,9:root,13:1,14:B};K=s.QQ_I.frac_field(A,B);C=D['matrix'].subs({var:values.get(i,0)for i,var in enumerate(sv)}).applyfunc(s.expand);CD=DomainMatrix.from_Matrix(C).convert_to(K);SS=CD.extract(list(range(6)),list(range(6)));assert SS.det()==K.from_sympy(16*A*A)
    assert(CD.extract(list(range(6,12)),list(range(6,12)))-CD.extract(list(range(6,12)),list(range(6)))*SS.inv()*CD.extract(list(range(6)),list(range(6,12)))).is_zero_matrix
    R=(D['frame']*C[:,:6]).applyfunc(s.expand);M=DomainMatrix.from_Matrix(s.Matrix.hstack(s.kronecker_product(R,s.eye(4)),s.kronecker_product(s.eye(4),R)).T).convert_to(K);ech,piv=M.rref();assert len(piv)==43;AA=M.extract(list(range(48)),list(piv));BB=ech.extract(list(range(43)),list(range(64)));assert(M-AA*BB).is_zero_matrix;growth.append({'root':str(root),'uniform_cubic_rank_upper_bound':43,'parameters':'A!=0,B arbitrary'})
# Non-PBW isolated point:the first wrong Hilbert coefficient is degree five.
values={0:4,1:1,2:1,3:6,4:-2,5:-1,6:-1,7:-2,9:3,10:-s.Rational(1,2),11:4,12:-s.Rational(3,2),13:1,14:1};C=D['matrix'].subs({var:values.get(i,0)for i,var in enumerate(sv)});R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=s.QQ_I;relations=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];dims,stages=hilbert(relations,K,5);assert dims==[1,4,10,20,35,57]
# Sole survivor:full quadratic PBW and cyclic Frobenius top.
values={4:-2,5:1,7:-1,9:1};C=D['matrix'].subs({var:values.get(i,0)for i,var in enumerate(sv)});assert C[:6,:6].det()==4;assert(C[6:,6:]-C[6:,:6]*C[:6,:6].inv()*C[:6,6:])==s.zeros(6);Z=D['frame'];R=Z*C[:,:6];order=(1,0,3,2);key=lambda word:tuple(order.index(a)for a in word);leads=[word for word in product(range(4),repeat=2)if key(word)>key(word[::-1])];rows=[4*a+b for a,b in leads];Q=R[rows,:];assert Q.det()!=0;G=(R*Q.inv()).applyfunc(s.expand);rules={lm:{word:K.from_sympy(-G[4*word[0]+word[1],j])for word in product(range(4),repeat=2)if word!=lm and G[4*word[0]+word[1],j]!=0}for j,lm in enumerate(leads)}
expected={(0,1):{(1,0):1,(1,1):-4*s.I},(2,0):{(0,2):-1,(1,2):8*s.I,(3,3):-8*s.I},(2,1):{(1,2):-1,(3,3):2},(2,3):{(3,2):-s.I},(3,0):{(0,3):-s.I},(3,1):{(1,3):-s.I}}
assert all(rules[lm]=={word:K.from_sympy(s.sympify(co))for word,co in rr.items()}for lm,rr in expected.items());assert all(key(word)<key(lm)for lm,rr in rules.items()for word in rr)
def nf(pp):
    pp={word:co for word,co in pp.items()if co};out={}
    while pp:
        word=max(pp,key=key);co=pp.pop(word);pos=next((j for j in range(len(word)-1)if word[j:j+2]in rules),None)
        if pos is None:out[word]=out.get(word,K.zero)+co
        else:
            for rr,cc in rules[word[pos:pos+2]].items():
                ww=word[:pos]+rr+word[pos+2:];new=pp.get(ww,K.zero)+co*cc
                if new:pp[ww]=new
                else:pp.pop(ww,None)
    return{word:co for word,co in out.items()if co}
critical=[]
for a,b,c in product(range(4),repeat=3):
    if(a,b)in rules and(b,c)in rules:
        pp={}
        for word,co in rules[a,b].items():pp[word+(c,)]=pp.get(word+(c,),K.zero)+co
        for word,co in rules[b,c].items():pp[(a,)+word]=pp.get((a,)+word,K.zero)-co
        assert not nf(pp);critical.append((a,b,c))
assert len(critical)==4;W=(Z*C*Z.T).applyfunc(s.expand);cols=((0,1,2),(0,1,3),(0,2,3),(1,2,3));L=s.Matrix([[W[4*a+word[0],4*word[1]+word[2]]for word in cols]for a in range(4)]);leftdet=s.expand(L.det());assert leftdet!=0
alpha,delta=s.symbols('alpha delta',nonzero=True);P=s.diag(alpha,alpha,delta**2/alpha,delta);image=s.kronecker_product(P,P)*R;assert(image-R*Q.inv()*image[rows,:]).applyfunc(s.cancel)==s.zeros(16,6);assert s.cancel(image[rows,:].det())!=0
certificate={'status':'PASS','scope':'Complete scalar +/-iI,c0,double+simple complement lambda010:one regular isomorphism class per Nakayama sign.','exact_replays':reports,'boundary_growth':growth,'excluded_isolated_point_hilbert':dims,'hilbert_stages':stages,'survivor_coordinates':values,'PBW_order':'b<a<d<c','allfour_critical_words':critical,'SS_det':4,'left_top_minor':str(leftdet),'Aut_gr':'Gm²,diag(alpha,alpha,delta²/alpha,delta)','limitations':['Independent audit,novelty search,andother finite-three projections remain open.']}
(ROOT/'certificates/scalar_quarter_finite_three_double_lambda010_complete_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS:double010 complete,uniform boundaries,degree5 exclusion,one PBW regular class,full Aut;leftminor',leftdet)
