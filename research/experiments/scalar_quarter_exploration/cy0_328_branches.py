import json,sympy as s,sys
from pathlib import Path
sys.path.insert(0,'code')
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import tensor_quad
xx=s.symbols('xi:10');rec=json.loads(Path('work/327_N3_c_100_pf.json').read_text());C=s.Matrix(rec['Cr']);Z=s.Matrix.hstack(*[tensor_quad(s.sympify(v))for v in rec['U']],*K);G=s.eye(4);G[:,0],G[:,3]=G[:,3],G[:,0];G2=s.kronecker_product(G,G);rows=list(Z.T.rref()[1]);T=(Z[rows,:].inv()*(G2*Z)[rows,:]).applyfunc(s.expand);assert Z*T==G2*Z;CC=(T*C*T.T).applyfunc(s.expand);vtrans=[CC[j,k]for j,k in rec['real_coordinate_indices']];assert(CC-C.subs(dict(zip(xx,vtrans)),simultaneous=True)).applyfunc(s.expand)==s.zeros(11);print('SWAP',vtrans,flush=True)
sub={xx[2]:1,xx[6]:0,xx[9]:0};vs=[v for v in xx if v not in sub];P=[s.expand(s.sympify(v).subs(sub))for v in rec['pfaffians']];H=[s.expand(s.sympify(v).subs(sub))for v in rec['H']]
def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,m)if e)or'1')for m,co in s.Poly(v,*vs).terms())or'0'
text='ring r=0,('+','.join(map(str,vs))+'),dp;short=0;option(redSB);option(redTail);ideal I='+','.join(sf(v)for v in P)+';ideal H='+','.join(sf(v)for v in H)+';\n'
Path('work/328_c100_xi2_data.sing').write_text(text)
Path('work/328_c100_xi2_inspect.sing').write_text('< "work/328_c100_xi2_data.sing";ideal G=std(I);ideal T=xi4,xi1,xi7-xi8,xi5+xi0*xi8;int j,e;for(j=1;j<=size(T);j++){for(e=1;e<=5;e++){if(reduce((T[j]*xi8)^e,G)==0){print("OPEN "+string(j)+" "+string(e));break;}}}ideal J=std(I+ideal(xi8));for(j=1;j<=6;j++){for(e=1;e<=4;e++){if(reduce((xi4*H[j])^e,J)==0){print("CLOSED "+string(j)+" "+string(e));break;}}}quit;\n')
Path('work/328_c100_branches.json').write_text(json.dumps({'swap':list(map(str,vtrans)),'xi2_P':list(map(str,P)),'xi2_H':list(map(str,H))},indent=2)+'\n')
