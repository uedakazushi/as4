import sys,json,re,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
rec=json.load(open('work/2325_binary_t_kernel.json'));t=s.Symbol('t',real=True);dummy=s.Symbol('dummy',real=True);NK=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in rec['kernel']]);PR,*_=ring(s.symbols('v:12'),s.QQ);records=[]
def conv(p):return PR.from_dict({tuple(int(e)for e in mon[:12]):s.QQ.convert(c)for mon,c in p.to_dict().items()})
def fmt(p):return re.sub(r'(\w+)\^(\d+)',r'(\1^\2)',str(p.as_expr()if hasattr(p,'as_expr')else p).replace('**','^'))
for tt,label,num in [(3,'tthree',2326),(5,'tfive',2327),(7,'tseven',2328)]:
 N=NK.subs(t,tt);native=native_pfaffians(N,(dummy,),());P=conv(native['SS']);witness=json.load(open('work/'+str(num)+'_binary_'+label+'_char0_qq.json'));assert witness['records'][0]['QQ_witness']['status']=='PASS';quad=[PR.from_expr(s.sympify(q))for q in witness['records'][0]['quadratic_relations']];borders=[conv(native['pfaffian'](tuple(range(6))+(j,k)))for j,k in itertools.combinations(range(6,12),2)];vs='v0,v1,v3,v4,v5,v6,v7,v9,h,v10,v11,v8,v2';marker='BINARY_FIXED_ODD_GAUGE_QQ_PASS';src='ring r=0,('+vs+'),dp;poly P='+fmt(P)+';\nideal I='+','.join(fmt(q)for q in borders+quad)+',h*(4*P)-1,3*v1+2*v8-1;\noption(redSB);ideal G=std(I);if(dim(G)!=0 || vdim(G)!=12){ERROR("length12");}ideal RED=reduce(I,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("source");}}\nring rl=0,('+vs+'),lp;ideal L=fglm(r,G);print("ODD_GAUGE_LEX_BEGIN");print(L);print("ODD_GAUGE_LEX_END");print("'+marker+'");quit;\n';Path('work/2335_binary_odd_gauge_t'+str(tt)+'.sing').write_text(src);r=replay(src,'binary_fixed_odd_gauge_t'+str(tt),'scalar_quarter_Kronecker_samples_discovery',marker,timeout=20,return_stdout=True);out=r.pop('stdout');print('FIXED_QQ_t',tt,out,flush=True);polys=[s.sympify(q.strip().replace('^','**'))for q in out.split('ODD_GAUGE_LEX_BEGIN\n')[1].split('\nODD_GAUGE_LEX_END')[0].split(',')];records.append({'t':tt,'scope':'ExactfixedQQD=3v1+2v8normalizedchart; globalDzeroandparameterfamilyopen','CAS':r,'lex_polynomials':list(map(str,polys))});Path('work/2335_binary_fixed_odd_gauge.json').write_text(json.dumps({'records':records},indent=2)+'\n')
