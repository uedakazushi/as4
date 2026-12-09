import sys,json,itertools,re,time,os
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.rings import ring
from flint import nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_nonreduced_211_cas import replay
prime=int(os.environ.get('BINARY_DISCOVERY_PRIME','1000000007'));sample_values=list(map(int,os.environ.get('BINARY_DISCOVERY_VALUES','3,5,7').split(',')));t=s.Symbol('t',real=True);dummy=s.Symbol('dummy',real=True);rec=json.load(open('work/2325_binary_t_kernel.json'));NK=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in rec['kernel']]);weights=[2,1,0,0,2,1,2,2,1,1,0,0];vc=[]
for col in range(12):
 ww={(weights[i]+weights[j])%3 for row,(i,j)in enumerate(PAIRS)if NK[row,col]};assert len(ww)==1;vc.append(ww.pop())
PR,*_=ring(s.symbols('v:12'),s.QQ);vv=s.symbols('v:12');filename=Path('work/2336_binary_parameter_odd_gauge_'+str(prime)+'.json');records=json.loads(filename.read_text())['records']if filename.exists()else[]
def conv(poly):return PR.from_dict({tuple(int(e)for e in mon[:12]):s.QQ.convert(co)for mon,co in poly.to_dict().items()})
def fmt(poly):
 text=str(poly.as_expr()if hasattr(poly,'as_expr')else poly).replace('**','^');return re.sub(r'(\w+)\^(\d+)',r'(\1^\2)',text)
for tt in sample_values:
 if any(r['t']==tt for r in records):continue
 start=time.monotonic();N=NK.subs(t,tt);native=native_pfaffians(N,(dummy,),());P=conv(native['SS']);raw={}
 for ix,pp in native['sources']:
  if not pp:continue
  q=conv(pp);weight=sum(weights[j]for j in ix)%3
  for j,v in enumerate(PR.gens):
   if(weight+vc[j])%3:continue
   qq=q*v;qq=qq/next(iter(qq.values()));raw[str(qq)]=qq
 sources=list(raw.values());labels=[(j,k)for j in range(12)for k in range(j,12)if(vc[j]+vc[k])%3==0];targets=[P*PR.gens[j]*PR.gens[k]for j,k in labels];mons=sorted({m for p in sources+targets for m in p});mi={m:j for j,m in enumerate(mons)}
 def row(poly):
  out=[0]*len(mons)
  for mon,co in poly.items():out[mi[mon]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
  return out
 E,rank=nmod_mat([row(p)for p in sources],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];TT=[row(p)for p in targets];coef=nmod_mat([[r[j]for j in piv]+[0]*(E.nrows()-rank)for r in TT],prime);rem=nmod_mat(TT,prime)-coef*E;XX,nullity=rem.transpose().nullspace();B=nmod_mat([[XX[j,k]for j in range(len(labels))]for k in range(nullity)],prime);BB,nrel=B.rref();relations=[sum((int(BB[k,j])*PR.gens[a]*PR.gens[b]for j,(a,b)in enumerate(labels)),PR.zero)for k in range(nrel)];assert nrel==22
 borders=[conv(native['pfaffian'](tuple(range(6))+(j,k)))for j,k in itertools.combinations(range(6,12),2)];variables='v0,v1,v3,v4,v5,v6,v7,v9,h,v10,v11,v8,v2';marker='BINARY_PARAMETER_MODULAR_DISCOVERY_ONLY_PASS';src='ring r='+str(prime)+',('+variables+'),dp;\nideal I='+','.join(fmt(p)for p in borders+relations)+',h*(4*('+fmt(P)+'))-1,3*v1+2*v8-1;\noption(redSB);ideal G=std(I);if(dim(G)!=0 || vdim(G)!=12){ERROR("length12");}ideal RED=reduce(I,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("source");}}\nring rl='+str(prime)+',('+variables+'),lp;ideal L=fglm(r,G);print("PARAM_LEX_BEGIN");print(L);print("PARAM_LEX_END");print("'+marker+'");quit;\n'
 rr=replay(src,'binary_parameter_odd_gauge_p'+str(prime)+'_t'+str(tt),'scalar_quarter_Kronecker_samples_discovery',marker,timeout=15,return_stdout=True);out=rr.pop('stdout');text=out.split('PARAM_LEX_BEGIN\n',1)[1].split('\nPARAM_LEX_END',1)[0];polynomials=[s.sympify(p.strip().replace('^','**'),locals={str(v):v for v in vv}|{'h':s.Symbol('h')})for p in text.split(',')];univ=[s.Poly(p,vv[2],modulus=prime)for p in polynomials if p.free_symbols<={vv[2]}];assert len(univ)==1 and univ[0].degree()==2;Q=univ[0].monic();records.append({'t':tt,'prime':prime,'scope':'FINITE_FIELD_DISCOVERY_ONLY_NO_QQ_NECESSITY_OR_GLOBAL_CURVE_PROOF','quadratic_relation_count':nrel,'source_rank':rank,'monic_quadratic_coefficients':[int(c)%prime for c in Q.all_coeffs()],'lex_polynomials':list(map(str,polynomials)),'CAS':rr});filename.write_text(json.dumps({'scope':'Finite-field discovery only','records':records},indent=2)+'\n');print('MODULAR_BINARY_CURVE_SAMPLE',prime,tt,'QUADRATIC',list(map(int,Q.all_coeffs())),'SECONDS',time.monotonic()-start,flush=True)
