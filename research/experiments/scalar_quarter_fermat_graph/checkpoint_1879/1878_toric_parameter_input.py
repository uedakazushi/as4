import sys,json,itertools,time
sys.path.insert(0,'code')
from pathlib import Path
from flint import fmpq_mpoly_ctx
from exact_msolve_input import parse_expanded_integer_polynomial,write_native_msolve_input
src=Path('work/1875_invariant_top_K.sing').read_text();names=src.split('ring r=0,(')[1].split('),dp;')[0].split(',');dd=[parse_expanded_integer_polynomial(p,names) for p in src.split('ideal I=',1)[1].split(';',1)[0].split(',')];assert len(dd)==19
raw=[{m[:-3]:co for m,co in p.items()} for p in dd[:15]]+[{m[:-3]:co for m,co in dd[-2].items() if m[-2]==1}]
# Exponent maps from X,Y,Z,T withT²=XYZ to three independent torus coordinates.
canonical=[[[1,0,-1,0],[0,1,-1,0],[0,0,2,1]],[[1,-1,0,0],[0,-1,1,0],[0,2,0,1]],[[-1,1,0,0],[-1,0,1,0],[2,0,0,1]],[[1,1,0,1],[1,0,1,1],[0,1,1,1]]]
relation=[-1,-1,-1,2]
def transform(poly,M):
 shifted=[]
 for mon,co in poly.items():shifted.append((mon[:8]+tuple(sum(M[j][k]*mon[8+k] for k in range(4)) for j in range(3)),co))
 mins=[min(mon[8+k] for mon,co in shifted) for k in range(3)];out={mon[:8]+tuple(mon[8+k]-mins[k] for k in range(3)):co for mon,co in shifted};assert len(out)==len(poly);return out,mins
def score(M):
 assert all(sum(a*b for a,b in zip(row,relation))==0 for row in M)
 out=[transform(p,M) for p in raw];degs=[max(sum(mon) for mon in p) for p,content in out];return (max(degs),sum(degs),sum(abs(e) for row in M for e in row)),out
best=None;start=time.monotonic()
for number,M in enumerate(canonical):
 for signs in itertools.product([-1,1],repeat=3):
  test=[[v*sign for v in row] for row,sign in zip(M,signs)];sc,out=score(test)
  if best is None or sc<best[0]:best=(sc,test,out,number)
sc,M,out,number=best;initial=sc;print('TORIC_CANONICAL_BEST',sc,'basis',number,'matrix',M,flush=True)
for iteration in range(8):
 proposal=None
 for j in range(3):
  for k in range(3):
   if j==k:continue
   for sign in [-1,1]:
    test=[list(row) for row in M];test[j]=[a+sign*b for a,b in zip(test[j],test[k])];ss,oo=score(test)
    if ss<sc and (proposal is None or ss<proposal[0]):proposal=(ss,test,oo)
 if proposal is None:break
 sc,M,out=proposal;print('TORIC_SHEAR_IMPROVED',iteration,sc,'matrix',M,flush=True)
 if time.monotonic()-start>45:break
ctx=fmpq_mpoly_ctx.get(tuple(['q'+str(j) for j in range(1,9)]+['r','s','w']),ordering='lex');v=ctx.gens();polys=[ctx.from_dict(p) for p,c in out];P=polys.pop();sat=v[0]*v[-3]*v[-2]*v[-1]*P;meta=write_native_msolve_input('work/1878_toric_f4sat.in',ctx.names(),polys+[sat],469762049)
cc=fmpq_mpoly_ctx.get(tuple(list(ctx.names())+['u','h','t']),ordering='lex');vv=cc.gens();conv=lambda pp:cc.from_dict({mon+(0,0,0):co for mon,co in pp.to_dict().items()});eq=[conv(p) for p in polys]+[vv[-3]*vv[8]*vv[9]*vv[10]-1,vv[-2]*conv(P)-1,vv[-1]*vv[0]-1];script='ring TOR=0,('+','.join(cc.names())+'),dp;\nideal I='+','.join(map(str,eq))+';\nideal G=slimgb(I);if(reduce(poly(1),G)!=0){ERROR("Unit control");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Original equation");}}print("TORIC_TOP_K_UNIT_PASS");quit;\n';Path('work/1878_toric_top_K.sing').write_text(script);Path('work/1878_toric_parameter_input.json').write_text(json.dumps({'status':'exact_monomial_input_transformation','canonical_basis':number,'canonical_score':initial,'final_score':sc,'compressed_to_toric_exponent_matrix':M,'source_unit_contents':[c for p,c in out],'torus_relation_kernel_verified':True,'scope':'XYZT allnonzero,T²=XYZ maps toGm³ with finite originalKlein4cover;only unimodular torus-coordinate shears/inversions. NOexclusionassertion. Need independent determinant/index/pullback replay beforepermanenttheorem.'},indent=2)+'\n');print('TORIC_INPUT_PASS','score',sc,'degrees',[max(sum(mon) for mon in p) for p,c in out],'seconds',time.monotonic()-start,flush=True)
