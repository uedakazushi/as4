import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
source=Path('certificates/scalar_quarter_Kronecker_samples_discovery/point_scheme_QQ.sing').read_text();source=source.replace('ideal G=slimgb(I);','option(redSB);ideal G=std(I);');source=source.replace('print("GB_BEGIN");print(G);print("GB_END");','print("POINT_DIM");print(dim(G));print(vdim(G));if(dim(G)==0){ring lexRing=(0,i),(x1,x2,x3),lp;minpoly=i^2+1;ideal H=fglm(scalarQuarterRing,G);print("LEX_BEGIN");print(H);print("LEX_END");}')
try:
 r=replay(source,'point_scheme_QQ_lex','scalar_quarter_Kronecker_samples_discovery','POINT_SCHEME_QQ_DISCOVERY_PASS',timeout=30,return_stdout=True);out=r.pop('stdout');r['output']=out;print(out[-5000:],flush=True)
except Exception as error:r={'unresolved':str(error)};print(r,flush=True)
Path('work/2040_diagonal_zero_point_lex.json').write_text(json.dumps(r,indent=2)+'\n')
