from pathlib import Path
import sys,json,time,functools
sys.path.insert(0,str(Path('code').resolve()))
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree2_Koszul import encode
from first_I_resonant_third_degree40_open import complete_norm,qqpoly,leafpoly
st=time.monotonic();src=construct_third_model(Path('.').resolve());F,E,W=src['F'],src['E'],src['W'];g=qqpoly('2048*u^14-5760*u^13+988497*u^12-34686040*u^11+271466442*u^10-278853880*u^9-986217617*u^8-4932520240*u^7+58247436*u^6-58704560*u^5+10695135*u^4-425080*u^3+2186*u^2+40*u+1');q=W[1];assert q;wn=[];cache={}
for j,v in enumerate(W):
 key=json.dumps(encode(v))
 if key not in cache:cache[key]=v/q;assert cache[key]*q==v
 wn.append(cache[key])
 if j%32==0:print('NORMALIZED_TENSOR_COMPONENT',j,'distinct',len(cache),time.monotonic()-st,flush=True)
assert wn[1]==F.one
print('ALL_SOURCE_TENSOR_PROJECTIVE_RATIOS_EXACT',len(cache),time.monotonic()-st,flush=True)
def regular(v):
 if isinstance(v,GaussianMultivariateFraction):return leafpoly(v.den).gcd(g).degree()==0
 return regular(v.a)and regular(v.b)
candidates=[(j,v.b)for j,v in enumerate(wn)if v.b]
for j,b in candidates[:16]:
 square=b*b*F.square;n,d=complete_norm(square);print('B14_ETA_SCALE_CANDIDATE',j,'regular',regular(square),'normgcd',n.gcd(g).degree(),d.gcd(g).degree(),time.monotonic()-st,flush=True)
 if not regular(square)or n.gcd(g).degree()>0 or d.gcd(g).degree()>0:continue
 transformed=[]
 for k,v in enumerate(wn):
  c=v.b/b;assert c*b==v.b
  if not regular(v.a)or not regular(c):break
  transformed.append([encode(v.a),encode(c)])
 else:
  out={'status':'PASS_B14_PROJECTIVE_TENSOR_REGULAR_AND_NEW_ETA_GENERATOR_UNIT','original_top_word_normalization':1,'eta_scale_from_normalized_tensor_word':j,'new_eta_square':encode(square),'eta_scale':encode(b),'W':transformed,'s_square':encode(E.square),'new_eta_square_full8_norm_numerator':str(n),'new_eta_square_full8_norm_denominator':str(d),'AS_or_rank_conclusion':False,'seconds':time.monotonic()-st};Path('work/5074_third_B14_projectively_regular_tensor.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True);break
else:
 out={'status':'WIP_NO_B14_UNIT_ETA_GENERATOR_FOUND_IN_FIRST16_CANDIDATES','normalized_tensor':[encode(v)for v in wn],'s_square':encode(E.square),'f_square':encode(F.square),'seconds':time.monotonic()-st};Path('work/5074_third_B14_projectively_regular_tensor_WIP.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],out['seconds'],flush=True)
