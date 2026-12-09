"""Stream/normalize the exact polynomial Q/P source without large JSON input.

Dividing coefficient contents is only a field calculation: retain every
actual content for conversion back to original Q/P. No new unit claim.
Native100/40000bit;integer24000/40000bit;100000terms/1mproducts;
120s per row/600s whole/2GiB.
"""
import hashlib,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT


def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));path=ROOT/'work/first_I_diagonal_generic_parent_four_phase_polynomial_QP.json';text=path.read_text();decoder=json.JSONDecoder();C=fmpq_mpoly_ctx.get(('n','u','A','C','k'));one=C.constant(1)
 def field(name):
  pos=text.index('"'+name+'":')+len(name)+3;return decoder.raw_decode(text,pos+len(text[pos:])-len(text[pos:].lstrip()))[0]
 def enc(q):return{'real':[[list(map(int,m)),str(v)]for m,v in sorted(q.to_dict().items())],'imag':[],'den':[[[0]*5,'1']]}
 def primitive(row):
  pp={tuple(m):C.from_dict({tuple(mm):fmpq(v)for mm,v in c['real']})for m,c in row};assert all(not c['imag']and c['den']==[[[0]*5,'1']]for m,c in row);g=C.constant(0)
  for q in pp.values():g=g.gcd(q)
  assert g;out={}
  for m,q in pp.items():
   v=q//g;assert v*g==q;dd=v.to_dict();assert len(dd)<=100000 and all(a<=100 for a in v.degrees());assert all(abs(int(vv.numerator)).bit_length()<=40000 and int(vv.denominator).bit_length()<=40000 for vv in dd.values());out[m]=v
  return[[list(m),enc(q)]for m,q in sorted(out.items())],enc(g),max(map(lambda q:len(q.to_dict()),out.values()))
 pos=text.index('"Q":')+4;pos+=len(text[pos:])-len(text[pos:].lstrip());assert text[pos]=='[';pos+=1;Q=[];G=[];profiles=[]
 for j in range(15):
  signal.alarm(120)
  while text[pos].isspace()or text[pos]==',':pos+=1
  row,pos=decoder.raw_decode(text,pos);qq,gg,mt=primitive(row);Q.append(qq);G.append(gg);profiles.append(mt);print('GENERAL_PARENT_PRIMITIVE_Q',j,'maxterms',mt,'seconds',time.monotonic()-st,flush=True);assert time.monotonic()-st<600
 P,GP,mt=primitive(field('actual_main_P'));out={'status':'EXACT_PRIMITIVE_GENERAL_PARENT_POLYNOMIAL15Q_AND_P_WITH_ALL_ACTUAL_CONTENTS_RETAINED','parameters':['n','u','A','C','k'],'Q':Q,'actual_main_P':P,'actual_original_Q_contents':G,'actual_original_P_content':GP,'actual_common_phase_CSS_clearing_polynomial':field('actual_common_phase_CSS_clearing_polynomial'),'actual_common_clearing_factors':field('actual_common_clearing_factors'),'actual_original_Q_multiplier_u_powers':field('actual_original_Q_multiplier_u_powers'),'primitive_Q_max_terms':profiles,'primitive_P_max_terms':mt,'source_polynomial_json_sha256':hashlib.sha256(text.encode()).hexdigest(),'unit_warning':'Contents are retained; positive weights must be converted back to all original polynomials before any closed implication.','seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/first_I_diagonal_generic_parent_primitive_polynomial_QP.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',time.monotonic()-st,'Qmaxterms',profiles,'Pmax',mt,flush=True);return out


if __name__=='__main__':run()
