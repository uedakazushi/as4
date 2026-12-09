"""Univariate polynomial-module annihilator/lift probe; every source stays original up to content."""
import sys,json,gzip,itertools,time,argparse,re
from pathlib import Path
sys.path.insert(0,'code')
import sympy as sy
from flint import fmpq,fmpq_poly
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
parser=argparse.ArgumentParser();parser.add_argument('--character',type=int,choices=[0,1],default=0);parser.add_argument('--prime',type=int,default=1000000007);parser.add_argument('--timeout',type=int,default=180);args=parser.parse_args();char=args.character;prime=args.prime;tag='2562_character_'+str(char)+'_module_'+str(prime);start=time.monotonic();z=sy.Symbol('z',real=True);rec=json.loads(gzip.decompress(Path('work/2555_character_kernel_polynomial_reduction.json.gz').read_bytes()));N=sy.Matrix([[sy.sympify(c,locals={'z':z})for c in row]for row in rec['polynomial_kernel']]);native=native_pfaffians(N,(z,),());ctx=native['context'];weights=rec['kernel_characters'];fw=rec['frame_characters'];v=sy.symbols('v:12');T=sy.Matrix([[sy.sympify(c,locals={'z':z})for c in row]for row in rec['old_to_reduced_top_basis']]);old=T*sy.Matrix(v);expr=old[2]**2+old[8]**2-2*old[8]*old[11]if char==0 else old[2]*(old[11]-old[8]);num,den=sy.cancel(expr).as_numer_denom();assert not set(den.free_symbols)-{z};pp=sy.Poly(num,*v,z,domain=sy.QQ);quad=ctx.from_dict({m:fmpq(int(c.p),int(c.q))for m,c in pp.terms()});target=native['SS']*quad

def coefficients(pp):
 buckets={}
 for m,c in pp.to_dict().items():
  word=tuple(map(int,m[:12]));terms=buckets.setdefault(word,{});terms[int(m[-1])]=c
 out={}
 for word,terms in buckets.items():
  cc=[fmpq(0)]*(max(terms)+1)
  for e,c in terms.items():cc[e]=c
  out[word]=fmpq_poly(cc)
 return out

def primitive(poly):
 content=fmpq_poly([])
 for c in poly.values():content=content.gcd(c)
 assert content
 return{m:c//content for m,c in poly.items()},content
source=[];descriptors=[];contents=[]
for ix,pf in native['sources']:
 if not pf:continue
 parity=sum(fw[j]for j in ix)%2;poly,content=primitive(coefficients(pf))
 for j in range(12):
  if(parity+weights[j])%2!=char:continue
  out={}
  for word,c in poly.items():mm=list(word);mm[j]+=1;out[tuple(mm)]=c
  source.append(out);descriptors.append((ix,j));contents.append(content)
targetcoeff,targetcontent=primitive(coefficients(target));sourcewords={m for poly in source for m in poly};assert set(targetcoeff)<=sourcewords;mons=sorted(sourcewords);lookup={m:j+1 for j,m in enumerate(mons)}
def text_poly(poly):
 terms=[]
 for e in range(poly.degree()+1):
  c=poly[e]
  if c:terms.append('('+str(c)+')'+('*s'if e==1 else'*(s^('+str(e)+'))'if e else''))
 return '+'.join(terms)if terms else'0'
def vector(poly):return '+'.join('('+text_poly(c)+')*gen('+str(lookup[m])+')'for m,c in sorted(poly.items()))if poly else'0'
lines=['ring r='+str(prime)+',(s),dp;','short=0;','module ORIGINAL='+','.join(vector(poly)for poly in source)+';','module TARGET='+vector(targetcoeff)+';','print("UNIVARIATE_CHARACTER_MODULE_INPUT_READY");','module ANN=modulo(TARGET,ORIGINAL);','matrix AA=matrix(ANN);','poly D=0;for(int j=1;j<=ncols(AA);j++){if(AA[1,j]!=0){D=AA[1,j];break;}}','if(D==0){ERROR("NoGenericAnnihilator");}','print("CHARACTER_MODULE_MULTIPLIER "+string(D));','module DT=D*TARGET;','matrix LIFT=lift(ORIGINAL,DT);','matrix MM=matrix(ORIGINAL);','if(nrows(MM)!='+str(len(mons))+'){ERROR("OriginalComponentRank");}','matrix TT['+str(len(mons))+'][1];']
for m,c in sorted(targetcoeff.items()):lines.append('TT['+str(lookup[m])+',1]='+text_poly(c)+';')
lines+=['matrix CHECK=MM*LIFT-D*TT;','for(int i=1;i<=nrows(CHECK);i++){if(CHECK[i,1]!=0){ERROR("OriginalFullModuleIdentity");}}','print("CHARACTER_MODULE_LIFT_BEGIN");','for(int i=1;i<=nrows(LIFT);i++){if(LIFT[i,1]!=0){print("MODULE_ENTRY "+string(i)+":"+string(LIFT[i,1]));}}','print("CHARACTER_MODULE_LIFT_END");','print("ORIGINAL_UNIVARIATE_CHARACTER_MODULE_LIFT_PASS");quit;'];script='\n'.join(lines)+'\n';Path('work/'+tag+'.sing').write_text(script);print('UNIVARIATE_MODULE_SCRIPT_READY',len(source),len(mons),'BYTES',len(script),'SECONDS',time.monotonic()-start,flush=True)
try:
 result=replay(script,tag,'scalar_quarter_Kronecker_samples_discovery','ORIGINAL_UNIVARIATE_CHARACTER_MODULE_LIFT_PASS',timeout=args.timeout,return_stdout=True);out=result.pop('stdout');Path('work/'+tag+'_raw.txt').write_text(out);report={'status':'CAS_MODULE_LIFT_RETURNED_NEEDS_NATIVE_REPLAY','scope':'Univariate character module probe; GF ifprime!=0, QQ ifprime0; not a permanent necessity/fullcover theorem until nativeoriginalidentitychecked','prime':prime,'character':char,'source_descriptors':[[list(ix),j]for ix,j in descriptors],'source_contents':[[str(c[e])for e in range(c.degree()+1)]for c in contents],'target_content':[str(targetcontent[e])for e in range(targetcontent.degree()+1)],'replay':result,'seconds':time.monotonic()-start};print(out[-1400:],flush=True)
except Exception as exc:report={'status':'UNRESOLVED','reason':type(exc).__name__+':'+str(exc)[-1800:],'seconds':time.monotonic()-start};print(report,flush=True)
Path('work/'+tag+'.json').write_text(json.dumps(report,indent=2)+'\n')
