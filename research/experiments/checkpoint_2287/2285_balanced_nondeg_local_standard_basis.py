import sys,json,runpy,itertools
sys.path.insert(0,'code')
from pathlib import Path
ns=runpy.run_path('work/2243_balanced_nondeg_qzero_candidate.py');globals().update(ns)
from scalar_quarter_nonreduced_211_cas import replay
x,y,t=s.symbols('x y t',real=True);par=(x,y,t);co=json.load(open('work/2282_balanced_nondeg_three_parameter_kernel.json'));NK=s.Matrix([[s.sympify(c,locals={str(p):p for p in par})for c in row]for row in co['kernel']]);theta=s.Symbol('theta');u=s.symbols('u:11');vfield=DM.from_Matrix(v).convert_to(K).to_list()
def coefstring(value):
 cs=value.to_list();return str(sum(s.Rational(int(c.numerator),int(c.denominator))*theta**(len(cs)-1-j)for j,c in enumerate(cs))).replace('**','^')
minimal=coefstring(K.mod)if False else str(sum(s.Rational(int(c.numerator),int(c.denominator))*theta**(len(K.mod.to_list())-1-j)for j,c in enumerate(K.mod.to_list()))).replace('**','^')
lines=['ring localBalancedRing=(0,theta),('+','.join(map(str,u))+',x,y,t),ds;','minpoly='+minimal+';','matrix C[12][12];']
for row,(i,j)in enumerate(PAIRS):
 terms=[]
 for col in range(12):
  cc=NK[row,col]
  if not cc:continue
  coefficient=str(cc).replace('**','^');value=coefstring(vfield[col][0]);vv='('+value+')'if col==11 else'('+str(u[col])+'+('+value+'))';terms.append('('+coefficient+')*'+vv)
 if terms:lines+=['C['+str(i+1)+','+str(j+1)+']='+'+'.join(terms)+';','C['+str(j+1)+','+str(i+1)+']=-C['+str(i+1)+','+str(j+1)+'];']
lines+=['list PC;intvec DONE;DONE[4096]=0;','proc pf(intvec ix){int nn=size(ix);int key=0;for(int a=1;a<=nn;a++){key=key+2^(ix[a]-1);}if(DONE[key]){return(PC[key]);}poly ans=0;if(nn==2){ans=C[ix[1],ix[2]];}else{for(int b=2;b<=nn;b++){intvec sub=0;int pp=0;for(int a=2;a<=nn;a++){if(a!=b){pp++;sub[pp]=ix[a];}}if(b%2==0){ans=ans+C[ix[1],ix[b]]*pf(sub);}else{ans=ans-C[ix[1],ix[b]]*pf(sub);}}}PC[key]=ans;DONE[key]=1;return(ans);}','ideal I;int counter=0;for(int j=7;j<=12;j++){for(int k=j+1;k<=12;k++){counter++;intvec ix=1,2,3,4,5,6,j,k;I[counter]=pf(ix);}}print("LOCAL_ORIGINAL_PF_READY");print(ncols(I));','ideal G=std(I);ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Originalsource");}}print("LOCAL_LEAD_BEGIN");print(lead(G));print("LOCAL_LEAD_END");print("LOCAL_DIMENSION");print(dim(G));print("LOCAL_GENERATOR_COUNT");print(ncols(G));print("BALANCED_THREE_PARAMETER_LOCAL_QQ_ALGEBRAIC_PASS");quit;']
script='\n'.join(lines)+'\n';Path('work/2285_balanced_nondeg_local.sing').write_text(script);print('START_EXACT_LOCAL_STANDARD_BASIS',len(script),flush=True)
try:
 rr=replay(script,'balanced_nondeg_three_param_local','scalar_quarter_Kronecker_samples_discovery','BALANCED_THREE_PARAMETER_LOCAL_QQ_ALGEBRAIC_PASS',timeout=65,return_stdout=True);out=rr.pop('stdout');rr['output']=out;print(out[-12000:],flush=True)
except Exception as er:rr={'status':'UNRESOLVED','reason':type(er).__name__+':'+str(er)[-1500:]};print(rr,flush=True)
Path('work/2285_balanced_nondeg_local_standard_basis.json').write_text(json.dumps(rr,indent=2)+'\n')
