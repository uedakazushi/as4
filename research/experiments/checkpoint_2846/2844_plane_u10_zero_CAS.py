from pathlib import Path
import json,sympy as s,subprocess,os,time
start=time.monotonic();j=json.loads(Path('work/2841_canonical_plane_original_pf.json').read_text());xi,eta,p,q=s.symbols('xi eta p q',real=True);params={str(c):c for c in[xi,eta,p,q]};P=s.sympify(j['P'],locals=params)
def top(expr,n):return s.Add(*[co*p**a*q**b for(a,b),co in s.Poly(expr,p,q).terms()if a+b==n])
P0=top(P,3);pn,pd=P0.as_numer_denom();border=[top(s.sympify(c,locals=params),4).as_numer_denom()[0]for c in j['border']]
def ser(c):return str(s.expand(c)).replace('**','^')
base='ring R=0,(h,t,p,q,xi,eta),dp;short=0;option(redSB);\n';common=[ser(c)for c in border]+['h*('+ser(pn)+')-('+ser(pd)+')','t*eta-1'];results=[];env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
for tag,fix in [('p','p-1,q'),('q','q-1')]:
 source=base+'ideal J='+','.join(common)+','+fix+';ideal G=slimgb(J);'
 if tag=='p':source+='if(ncols(G)!=1 || G[1]!=1){ERROR("Expected unit ideal");}'
 else:source+='ideal M=p+3,eta+4,4*h+1,4*t+1,q-1;ideal GM=slimgb(M);ideal A=reduce(M,G);ideal B=reduce(J,GM);int i;for(i=1;i<=ncols(A);i++){if(A[i]!=0){ERROR("Boundary necessity failed");}}for(i=1;i<=ncols(B);i++){if(B[i]!=0){ERROR("Boundary sufficiency failed");}}'
 source+='print("EXACT_PLANE_U10_ZERO_'+tag.upper()+'_PASS");print(G);quit;\n';path=Path('work/2844_'+tag+'.sing');path.write_text(source);rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=30);print(tag,rr.returncode,rr.stdout,rr.stderr,flush=True);assert rr.returncode==0 and 'PASS'in rr.stdout and not any(c.lstrip().startswith('?')for c in rr.stdout.splitlines());results.append({'tag':tag,'source':source,'output':rr.stdout})
Path('work/2844_plane_u10_zero_CAS.json').write_text(json.dumps({'status':'EXACT_ORIGINAL_PLANE_U10_ZERO_BOUNDARY','P_boundary':str(P0),'cases':results,'seconds':time.monotonic()-start},indent=2)+'\n')
