from pathlib import Path
import json,time,os,subprocess
st=time.monotonic();lines=Path('work/3370_PML_preconditioned_M5.out.all').read_text().splitlines();prime,n,m=map(int,lines[0].split());tails={}
for line in lines[1:]:i,j,pol=line.split(' ',2);i,j=int(i),int(j)
# Parse separately to keep only target coefficient vectors.
for line in lines[1:]:
 i,j,pol=line.split(' ',2);i,j=int(i),int(j)
 if j>=1665:tails.setdefault(i,{})[j-1665]=list(map(int,pol.strip().strip('[]').split()))
def ser(co):return '+'.join(str(c)+('*ell^'+str(e)if e else'')for e,c in enumerate(co)if c)or'0'
vectors=['['+','.join(ser(tails[i].get(k,[]))for k in range(14))+']'for i in sorted(tails)];code='ring R='+str(prime)+',(ell),dp;short=0;option(redSB);module M='+','.join(vectors)+';module G=std(M);print("RAW_TARGET_MODULE_GENS "+string(size(G)));matrix BB=G;if(ncols(BB)==14){poly de=det(BB);print("TAIL_DETERMINANT "+string(de));list ffactors=factorize(de);print(ffactors);}quit;\n';Path('work/3379_GF_raw_target_module.sing').write_text(code);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q','work/3379_GF_raw_target_module.sing'],env=env,capture_output=True,text=True,timeout=30)
except subprocess.TimeoutExpired:rec={'status':'TIMEOUT_NO_CONCLUSION','limit':30}
else:Path('work/3379_GF_raw_target_module.txt').write_text(r.stdout+'\n'+r.stderr);rec={'status':'GF_PARAMETER_R_LOCALIZED_TARGET_MODULE_DISCOVERY_NOT_QQ_PROOF','returncode':r.returncode,'summary':r.stdout,'errors':[l for l in r.stdout.splitlines()if l.lstrip().startswith('?')]}
rec['seconds']=time.monotonic()-st;Path('work/3379_GF_raw_target_module_localization.json').write_text(json.dumps(rec,indent=2,default=int)+'\n');print(rec,flush=True)
