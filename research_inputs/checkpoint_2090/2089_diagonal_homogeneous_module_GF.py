import sys,json,math
sys.path.insert(0,'code')
from pathlib import Path
from importlib.machinery import SourceFileLoader
from scalar_quarter_nonreduced_211_cas import replay
# Build the same full eigenspace of original vi*Pf8; no symmetry restriction on objects.
ns={};pre=Path('work/2078_diagonal_eigen_localized_module.py').read_text().split('ss=[group(pp)',1)[0];exec(pre,ns);raw=ns['raw'];tt=ns['tt'];group=ns['group'];Popov=SourceFileLoader('hom_precondition','work/2085_weak_popov_module.py').load_module()
source=[{m:co.n for m,co in group(pp).items()} for pp in raw];targets=[{m:co.n for m,co in group(pp).items()} for pp in tt];mons=sorted({m for row in source+targets for m in row});mi={m:j for j,m in enumerate(mons)};source=[Popov.primitive({mi[m]:co for m,co in row.items()}) for row in source];targets=[Popov.primitive({mi[m]:co for m,co in row.items()}) for row in targets]
seen=set();dedup=[]
for row in source:
 key=tuple((j,tuple(str(co) for co in pp)) for j,pp in sorted(row.items()))
 if key not in seen:seen.add(key);dedup.append(row)
source=dedup

def hom(row):
 degree=max((p.degree() for p in row.values()),default=0);den=1
 for p in row.values():
  for co in p:den=math.lcm(den,int(co.denominator))
 terms=[]
 for col,p in row.items():
  poly=[]
  for e,co in enumerate(p):
   if co:poly.append('('+str(int(co.numerator)*(den//int(co.denominator)))+'*u^'+str(e)+'*z^'+str(degree-e)+')')
  terms.append('('+'+'.join(poly)+')*gen('+str(col+1)+')')
 return '+'.join(terms) if terms else '0'
script='ring r=1009,(u,h,z),dp;\nmodule M='+','.join(map(hom,source))+',\n'+','.join('(h*u*(u+z)*(u+2*z)-z^4)*gen('+str(j+1)+')' for j in range(len(mons)))+';\n'
script+='module T='+','.join(map(hom,targets))+';\nmodule G=std(M);\nmatrix R=matrix(reduce(M,G));for(int i=1;i<=nrows(R);i++){for(int j=1;j<=ncols(R);j++){if(R[i,j]!=0){ERROR("Originalsource");}}}\n'
script+='print("GB_COLUMNS");print(ncols(G));for(int k=1;k<=ncols(T);k++){int found=-1;for(int e=0;e<=16;e++){vector v=reduce(z^e*T[k],G);if(v==0){found=e;break;}}print("TARGET_POWER");print(k);print(found);}\nprint("HOMOGENEOUS_D0_MODULE_GF_PASS");quit;\n'
Path('work/2089_diagonal_homogeneous_module_GF.sing').write_text(script);print('HOM_MODULE_SOURCE',len(source),len(mons),len(script),flush=True)
try:
 r=replay(script,'diagonal_homogeneous_module_GF','scalar_quarter_Kronecker_samples_discovery','HOMOGENEOUS_D0_MODULE_GF_PASS',timeout=45,return_stdout=True);out=r.pop('stdout');r['output']=out;print(out[-2000:],flush=True)
except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-600:]};print('HOM_MODULE_UNRESOLVED',r,flush=True)
r['scope']='GF1009homogeneousmoduleexplorationonly;notQQglobalnecessityproof';Path('work/2089_diagonal_homogeneous_module_GF.json').write_text(json.dumps(r,indent=2)+'\n')
