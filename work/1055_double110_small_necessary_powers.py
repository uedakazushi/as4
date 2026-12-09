import sys,os,subprocess,json,re;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
v=s.symbols('v:15');h=s.Symbol('h');targets=[v[4]-2*v[5],v[11]**2-7*v[11]+12,v[8]**2+v[11]-4,v[3]*v[8]-v[11]+4,v[8]*v[9],v[8]*v[13],v[8]*v[10],v[8]*(v[14]+2),v[8]*(v[12]+2),2*v[5]*v[8]+v[11]-4,v[2]+2*v[8]+v[9]-3*v[13],v[7]-2*v[8]+2*v[13],2*v[6]-v[12]+2*v[14]+2,2*v[13]**2-2*v[11]+v[12]-2*v[14]+4,v[9]**2-4*v[11]+5*v[12]-6*v[14]+10,2*v[9]*v[13]-4*v[11]+3*v[12]-6*v[14]+6,2*v[3]*v[10]-v[12]-2,v[12]*v[13]+v[9]-3*v[10],2*v[3]*v[9]-v[9]**2-6*v[3]*v[13]+4*v[5]*v[13]+4*v[11]-6*v[12]+4*v[14]-16]
T3=[h-s.Rational(1,8),v[11]-4,v[2]**2-1,v[13]-v[2],v[7]+2*v[2],v[9]-2*v[2],v[12]+2,v[4]-1,v[5]-s.Rational(1,2),v[6],v[8],v[10],v[14]];folder=Path('work/1055_double110_small_necessary_powers');folder.mkdir(exist_ok=True);env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';report={}
def fmt(pp):
 terms=[]
 for mon,co in s.Poly(pp,*v,h,domain=s.QQ).terms():
  word='*'.join(str(var)+('^'+str(e)if e>1 else'')for var,e in zip((*v,h),mon)if e);terms.append(str(co)+('*'+word if word else''))
 return '+'.join(terms).replace('+-','-')or'0'
for name,TT in(('off0',targets),('off3',T3)):
 G=(Path('work/1047_double110_modular_exact_network')/('double3_lambda110_'+name+'_basis.txt')).read_text().strip();p=folder/(name+'.sing');p.write_text('ring r=0,('+','.join(map(str,v))+',h),dp;ideal G=std(ideal('+G+'));ideal T='+','.join(fmt(pp)for pp in TT)+';intvec POW;int nn;int kk;for(int j=1;j<=ncols(T);j++){nn=0;for(kk=1;kk<=4;kk++){if(reduce(T[j]^kk,G)==0){nn=kk;break;}}POW[j]=nn;}print("POWERS");POW;print("DONE");quit;\n');r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','--cpus=1','-q',str(p)],env=env,text=True,capture_output=True,timeout=30);assert r.returncode==0 and'DONE'in r.stdout and not r.stderr.strip()and not any(x.lstrip().startswith('?')for x in r.stdout.splitlines());powers=[int(q)for q in re.search(r'POWERS\s+([0-9,]+)',r.stdout).group(1).split(',')];print(name,powers,flush=True);assert len(powers)==len(TT)and all(powers);report[name]=[{'target':str(pol),'power':power}for pol,power in zip(TT,powers)]
Path('research_inputs/scalar_quarter_finite_three_double_lambda110_necessary.json').write_text(json.dumps(report,indent=2)+'\n')
