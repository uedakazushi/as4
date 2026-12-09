"""Exact characteristic-zero unit replay, after QQ necessity has been established."""
import hashlib,os,resource,shutil,subprocess,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def verify_saturation(initial, necessary, variables, units, indices):
    assert indices and len(indices)==len(set(indices)) and all(j in units for j in indices)
    low=[p for p in necessary if max(map(sum,p))<=3]
    assert low and all(p for p in low)
    def fmt(p):return str(p).replace('**','^')
    names=','.join(map(str,variables))+',support_inverse'
    invert='*'.join(str(variables[j])for j in indices)
    script='ring r=0,('+names+'),dp;\nideal J='+','.join(fmt(p)for p in low+initial)+',support_inverse*'+invert+'-1;\n'
    script+='ideal G=slimgb(J);\nif(size(G)!=1){ERROR("Unit basis expected");}\nif(G[1]!=1){ERROR("Unit polynomial expected");}\nideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Input reduction failed");}}\nprint("TWELVE_EXACT_UNIT_REPLAY_PASS");quit;\n'
    singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or'/workspace/as4-cas/root/usr/bin/Singular'
    assert Path(singular).is_file(),'Singular4.4.1 is required for this explicitly CAS-dependent final step'
    env=os.environ.copy();lib=Path(singular).resolve().parent.parent/'lib/x86_64-linux-gnu'
    if lib.exists():env['LD_LIBRARY_PATH']=str(lib)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(lib/'singular/MOD')
    version=subprocess.run([singular,'--dump-versiontuple'],env=env,text=True,capture_output=True,timeout=10)
    assert version.returncode==0 and version.stdout.strip().startswith('4.4.1'),version.stdout+version.stderr
    def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    with tempfile.TemporaryDirectory(prefix='as4-twelve-unit-')as folder:
        path=Path(folder)/'input.sing';path.write_text(script)
        result=subprocess.run([singular,'-q',str(path)],env=env,text=True,capture_output=True,timeout=60,preexec_fn=limit)
        assert result.returncode==0 and 'TWELVE_EXACT_UNIT_REPLAY_PASS'in result.stdout and not result.stderr.strip() and not any(line.lstrip().startswith('?')for line in result.stdout.splitlines()),result.stdout[-3000:]+result.stderr[-1000:]
    target=ROOT/'certificates/scalar_quarter_twelve_exact_unit_replay.sing';target.write_text(script)
    print('TWELVE_EXACT_UNIT_REPLAY_PASS',len(low),'certified low-degree equations',flush=True)
    return {'status':'PASS','singular_version':version.stdout.strip(),'script_sha256':hashlib.sha256(script.encode()).hexdigest(),'low_degree_equations':len(low),'original_equations':len(initial),'inverted_variables':[str(variables[j])for j in indices],'ring':'QQ with global degree-reverse-lexicographic order','method':'Exact Singular4.4.1 slimgb unit basis replay;original Pfaffians plus certified necessary equations and a proven support-unit inverse.','output':result.stdout.strip()}
