"""Strict exact CAS replay used only after reconstructing primitive chart equations."""
import hashlib,os,re,resource,shutil,subprocess,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]

def singular_runtime():
    """Locate the pinned Singular and its matching shared libraries."""
    singular = os.environ.get('AS4_SINGULAR') or shutil.which('Singular') or '/workspace/as4-cas/root/usr/bin/Singular'
    assert Path(singular).is_file(), 'Singular 4.4.1 is required'
    env = os.environ.copy()
    lib = Path(singular).resolve().parent.parent / 'lib/x86_64-linux-gnu'
    if lib.is_dir():
        env['LD_LIBRARY_PATH'] = os.pathsep.join(filter(None, [str(lib), env.get('LD_LIBRARY_PATH')]))
        env['SINGULAR_PROCS_DIR'] = str(lib / 'singular/MOD')
    result = subprocess.run([singular, '--dump-versiontuple'], env=env, capture_output=True, text=True, timeout=10)
    version = result.stdout.strip()
    assert result.returncode == 0 and version.split('.')[:3] == ['4', '4', '1'], result.stdout + result.stderr
    return singular, env, version


def replay(script,name,subdir="nonreduced_211_elimination",marker="NONREDUCED_211_EXACT_REPLAY_PASS",timeout=30,return_stdout=False):
    assert not re.search(r'<=\s*size\((REDT|RED|ORIGINAL|ORIG)\)',script),'Incomplete ideal-column loop:use ncols,not size'
    singular, env, version = singular_runtime()
    def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
    with tempfile.TemporaryDirectory(prefix='as4-nonreduced211-')as folder:
        path=Path(folder)/'input.sing';path.write_text(script);result=subprocess.run([singular,'-q',str(path)],env=env,text=True,capture_output=True,timeout=timeout,preexec_fn=limit)
        assert result.returncode==0 and marker in result.stdout and not result.stderr.strip() and not any(line.lstrip().startswith('?')for line in result.stdout.splitlines()),name+'\n'+result.stdout[-3000:]+result.stderr[-1000:]
    target=ROOT/'certificates'/subdir/f'{name}.sing';target.parent.mkdir(exist_ok=True);target.write_text(script)
    print(marker,name,flush=True)
    record={'case':name,'singular_version':version,'script_sha256':hashlib.sha256(script.encode()).hexdigest(),'script':str(target.relative_to(ROOT))}
    if return_stdout:record['stdout']=result.stdout
    return record
