"""Strict Singular modular standard-basis replay with deterministic exactness.

Singular's modular library uses local TCP sockets for its worker even with
one CPU. The execution sandbox must permit localhost networking. No remote
service is contacted by these scripts.
"""
import hashlib
import os
from pathlib import Path
import re
import resource
import shutil
import signal
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def replay_modular(script, name, subdir, marker, timeout=180):
    assert 'modGB("slimgb",J,1)' in script
    assert 'modGB("slimgb",J,0)' not in script
    assert not re.search(r'<=\s*size\((REDT|RED|ORIGINAL|ORIG)\)', script)
    singular = (os.environ.get('AS4_SINGULAR') or shutil.which('Singular')
                or '/workspace/as4-cas/root/usr/bin/Singular')
    assert Path(singular).is_file()
    env = os.environ.copy()
    lib = Path(singular).resolve().parent.parent/'lib/x86_64-linux-gnu'
    if lib.exists():
        env['LD_LIBRARY_PATH'] = str(lib)+(':'+env['LD_LIBRARY_PATH']
                                         if env.get('LD_LIBRARY_PATH') else '')
        env['SINGULAR_PROCS_DIR'] = str(lib/'singular/MOD')
    version = subprocess.run([singular, '--dump-versiontuple'], env=env,
                             text=True, capture_output=True, timeout=10)
    assert version.returncode == 0 and version.stdout.strip().startswith('4.4.1')

    def limit():
        resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))

    with tempfile.TemporaryDirectory(prefix='as4-exact-modular-') as folder:
        source = Path(folder)/'input.sing'
        source.write_text(script)
        process = subprocess.Popen(
            [singular, '--cpus=1', '--threads=1', '--flint-threads=1', '-q', str(source)],
            env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            preexec_fn=limit, start_new_session=True)
        try:
            stdout, stderr = process.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.communicate()
            raise AssertionError(name+': modular exact replay timed out')
        assert (process.returncode == 0 and marker in stdout and not stderr.strip()
                and not any(line.lstrip().startswith('?') for line in stdout.splitlines())), (
                    name+'\n'+stdout[-3000:]+stderr[-1000:])
    target = ROOT/'certificates'/subdir/(name+'.sing')
    target.parent.mkdir(exist_ok=True)
    target.write_text(script)
    print(marker, name, flush=True)
    return {'case': name, 'singular_version': version.stdout.strip(),
            'algorithm': 'modGB(slimgb,J,1): deterministic exactness, one CPU',
            'script_sha256': hashlib.sha256(script.encode()).hexdigest(),
            'script': str(target.relative_to(ROOT)),
            'local_TCP_worker': True}
