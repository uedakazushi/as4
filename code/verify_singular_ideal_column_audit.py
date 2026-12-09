"""Independent replay of the complete-column repair and its retained negative case."""
import gzip,json,hashlib,re,resource,subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from scalar_quarter_nonreduced_211_cas import replay, singular_runtime
ROOT=Path(__file__).resolve().parents[1];records=json.loads(gzip.decompress((ROOT/'certificates/singular_ideal_column_audit.json.gz').read_bytes()))['records'];assert len(records)==91
assert sum(r['expected_status']=='VALID'for r in records)==90
singular, env, _ = singular_runtime()
def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
def execute(source):
    with TemporaryDirectory(prefix='as4-ideal-columns-')as folder:
        path=Path(folder)/'input.sing';path.write_text(source)
        result=subprocess.run([singular,'-q',str(path)],env=env,capture_output=True,text=True,timeout=65,preexec_fn=limit)
    assert result.returncode==0 and not result.stderr.strip()
    return result.stdout
def verify(record):
    original=record['original_source'];fixed=record['fixed_source'];assert hashlib.sha256(original.encode()).hexdigest()==record['original_sha256'];assert hashlib.sha256(fixed.encode()).hexdigest()==record['fixed_sha256']
    assert re.sub(r'<=size\((REDT|RED|ORIGINAL|ORIG)\)',r'<=ncols(\1)',original)==fixed
    output=execute(fixed);errors=[line for line in output.splitlines()if line.lstrip().startswith('?')]
    assert all(marker in output for marker in record['markers'])
    if record['expected_status']=='VALID':
        assert not errors, record['certificate']+'\n'+output
        active = ROOT / 'certificates' / record['certificate']
        assert active.read_bytes() == fixed.encode(), f'Active CAS input differs from validated source: {active}'
    else:
        assert errors==['   ? Target']
        legacy=execute(original);assert not any(line.lstrip().startswith('?')for line in legacy.splitlines());assert all(marker in legacy for marker in record['markers'])
        try:replay(original,'must_reject_ambiguous_loop')
        except AssertionError as error:assert 'Incomplete ideal-column loop'in str(error)
        else:raise AssertionError('Incomplete-column source was accepted')
    return {'certificate':record['certificate'],'expected_status':record['expected_status'],'fixed_sha256':record['fixed_sha256'],'status':'PASS'}
with ThreadPoolExecutor(max_workers=4)as pool:reports=list(pool.map(verify,records))
certificate={'status':'PASS','scope':'All90valid saved membership/unit scripts revalidated with ncols;one discarded false v8 necessity rejected,while legacy size loop demonstrably missed it.','valid_replays':90,'active_valid_scripts_matched':90,'negative_regressions':1,'scope_limit':'This verifies the listed finite Singular snapshot,not all mathematical arguments or global classification.','records':reports}
(ROOT/'certificates/singular_ideal_column_audit_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS:90 complete-column replays and one deliberately rejected false necessity;legacy false acceptance reproduced')
