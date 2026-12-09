"""Fresh source proofs of both axes, and exact coverage of the punctured curve."""
from pathlib import Path
import hashlib, json, shutil, sys, tempfile, time
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'code'))
from first_I_double_cubic_rational_generator_descent import verify_generator_descent_and_tau2_k2
SLUG = 'scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_rational_generator_descent_and_tau2_k2_exclusion'


def main():
    started = time.monotonic()
    ip = ROOT/'research_inputs'/(SLUG+'.json')
    inp = json.load(open(ip))
    for p, h in inp['pinned_sha256'].items():
        assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest() == h, ('PIN_MISMATCH', p)
    for p, status in inp['parents'].items():
        assert json.load(open(ROOT/p))['status'] == status
    scratch = Path(tempfile.mkdtemp(prefix='as4-generator-descent-'))
    try:
        report = verify_generator_descent_and_tau2_k2(ROOT, inp, scratch)
    except BaseException:
        print('FAILED_FRESH_SOURCE_SCRATCH_PRESERVED', scratch, flush=True)
        raise
    else:
        shutil.rmtree(scratch)
    report.update(input_sha256=hashlib.sha256(ip.read_bytes()).hexdigest(),
                  pinned_files=len(inp['pinned_sha256']), limitations=inp['limitations'],
                  seconds=time.monotonic()-started)
    (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(
        json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print(report['status'], report['seconds'], flush=True)


if __name__ == '__main__':
    main()
