#!/usr/bin/env python3
"""Operational tests with a fake Codex executable; no model/API/network calls.

These tests exercise failure boundaries, process handling, Git safety and local
checkpointing. They provide no evidence for any mathematical assertion.
"""
from pathlib import Path
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import unittest

SCRIPTS = Path(__file__).resolve().parent

FAKE = r'''#!/usr/bin/env python3
import json, os, pathlib, subprocess, sys, time
root=pathlib.Path.cwd()
mode=os.environ.get('AS4_FAKE_MODE','progress')
sys.stdin.read()
(root/'.research-runtime/fake-args.json').write_text(json.dumps(sys.argv[1:]))
if mode=='timeout':
    child_code="from pathlib import Path\nimport time\np=Path('.research-runtime/heartbeat')\nn=0\nwhile True:\n n+=1\n p.write_text(str(n))\n time.sleep(.02)\n"
    child=subprocess.Popen([sys.executable,'-c',child_code])
    (root/'.research-runtime/fake-child.pid').write_text(str(child.pid))
    time.sleep(30)
if mode=='agent_fail':
    (root/'code/partial_attempt.py').write_text('# Preserved partial attempt\n')
    sys.exit(17)
state_path=root/'research/STATE.json'
state=json.loads(state_path.read_text())
state['test_round']=state.get('test_round',0)+1
state['last_checkpoint']='test-'+str(state['test_round'])
if mode in ('progress','verifier_fail','head_change'):
    revision=state.get('progress',{}).get('revision',0)+1
    state['progress']={'revision':revision, 'id':'fixture-'+str(revision),
                      'kind':'independent_audit',
                      'summary':'Test-only audit fixture '+str(revision)+'; no mathematical assertion.',
                      'evidence':['code/discovery.py']}
if mode=='weaken_verifier':
    state['tasks'][0]['validation_commands']=[]
    state['tasks'][0]['validation_note']='Fixture attempts to drop its failing check.'
state_path.write_text(json.dumps(state))
if mode!='missing_handoff':
    (root/'research/HANDOFF.md').write_text('Checkpoint '+str(state['test_round']))
if mode not in ('no_progress','missing_handoff'):
    (root/'code/discovery.py').write_text('# Test-only artifact '+str(state['test_round'])+'\n')
if mode in ('verifier_fail','weaken_verifier'):
    (root/'code/FAIL').write_text('test-only trigger')
if mode=='head_change':
    subprocess.run(['git','commit','--allow-empty','-qm','unexpected agent commit'],check=True)
out=pathlib.Path(sys.argv[sys.argv.index('--output-last-message')+1])
out.write_text('Test double completed. This is not a model or mathematical result.')
print(json.dumps({'type':'thread.started','thread_id':'test-only'}))
print(json.dumps({'type':'turn.completed','usage':{'input_tokens':0,'output_tokens':0}}))
'''


class RuntimeTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='as4-driver-test-')
        self.base = Path(self.tmp.name)
        self.root = self.base / 'project'
        for name in ('code', 'scripts', 'research', 'prompts'):
            (self.root / name).mkdir(parents=True, exist_ok=True)
        for name in ('check_project.py', 'research_cycle.py', 'research_progress.py'):
            shutil.copy2(SCRIPTS / name, self.root / 'scripts' / name)
        (self.root / '.gitignore').write_text('.research-runtime/\n__pycache__/\n')
        (self.root / 'AGENTS.md').write_text('Test project, main only.\n')
        (self.root / 'requirements.txt').write_text('')
        for name in ('verify_qv.py', 'verify_boundary.py', 'verify_spectral.py'):
            (self.root / 'code' / name).write_text('# Test fixture, not real verifier.\n')
        (self.root / 'code/run_all.py').write_text(
            'from pathlib import Path\nraise SystemExit(9 if Path("code/FAIL").exists() else 0)\n')
        (self.root / 'prompts/CONTINUE.md').write_text('Advance one fixture task.\n')
        state = {'schema_version': 1, 'project_status': 'active', 'next_task_id': 'T1',
                 'tasks': [{'id': 'T1', 'status': 'ready', 'depends_on': [],
                            'prompt': 'prompts/CONTINUE.md',
                            'validation_commands': [['python', 'code/run_all.py']]}], 'last_checkpoint': None}
        (self.root / 'research/STATE.json').write_text(json.dumps(state))
        (self.root / 'research/HANDOFF.md').write_text('Initial fixture.\n')
        self.fake = self.base / 'fake-codex'
        self.fake.write_text(FAKE)
        self.fake.chmod(0o755)
        self.git('init', '-q', '-b', 'main')
        self.git('config', 'user.name', 'Runtime fixture')
        self.git('config', 'user.email', 'runtime-fixture@example.invalid')
        self.git('add', '.')
        self.git('commit', '-qm', 'fixture baseline')
        self.initial_head = self.git('rev-parse', 'HEAD').stdout.strip()

    def tearDown(self):
        self.tmp.cleanup()

    def git(self, *args):
        return subprocess.run(['git', *args], cwd=self.root, text=True,
                              capture_output=True, check=True)

    def run_driver(self, mode='progress', *extra):
        env = os.environ.copy()
        env['AS4_FAKE_MODE'] = mode
        command = [sys.executable, str(self.root / 'scripts/research_cycle.py'),
                   '--root', str(self.root), '--codex', str(self.fake),
                   '--minutes', '0.1', '--verification-minutes', '0.1', *extra]
        return subprocess.run(command, env=env, text=True, capture_output=True, timeout=15)

    def last(self):
        return json.loads((self.root / '.research-runtime/last.json').read_text())

    def test_progress_and_preserved_configuration(self):
        result = self.run_driver('progress', '--rounds', '2')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(len(self.last()['rounds']), 2)
        self.assertTrue(all(x['research_content_changed'] for x in self.last()['rounds']))
        self.assertEqual(self.git('rev-parse', 'HEAD').stdout.strip(), self.initial_head)
        args = json.loads((self.root / '.research-runtime/fake-args.json').read_text())
        self.assertEqual(args[:2], ['exec', '-'])
        self.assertEqual(args[args.index('--sandbox') + 1], 'workspace-write')
        self.assertFalse(any('danger' in x or 'bypass' in x or 'full-auto' in x for x in args))
        self.assertFalse((self.root / '.research-runtime/lock').exists())

    def test_state_only_activity_stops(self):
        result = self.run_driver('no_progress', '--rounds', '4')
        self.assertEqual(result.returncode, 3, result.stderr)
        self.assertEqual(len(self.last()['rounds']), 2)
        self.assertTrue(all(not x['research_content_changed'] for x in self.last()['rounds']))

    def test_no_progress_count_survives_fresh_invocations(self):
        first = self.run_driver('no_progress')
        self.assertEqual(first.returncode, 0, first.stderr)
        second = self.run_driver('no_progress')
        self.assertEqual(second.returncode, 3, second.stderr)
        self.assertEqual(self.last()['consecutive_no_progress'], 2)
        third = self.run_driver('no_progress')
        self.assertEqual(third.returncode, 3, third.stderr)
        self.assertEqual(len(self.last()['rounds']), 0)

    def test_failed_verifier_saves_explicit_wip_without_accepting_progress(self):
        result = self.run_driver('verifier_fail', '--commit')
        self.assertEqual(result.returncode, 5, result.stderr)
        self.assertTrue((self.root / 'code/discovery.py').exists())
        self.assertNotEqual(self.git('rev-parse', 'HEAD').stdout.strip(), self.initial_head)
        self.assertEqual(self.git('status', '--porcelain').stdout.strip(), '')
        self.assertIn('WIP unverified', self.git('log', '-1', '--format=%s').stdout)
        self.assertIsNone(self.last()['progress_gate']['milestone'])
        self.assertEqual(self.last()['rounds'][0]['status'], 'wip_checkpoint')
        self.assertEqual(json.loads((self.root / 'research/STATE.json').read_text())['last_checkpoint']['status'], 'wip_unverified')

    def test_agent_failure_preserves_partial_work(self):
        result = self.run_driver('agent_fail', '--commit')
        self.assertEqual(result.returncode, 4, result.stderr)
        self.assertTrue((self.root / 'code/partial_attempt.py').exists())
        self.assertNotEqual(self.git('rev-parse', 'HEAD').stdout.strip(), self.initial_head)
        self.assertEqual(self.last()['rounds'][0]['status'], 'wip_checkpoint')

    def test_selected_checks_cannot_be_dropped_inside_the_cycle(self):
        result = self.run_driver('weaken_verifier', '--commit')
        self.assertEqual(result.returncode, 5, result.stderr)
        self.assertEqual(self.last()['rounds'][0]['status'], 'wip_checkpoint')
        self.assertEqual(self.last()['pending_validation_commands'], [['python', 'code/run_all.py']])
        again = self.run_driver('progress', '--commit')
        self.assertEqual(again.returncode, 5, again.stderr)
        self.assertEqual(self.last()['rounds'], [])
        self.assertEqual(self.last()['pending_validation_commands'], [['python', 'code/run_all.py']])

    def test_explicit_missing_verifier_fails_before_model(self):
        path = self.root / 'research/STATE.json'
        state = json.loads(path.read_text())
        state['tasks'][0]['validation_commands'] = [['python', 'code/missing.py']]
        path.write_text(json.dumps(state))
        result = self.run_driver()
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn('Missing or external validation script', result.stderr)
        self.assertFalse((self.root / 'code/discovery.py').exists())

    def test_contracts_only_audit_is_explicit(self):
        path = self.root / 'research/STATE.json'
        state = json.loads(path.read_text())
        state['tasks'][0]['validation_commands'] = []
        state['tasks'][0]['validation_note'] = 'Fixture source audit; no mathematical verifier configured.'
        path.write_text(json.dumps(state))
        result = self.run_driver()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.last()['rounds'][0]['validation_commands'], [])
        log = self.root / '.research-runtime' / self.last()['rounds'][0]['run_id'] / 'verification.log'
        self.assertNotIn('--verify', log.read_text())

    def test_opt_in_full_suite_does_not_silently_skip_missing_files(self):
        result = self.run_driver('progress', '--full-verify')
        self.assertEqual(result.returncode, 5, result.stderr)
        log = self.root / '.research-runtime' / self.last()['rounds'][0]['run_id'] / 'verification.log'
        self.assertIn('full verification requires missing verifier', log.read_text())
        again = self.run_driver('progress')
        self.assertEqual(again.returncode, 5, again.stderr)
        self.assertEqual(self.last()['rounds'], [])
        self.assertTrue(self.last()['pending_full_verification'])

    def test_verification_timeout_is_saved_as_unverified_wip(self):
        (self.root / 'code/run_all.py').write_text('import time\ntime.sleep(2)\n')
        self.git('add', '.')
        self.git('commit', '-qm', 'slow verifier fixture')
        result = self.run_driver('progress', '--commit', '--verification-minutes', '0.005')
        self.assertEqual(result.returncode, 5, result.stderr)
        self.assertEqual(self.last()['rounds'][0]['status'], 'wip_checkpoint')
        self.assertIsNone(self.last()['progress_gate']['milestone'])
        self.assertEqual(self.git('status', '--porcelain').stdout.strip(), '')

    def test_cycle_timeout_checkpoints_wip_when_requested(self):
        result = self.run_driver('timeout', '--minutes', '0.01', '--commit')
        self.assertEqual(result.returncode, 7, result.stderr)
        self.assertEqual(self.last()['rounds'][0]['status'], 'wip_checkpoint')
        self.assertEqual(self.git('status', '--porcelain').stdout.strip(), '')

    def test_timeout_and_process_group_termination(self):
        result = self.run_driver('timeout', '--minutes', '0.01')
        self.assertEqual(result.returncode, 7, result.stderr)
        self.assertFalse((self.root / '.research-runtime/lock').exists())
        # Observe the actual descendant's activity rather than /proc PID
        # mappings, which can refer to another namespace in hosted sandboxes.
        heartbeat = self.root / '.research-runtime/heartbeat'
        self.assertTrue(heartbeat.exists())
        before = heartbeat.read_text()
        time.sleep(0.12)
        self.assertEqual(heartbeat.read_text(), before)

    def test_lock_rejects_second_writer(self):
        (self.root / '.research-runtime/lock').mkdir(parents=True)
        result = self.run_driver()
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn('Another run', result.stderr)
        self.assertTrue((self.root / '.research-runtime/lock').exists())
        self.assertFalse((self.root / 'code/discovery.py').exists())

    def test_unmerged_index_saves_stopped_checkpoint_and_releases_lock(self):
        oid = self.git('rev-parse', 'HEAD:code/run_all.py').stdout.strip()
        entries = f'0 {"0" * len(oid)}\tcode/run_all.py\n'
        entries += ''.join(f'100644 {oid} {stage}\tcode/run_all.py\n'
                           for stage in (1, 2, 3))
        subprocess.run(['git', 'update-index', '--index-info'], input=entries,
                       cwd=self.root, text=True, check=True, capture_output=True)
        before_index = (self.root / '.git/index').read_bytes()
        before_work = (self.root / 'code/run_all.py').read_bytes()
        result = self.run_driver('progress', '--commit')
        self.assertEqual(result.returncode, 8, result.stderr)
        self.assertNotIn('Traceback', result.stderr)
        self.assertIn('unmerged index', result.stderr)
        self.assertEqual(self.last()['status'], 'stopped')
        self.assertIn('unmerged index', self.last()['workspace_fingerprint_error'])
        self.assertNotIn('workspace_fingerprint', self.last())
        self.assertFalse((self.root / '.research-runtime/lock').exists())
        self.assertFalse((self.root / 'code/discovery.py').exists())
        self.assertEqual(before_index, (self.root / '.git/index').read_bytes())
        self.assertEqual(before_work, (self.root / 'code/run_all.py').read_bytes())
        self.assertEqual(self.git('rev-parse', 'HEAD').stdout.strip(), self.initial_head)

    def test_non_main_rejected_without_switch(self):
        # A branch is created only inside this disposable test fixture.
        self.git('switch', '-qc', 'fixture-only')
        result = self.run_driver()
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertEqual(self.git('branch', '--show-current').stdout.strip(), 'fixture-only')

    def test_validated_direct_main_commit(self):
        result = self.run_driver('progress', '--commit')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotEqual(self.git('rev-parse', 'HEAD').stdout.strip(), self.initial_head)
        self.assertEqual(self.git('status', '--porcelain').stdout.strip(), '')
        self.assertEqual(self.git('branch', '--show-current').stdout.strip(), 'main')

    def test_unexpected_remote_rejected_before_network(self):
        self.git('remote', 'add', 'origin', 'https://github.com/another-owner/wrong.git')
        result = self.run_driver('progress', '--commit', '--push', '--expected-remote', 'uedakazushi/as4')
        self.assertEqual(result.returncode, 8, result.stderr)
        self.assertIn('does not match', result.stderr)
        self.assertFalse((self.root / 'code/discovery.py').exists())

    def test_missing_checkpoint_rejected(self):
        result = self.run_driver('missing_handoff')
        self.assertEqual(result.returncode, 6, result.stderr)

    def test_inner_git_commit_rejected(self):
        result = self.run_driver('head_change')
        self.assertEqual(result.returncode, 8, result.stderr)
        self.assertIn('changed HEAD', result.stderr)

    def test_ineligible_next_task_rejected(self):
        path = self.root / 'research/STATE.json'
        state = json.loads(path.read_text())
        state['tasks'][0]['status'] = 'complete'
        path.write_text(json.dumps(state))
        result = self.run_driver()
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn('not eligible', result.stderr)
        self.assertFalse((self.root / 'code/discovery.py').exists())

    def test_unresolved_dependency_rejected(self):
        path = self.root / 'research/STATE.json'
        state = json.loads(path.read_text())
        state['tasks'].append({'id':'T0', 'status':'in_progress', 'depends_on':[]})
        state['tasks'][0]['depends_on'] = ['T0']
        path.write_text(json.dumps(state))
        result = self.run_driver()
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn('incomplete dependencies', result.stderr)


if __name__ == '__main__':
    unittest.main(verbosity=2)


