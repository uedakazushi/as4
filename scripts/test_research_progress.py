#!/usr/bin/env python3
"""Focused milestone/route regressions; fixture proofs and verifiers only.

No model, network, or historical mathematical verification suite is invoked.
These tests establish runtime behavior, not the truth of a mathematical claim.
"""
import json
from pathlib import Path
import tempfile
import unittest

from research_progress import (MILESTONE_KINDS, ProgressGate, is_new_milestone,
                               milestone_record, select_alternative, validate_routes,
                               validation_commands)
import test_research_cycle as runtime_fixture


def event(revision=1, ident=None, summary=None, evidence=None, kind='independent_audit'):
    return {'revision': revision, 'id': ident or f'audit-{revision}', 'kind': kind,
            'summary': summary or f'Test-only audit result {revision}; no mathematical assertion.',
            'evidence': evidence or ['research/audit.md']}


class MilestoneContractTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix='as4-milestone-test-')
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        (self.root / 'research').mkdir()
        (self.root / 'research/audit.md').write_text('Test fixture, not a proof.\n')

    def test_supported_events_reference_real_evidence(self):
        for kind in MILESTONE_KINDS:
            with self.subTest(kind=kind):
                record = milestone_record(event(kind=kind), self.root)
                self.assertTrue(is_new_milestone(None, record))

    def test_malformed_and_administrative_events_are_rejected(self):
        invalid = [
            {'revision': True}, {'revision': 0}, {'revision': '1'},
            {'id': ' '}, {'summary': ''}, {'kind': 'compression'},
            {'kind': 'new_checksum'}, {'kind': ['theorem_verified']},
            {'evidence': []}, {'evidence': ['research/missing.tex']},
            {'evidence': ['../outside.tex']}, {'evidence': [str(self.root / 'research/audit.md')]},
            {'evidence': ['research/STATE.json']},
            {'evidence': ['.research-runtime/audit.md']},
            {'evidence': ['research/audit.md', 'research/audit.md']},
        ]
        for change in invalid:
            with self.subTest(change=change):
                with self.assertRaises(ValueError):
                    milestone_record(event() | change, self.root)

    def test_symlink_to_external_evidence_is_rejected(self):
        with tempfile.TemporaryDirectory(prefix='as4-external-evidence-') as directory:
            external = Path(directory) / 'audit.md'
            external.write_text('External fixture.\n')
            (self.root / 'research/link.md').symlink_to(external)
            with self.assertRaises(ValueError):
                milestone_record(event(evidence=['research/link.md']), self.root)

    def test_same_revision_edits_do_not_reset_stagnation(self):
        gate = ProgressGate(event())
        corrected = event(summary='Reworded test-only result; unchanged mathematical content.')
        self.assertFalse(gate.record_round('A', corrected))
        self.assertEqual(gate.blocked_rounds('A'), 1)
        self.assertFalse(gate.record_round('A', corrected))
        self.assertEqual(gate.blocked_rounds('A'), 2)

    def test_relabelled_replayed_and_backward_events_are_rejected(self):
        first = event()
        invalid = [event(2, ident=first['id']), event(2, summary=first['summary']),
                   event(1, ident='different'), event(1, kind='structural_reduction'),
                   None]
        for after in invalid:
            with self.subTest(after=after):
                with self.assertRaises(ValueError):
                    is_new_milestone(first, after)
        with self.assertRaises(ValueError):
            is_new_milestone(event(2), first)
        with self.assertRaises(ValueError):
            is_new_milestone(event(2), event(3, ident='audit-1'), {'audit-1', 'audit-2'})

    def test_verified_new_declaration_reopens_routes_and_persists_ids(self):
        gate = ProgressGate(event())
        gate.record_round('A', event())
        gate.record_round('B', event())
        restored = ProgressGate.restore({'progress_gate': gate.checkpoint()}, event(2), 'B')
        self.assertEqual(restored.counts, {'A': 1, 'B': 1})
        # The caller may observe the external declaration only after verification.
        self.assertTrue(restored.observe(event(2)))
        self.assertEqual(restored.counts, {})
        self.assertEqual(restored.seen_ids, {'audit-1', 'audit-2'})

    def test_legacy_counter_survives_content_fingerprint_change(self):
        gate = ProgressGate.restore({'workspace_fingerprint': 'old',
                                     'consecutive_no_progress': 2}, None, 'A')
        self.assertEqual(gate.blocked_rounds('A'), 2)

    def test_alternative_requires_dependencies_prompt_and_fresh_route(self):
        (self.root / 'prompts').mkdir()
        (self.root / 'prompts/alternative.md').write_text('Try a different fixture method.\n')
        prompt = 'prompts/alternative.md'
        tasks = [
            {'id': 'A', 'status': 'ready', 'depends_on': [],
             'alternative_task_ids': ['DONE', 'BLOCKED', 'WAITING', 'NO-PROMPT', 'TRIED', 'PLANNED', 'B']},
            {'id': 'DONE', 'status': 'complete', 'depends_on': [], 'prompt': prompt},
            {'id': 'BLOCKED', 'status': 'blocked', 'depends_on': [], 'prompt': prompt},
            {'id': 'WAITING', 'status': 'ready', 'depends_on': ['A'], 'prompt': prompt},
            {'id': 'NO-PROMPT', 'status': 'ready', 'depends_on': []},
            {'id': 'TRIED', 'status': 'ready', 'depends_on': [], 'prompt': prompt},
            {'id': 'PLANNED', 'status': 'planned', 'depends_on': ['DONE'], 'prompt': prompt,
             'activation_condition': 'A specific proof obligation must first justify this route.'},
            {'id': 'B', 'status': 'ready', 'depends_on': ['DONE'], 'prompt': prompt},
        ]
        state = {'tasks': tasks}
        self.assertEqual(select_alternative(self.root, state, 'A', ['A', 'TRIED'])['id'], 'B')
        self.assertIsNone(select_alternative(self.root, state, 'A', ['A', 'TRIED', 'B']))
        tasks[-2]['status'] = 'ready'  # Deliberate activation after reviewing the condition.
        self.assertEqual(select_alternative(self.root, state, 'A', ['A', 'TRIED', 'B'])['id'], 'PLANNED')
        tasks[0]['alternative_task_ids'].append('unknown')
        with self.assertRaises(ValueError):
            validate_routes(state)

    def test_task_order_supplies_fallback_without_bypassing_dependencies(self):
        (self.root / 'prompts').mkdir()
        (self.root / 'prompts/task.md').write_text('Fixture task.\n')
        common = {'status': 'ready', 'prompt': 'prompts/task.md', 'depends_on': []}
        state = {'tasks': [dict(common, id='A'), dict(common, id='WAIT', depends_on=['A']),
                           dict(common, id='B'), dict(common, id='C')],
                 'task_order': ['WAIT', 'A', 'B', 'C']}
        self.assertEqual(select_alternative(self.root, state, 'A', [])['id'], 'B')
        self.assertEqual(select_alternative(self.root, state, 'A', ['B'])['id'], 'C')
        self.assertIsNone(select_alternative(self.root, state, 'A', ['B', 'C']))
        state['task_order'].append('unknown')
        with self.assertRaises(ValueError):
            validate_routes(state)

    def test_validation_schema_requires_local_scripts_and_explicit_empty_reason(self):
        (self.root / 'check.py').write_text('# Fixture.\n')
        good = {'id': 'A', 'validation_commands': [['python', 'check.py', '--fixture']]}
        self.assertEqual(validation_commands(self.root, good), good['validation_commands'])
        for commands in ([['bash', '-c', 'true']], [['python', '-c', 'pass']],
                         [['python', '../check.py']], [['python', 'missing.py']], [], None):
            with self.subTest(commands=commands):
                with self.assertRaises(ValueError):
                    validation_commands(self.root, {'id': 'A', 'validation_commands': commands})
        self.assertEqual(validation_commands(self.root, {'id': 'A', 'validation_commands': [],
                                                       'validation_note': 'Manual proof audit.'}), [])


class MilestoneRuntimeTests(unittest.TestCase):
    def setUp(self):
        self.fixture = runtime_fixture.RuntimeTests()
        self.fixture.setUp()
        self.addCleanup(self.fixture.tearDown)
        self.root = self.fixture.root

    def read_state(self):
        return json.loads((self.root / 'research/STATE.json').read_text())

    def write_state(self, state):
        (self.root / 'research/STATE.json').write_text(json.dumps(state))

    def routes(self, count=2, commit=False):
        state = self.read_state()
        for number in range(2, count + 1):
            ident = f'T{number}'
            prompt = f'prompts/{ident}.md'
            (self.root / prompt).write_text(f'UNIQUE METHOD FOR {ident}\n')
            state['tasks'].append({'id': ident, 'status': 'ready', 'depends_on': [],
                                   'prompt': prompt})
        for index, task in enumerate(state['tasks']):
            # Back edges deliberately exercise prevention of route ping-pong.
            task['alternative_task_ids'] = [x['id'] for x in state['tasks'][:index]]
            if index + 1 < count:
                task['alternative_task_ids'].append(state['tasks'][index + 1]['id'])
        self.write_state(state)
        if commit:
            self.fixture.git('add', '.')
            self.fixture.git('commit', '-qm', 'fixture route definitions')

    def test_file_activity_without_a_milestone_stops(self):
        result = self.fixture.run_driver('activity', '--rounds', '4')
        self.assertEqual(result.returncode, 3, result.stderr)
        summary = self.fixture.last()
        self.assertEqual(len(summary['rounds']), 2)
        self.assertTrue(all(x['research_content_changed'] for x in summary['rounds']))
        self.assertTrue(all(not x['declared_mathematical_progress'] for x in summary['rounds']))
        self.assertIn('Legacy state is supported', result.stderr)

    def test_unrelated_edits_cannot_clear_a_reached_limit(self):
        first = self.fixture.run_driver('activity', '--rounds', '2')
        self.assertEqual(first.returncode, 3, first.stderr)
        (self.root / 'README.md').write_text('Only formatting changed.\n')
        (self.root / 'code/discovery.py').write_text('# New checksum, no mathematical milestone.\n')
        again = self.fixture.run_driver('progress')
        self.assertEqual(again.returncode, 3, again.stderr)
        self.assertEqual(self.fixture.last()['rounds'], [])
        self.assertEqual(self.read_state()['test_round'], 2)

    def test_selected_alternative_prompts_run_once_before_clean_stop(self):
        self.routes(count=3)
        result = self.fixture.run_driver('activity', '--rounds', '8', '--no-progress-limit', '1')
        self.assertEqual(result.returncode, 3, result.stderr)
        summary = self.fixture.last()
        self.assertEqual([x['task'] for x in summary['rounds']], ['T1', 'T2', 'T3'])
        for record in summary['rounds'][1:]:
            prompt = (self.root / '.research-runtime' / record['run_id'] / 'prompt.txt').read_text()
            self.assertIn('UNIQUE METHOD FOR ' + record['task'], prompt)
        self.assertEqual(summary['progress_gate']['blocked_rounds_by_task'], {'T1': 1, 'T2': 1, 'T3': 1})
        self.assertEqual(summary['rounds'][-1]['status'], 'validated_checkpoint')
        again = self.fixture.run_driver('activity', '--no-progress-limit', '1')
        self.assertEqual(again.returncode, 3, again.stderr)
        self.assertEqual(self.fixture.last()['rounds'], [])

    def test_final_round_checkpoints_switch_and_resumes_selected_task(self):
        self.routes()
        first = self.fixture.run_driver('activity', '--no-progress-limit', '1')
        self.assertEqual(first.returncode, 0, first.stderr)
        state = self.read_state()
        self.assertEqual(state['next_task_id'], 'T2')
        self.assertEqual(state['tasks'][1]['status'], 'ready')
        self.assertIn('`T2`', (self.root / 'research/HANDOFF.md').read_text())
        second = self.fixture.run_driver('activity', '--no-progress-limit', '1')
        self.assertEqual(second.returncode, 3, second.stderr)
        self.assertEqual([x['task'] for x in self.fixture.last()['rounds']], ['T2'])

    def test_driver_uses_global_task_order_when_no_explicit_alternative_exists(self):
        self.routes(count=3)
        state = self.read_state()
        for task in state['tasks']:
            task.pop('alternative_task_ids', None)
        state['task_order'] = ['T1', 'T3', 'T2']
        self.write_state(state)
        result = self.fixture.run_driver('activity', '--rounds', '8', '--no-progress-limit', '1')
        self.assertEqual(result.returncode, 3, result.stderr)
        self.assertEqual([x['task'] for x in self.fixture.last()['rounds']], ['T1', 'T3', 'T2'])

    def test_planned_conditional_tasks_wait_for_deliberate_activation(self):
        self.routes(count=3)
        state = self.read_state()
        state['task_order'] = ['T1', 'T2', 'T3']
        for task in state['tasks'][1:]:
            task['status'] = 'planned'
            task['activation_condition'] = 'Review the mathematical reason before marking ready.'
        self.write_state(state)
        stopped = self.fixture.run_driver('activity', '--rounds', '4', '--no-progress-limit', '1')
        self.assertEqual(stopped.returncode, 3, stopped.stderr)
        self.assertEqual([x['task'] for x in self.fixture.last()['rounds']], ['T1'])
        state = self.read_state()
        self.assertEqual([task['status'] for task in state['tasks'][1:]], ['planned', 'planned'])
        state['tasks'][2]['status'] = 'ready'
        self.write_state(state)
        resumed = self.fixture.run_driver('activity', '--no-progress-limit', '1')
        self.assertEqual(resumed.returncode, 3, resumed.stderr)
        self.assertEqual([x['task'] for x in self.fixture.last()['rounds']], ['T3'])
        self.assertEqual(self.read_state()['tasks'][1]['status'], 'planned')

    def test_switch_and_stop_are_committed_on_main_when_requested(self):
        self.routes(commit=True)
        first = self.fixture.run_driver('activity', '--no-progress-limit', '1', '--commit')
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertEqual(self.fixture.git('status', '--porcelain').stdout.strip(), '')
        second = self.fixture.run_driver('activity', '--no-progress-limit', '1', '--commit')
        self.assertEqual(second.returncode, 3, second.stderr)
        self.assertIsNotNone(self.fixture.last()['rounds'][0]['commit'])
        self.assertEqual(self.fixture.git('status', '--porcelain').stdout.strip(), '')
        self.assertEqual(self.fixture.git('branch', '--show-current').stdout.strip(), 'main')

    def test_new_alternative_can_be_added_after_a_clean_stop(self):
        stopped = self.fixture.run_driver('activity', '--no-progress-limit', '1')
        self.assertEqual(stopped.returncode, 3, stopped.stderr)
        self.routes()
        resumed = self.fixture.run_driver('activity', '--no-progress-limit', '1')
        self.assertEqual(resumed.returncode, 3, resumed.stderr)
        self.assertEqual([x['task'] for x in self.fixture.last()['rounds']], ['T2'])

    def test_failure_does_not_accept_an_unverified_declaration_on_restart(self):
        failed = self.fixture.run_driver('verifier_fail')
        self.assertEqual(failed.returncode, 5, failed.stderr)
        self.assertIsNone(self.fixture.last()['progress_gate']['milestone'])
        again = self.fixture.run_driver('activity')
        self.assertEqual(again.returncode, 5, again.stderr)
        self.assertEqual(self.fixture.last()['rounds'], [])
        self.assertIsNone(self.fixture.last()['progress_gate']['milestone'])
        self.assertEqual(self.read_state()['test_round'], 1)

    def test_a_verified_external_milestone_can_reopen_an_exhausted_route(self):
        stopped = self.fixture.run_driver('activity', '--no-progress-limit', '1')
        self.assertEqual(stopped.returncode, 3, stopped.stderr)
        state = self.read_state()
        state['progress'] = event(evidence=['code/discovery.py'])
        self.write_state(state)
        resumed = self.fixture.run_driver('progress', '--no-progress-limit', '1')
        self.assertEqual(resumed.returncode, 0, resumed.stderr)
        self.assertIn('resumed_milestone_verification', self.fixture.last())
        self.assertEqual(self.fixture.last()['progress_gate']['blocked_rounds_by_task'], {})

    def test_exhausted_route_stops_without_erasing_a_corrupt_runtime_checkpoint(self):
        self.fixture.run_driver('activity', '--no-progress-limit', '1')
        path = self.root / '.research-runtime/last.json'
        original = '{invalid runtime checkpoint'
        path.write_text(original)
        result = self.fixture.run_driver('activity')
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertEqual(path.read_text(), original)
        self.assertFalse((self.root / '.research-runtime/lock').exists())


if __name__ == '__main__':
    unittest.main(verbosity=2)
