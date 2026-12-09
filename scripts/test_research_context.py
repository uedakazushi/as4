#!/usr/bin/env python3
"""Small read-only context and incremental-fingerprint regression fixtures."""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from research_context import claim_records, current_context, selected_task
from research_cycle import fingerprint


class FingerprintTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.git('init', '-q')

    def tearDown(self):
        self.temporary.cleanup()

    def git(self, *args):
        return subprocess.run(['git', *args], cwd=self.root, check=True,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE)

    def write(self, name, content):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)
        return path

    def commit(self):
        self.git('add', '-A')
        self.git('-c', 'user.name=Fixture', '-c', 'user.email=fixture@example.invalid',
                 'commit', '-qm', 'fixture')

    def test_edit_revert_rename_and_delete_are_staging_independent(self):
        # The read-only fingerprint must remain conservative even if the
        # user's normal Git settings intentionally trust less file metadata.
        self.git('config', 'core.trustctime', 'false')
        self.git('config', 'core.checkstat', 'minimal')
        path = self.write('proof.tex', b'original')
        old_time = path.stat().st_mtime_ns - 10_000_000_000
        os.utime(path, ns=(old_time, old_time))
        self.commit()
        original = fingerprint(self.root)
        old_stat = path.stat()
        path.write_bytes(b'changed!')  # same length, restored mtime
        os.utime(path, ns=(old_stat.st_atime_ns, old_stat.st_mtime_ns))
        self.assertEqual(self.git('diff-files', '--name-only').stdout, b'')
        edited = fingerprint(self.root)
        self.assertNotEqual(original, edited)
        self.git('add', '-A')
        self.assertEqual(edited, fingerprint(self.root))
        path.write_bytes(b'original')
        self.assertEqual(original, fingerprint(self.root))
        self.git('add', '-A')
        self.assertEqual(original, fingerprint(self.root))
        renamed = path.with_name('renamed.tex')
        path.rename(renamed)
        moved = fingerprint(self.root)
        self.assertNotEqual(original, moved)
        self.git('add', '-A')
        self.assertEqual(moved, fingerprint(self.root))
        renamed.unlink()
        deleted = fingerprint(self.root)
        self.git('add', '-A')
        self.assertEqual(deleted, fingerprint(self.root))
        self.assertNotEqual(deleted, moved)

    def test_filters_modes_and_symlinks_use_git_blob_identity(self):
        self.write('.gitattributes', b'*.txt text eol=lf\n')
        path = self.write('proof.txt', b'line one\r\nline two\r\n')
        link = self.root / 'link'
        link.symlink_to('missing-target')
        before = fingerprint(self.root)
        self.commit()
        self.assertEqual(before, fingerprint(self.root))
        path.write_bytes(b'line one\nline two\n')
        self.assertEqual(before, fingerprint(self.root))
        self.git('update-index', '--assume-unchanged', 'proof.txt')
        path.chmod(0o755)
        executable = fingerprint(self.root)
        self.assertNotEqual(before, executable)
        self.git('update-index', '--no-assume-unchanged', 'proof.txt')
        self.git('add', '-A')
        self.assertEqual(executable, fingerprint(self.root))
        link.unlink()
        link.symlink_to('other-missing-target')
        changed_link = fingerprint(self.root)
        self.assertNotEqual(executable, changed_link)
        self.git('add', '-A')
        self.assertEqual(changed_link, fingerprint(self.root))

    def test_unchanged_large_file_reuses_index_without_writing_it(self):
        self.write('certificates/large.bin', b'x' * (1024 * 1024))
        self.commit()
        index = self.root / '.git/index'
        before = index.read_bytes()
        original_run = subprocess.run
        commands = []

        def observed(command, *args, **kwargs):
            commands.append(command)
            return original_run(command, *args, **kwargs)

        with patch('research_cycle.subprocess.run', side_effect=observed):
            first = fingerprint(self.root)
            second = fingerprint(self.root)
        self.assertEqual(first, second)
        self.assertEqual(before, index.read_bytes())
        self.assertFalse(any('hash-object' in argv for argv in commands))

    def test_research_activity_excludes_state_and_handoff_only(self):
        self.write('research/STATE.json', b'{}')
        self.write('research/HANDOFF.md', b'first')
        self.write('research/proofs/proof.tex', b'proof')
        self.commit()
        before = fingerprint(self.root, research_only=True)
        self.write('research/STATE.json', b'{"revision": 343}')
        self.write('research/HANDOFF.md', b'second')
        self.assertEqual(before, fingerprint(self.root, research_only=True))
        self.write('research/proofs/proof.tex', b'new proof')
        self.assertNotEqual(before, fingerprint(self.root, research_only=True))


class ContextTests(unittest.TestCase):
    def test_publication_plan_is_selected_separately_from_completed_mathematics(self):
        classification = {'id': 'GLOBAL-001', 'status': 'complete'}
        moduli = {'id': 'MOD-FINAL', 'status': 'complete', 'role': 'moduli_classification'}
        release = {'id': 'REL-001', 'title': 'Check publication dependencies',
                   'status': 'pending', 'role': 'publication_release', 'depends_on': [],
                   'prompt': 'prompts/PUBLICATION.md', 'validation_commands': []}
        state = {'project_status': 'complete', 'next_task_id': None,
                 'active_workstream': 'publication_preparation', 'tasks': [classification],
                 'moduli': {'status': 'complete', 'final_task_id': 'MOD-FINAL', 'tasks': [moduli]},
                 'publication': {'phase': 'ready_for_coauthor_review',
                                 'stage_status': {'PUB-002': 'complete'},
                                 'release_plan': {'status': 'planned', 'next_task_id': 'REL-001',
                                                  'tasks': [release]}},
                 'progress': {'revision': 508, 'evidence': ['research/proofs/old_moduli.tex']}}
        before = json.dumps(state)
        with patch('research_context.subprocess.run', side_effect=AssertionError('must not run')):
            selected = selected_task(state)
            data = current_context(Path('.'), state, selected)
        self.assertEqual(selected['id'], 'REL-001')
        self.assertEqual(data['active_research_status'], 'planned')
        self.assertEqual(data['classification_status'], 'complete')
        self.assertEqual(data['publication_phase'], 'ready_for_coauthor_review')
        self.assertEqual(data['mathematical_revision'], 508)
        self.assertIn('prompts/PUBLICATION.md', data['entry_and_latest_evidence_paths'])
        self.assertNotIn('research/proofs/old_moduli.tex', data['entry_and_latest_evidence_paths'])
        self.assertEqual(selected_task(state, 'GLOBAL-001'), classification)
        self.assertEqual(before, json.dumps(state))

    def test_default_context_does_not_expand_old_notes_or_commands(self):
        task = {'id': 'A', 'title': 'Current', 'status': 'ready', 'prompt': 'prompts/A.md',
                'validation_commands': [['python3', f'code/v{i}.py'] for i in range(100)],
                'validation_note': 'old history ' * 1000}
        state = {'next_task_id': 'A', 'project_status': 'active', 'tasks': [task],
                 'last_checkpoint': {'history': 'old history ' * 1000},
                 'progress': {'revision': 343, 'id': 'current', 'kind': 'structural_reduction',
                              'summary': 'Current result', 'evidence': ['research/proofs/current.tex']}}
        selected = selected_task(state)
        before = json.dumps(state)
        with patch('research_context.subprocess.run', side_effect=AssertionError('must not run')):
            data = current_context(Path('.'), state, selected)
        self.assertEqual(data['registered_validation_count'], 100)
        self.assertNotIn('old history', json.dumps(data))
        self.assertNotIn('validation_commands', json.dumps(data))
        self.assertEqual(before, json.dumps(state))
        with self.assertRaises(ValueError):
            selected_task(state, 'unknown')

    def test_claim_selection_is_exact_for_record_and_mapping_formats(self):
        record = {'id': 'A', 'status': 'conditional', 'proof': 'a.tex'}
        self.assertEqual(list(claim_records({'claims': [record, {'id': 'AB'}]}, 'A')), [record])
        self.assertEqual(list(claim_records({'claims': {'A': {'status': 'open'}}}, 'A')),
                         [{'status': 'open'}])


if __name__ == '__main__':
    unittest.main(verbosity=2)

