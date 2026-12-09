#!/usr/bin/env python3
"""Read a small current AS4 context; never run verifiers or modify state.

STATE.json and CLAIMS.json remain the sources of truth. This command filters
them for reading, rather than creating a second, independently edited queue.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import shlex
import subprocess
import sys


def load_state(root):
    return json.loads((root / 'research/STATE.json').read_text(encoding='utf-8'))


def selected_task(state, task_id=None):
    moduli = state.get('moduli', {})
    release_plan = state.get('publication', {}).get('release_plan', {})
    moduli_active = state.get('active_workstream') == 'moduli_components'
    publication_active = state.get('active_workstream') == 'publication_preparation'
    ident = task_id
    if ident is None and publication_active:
        ident = release_plan.get('next_task_id') or release_plan.get('final_task_id')
    elif ident is None and moduli_active:
        ident = moduli.get('next_task_id') or moduli.get('final_task_id')
    if ident is None and not publication_active:
        ident = state.get('next_task_id')
    if ident is None and not publication_active and state.get('project_status') == 'complete':
        ident = 'GLOBAL-001'  # Read the final theorem without activating another task.
    tasks = state.get('tasks', []) + moduli.get('tasks', []) + release_plan.get('tasks', [])
    matches = [task for task in tasks if task.get('id') == ident]
    if len(matches) != 1:
        raise ValueError(f'Expected one task with id {ident!r}; found {len(matches)}')
    return matches[0]


def current_context(root, state, task):
    milestone = state.get('progress', {})
    publication = state.get('publication', {})
    release_task = task.get('role') == 'publication_release'
    names = ['research/plan_ja.tex', 'AGENTS.md', 'research/HANDOFF.md',
             task.get('prompt'), 'research/COVERAGE.md']
    names += task.get('evidence', []) if release_task else milestone.get('evidence', [])
    names = list(dict.fromkeys(name for name in names if name))
    return {
        'project_status': state.get('project_status'),
        'classification_status': state.get('project_status'),
        'active_workstream': state.get('active_workstream', 'classification'),
        'research_priority': state.get('research_priority'),
        'publication_phase': publication.get('phase'),
        'active_research_status': (publication.get('release_plan', {}).get('status')
                                  if release_task else state.get('moduli', {}).get('status')
                                  if task.get('role') == 'moduli_classification'
                                  else state.get('project_status')),
        'mathematical_revision': milestone.get('revision'),
        'task': {key: task[key] for key in
                 ('id', 'title', 'status', 'role', 'depends_on', 'alternative_task_ids')
                 if key in task},
        'latest_declared_result': {key: milestone.get(key) for key in
                                  ('id', 'kind', 'summary')},
        'entry_and_latest_evidence_paths': names,
        'registered_validation_count': len(task.get('validation_commands', [])),
        'verification': 'No mathematical verification was run by this read-only command.',
    }


def claim_records(value, ident):
    """Accept a list of records or a mapping keyed by claim ID."""
    if isinstance(value, dict):
        if value.get('id') == ident or value.get('claim_id') == ident:
            yield value
            return
        if ident in value and isinstance(value[ident], (dict, list)):
            yield value[ident]
        for key, child in value.items():
            if key != ident:
                yield from claim_records(child, ident)
    elif isinstance(value, list):
        for child in value:
            yield from claim_records(child, ident)


def inventory(root):
    """Measure tracked working-tree files using directory metadata only."""
    result = subprocess.run(['git', 'ls-files', '--cached', '-z'], cwd=root,
                            capture_output=True, check=True)
    names = sorted(set(result.stdout.decode('utf-8', errors='surrogateescape').split('\0')) - {''})
    groups = defaultdict(lambda: {'files': 0, 'bytes': 0})
    largest, missing = [], 0
    for name in names:
        path = root / name
        try:
            stat = path.lstat()
        except FileNotFoundError:
            missing += 1
            continue
        if not path.is_file() and not path.is_symlink():
            continue
        group = name.split('/', 1)[0] if '/' in name else '(root)'
        groups[group]['files'] += 1
        groups[group]['bytes'] += stat.st_size
        largest.append({'path': name, 'bytes': stat.st_size})
    return {'scope': 'Tracked files present in this working tree; excludes Git history and untracked files.',
            'tracked_paths': len(names), 'missing_tracked_paths': missing,
            'groups': dict(sorted(groups.items())),
            'largest_files': sorted(largest, key=lambda row: row['bytes'], reverse=True)[:20]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--task', help='Select a task; default: active workstream next task')
    parser.add_argument('--commands', action='store_true',
                        help='Print registered validation commands without executing them')
    parser.add_argument('--match', help='Keep commands containing this literal substring')
    parser.add_argument('--claim', action='append', default=[], metavar='ID',
                        help='Read only the requested claim record(s) from CLAIMS.json')
    parser.add_argument('--inventory', action='store_true',
                        help='Report tracked local sizes without reading file contents')
    parser.add_argument('--json', action='store_true', help='Machine-readable output')
    args = parser.parse_args()
    root = args.root.resolve()
    try:
        if args.inventory:
            data = inventory(root)
        else:
            state = load_state(root)
            task = selected_task(state, args.task)
            if args.commands or args.match:
                commands = task.get('validation_commands', [])
                chosen = [argv for argv in commands
                          if not args.match or args.match in ' '.join(argv)]
                data = {'task_id': task['id'], 'registered_count': len(commands),
                        'matched_count': len(chosen), 'commands': chosen}
                if not args.json:
                    print(f"{task['id']}: {len(chosen)} / {len(commands)} registered commands; not executed")
                    for argv in chosen:
                        print(shlex.join(argv))
                    return 0
            elif args.claim:
                claims = json.loads((root / 'research/CLAIMS.json').read_text(encoding='utf-8'))
                data = {}
                for ident in args.claim:
                    found = list(claim_records(claims, ident))
                    if len(found) != 1:
                        raise ValueError(f'Expected one claim {ident!r}; found {len(found)}')
                    data[ident] = found[0]
            else:
                data = current_context(root, state, task)
        print(json.dumps(data, ensure_ascii=False, indent=2))
        if not args.json and not (args.inventory or args.claim):
            if task.get('role') == 'publication_release':
                print('\nPublication manuscript: papers/as4.tex')
                print('Next: prompts/PUBLICATION.md and research/plan_ja.tex; follow the selected release task.')
                print('Classification and moduli completion records are separate from publication readiness.')
                print('Legacy classification record: --task GLOBAL-001')
            elif task.get('role') == 'moduli_classification':
                print('\nModuli manuscript: papers/as4-moduli.tex')
                print('Next: prompts/MODULI.md and research/MODULI.md.')
                print(f"Component-enumeration record: {state.get('moduli', {}).get('status', 'unspecified')}; not verified by this command.")
                print('Legacy classification record: --task GLOBAL-001')
            elif state.get('project_status') == 'complete':
                print('\nClassification manuscript: research/proofs/GLOBAL_CLASSIFICATION_ATLAS.tex')
            else:
                print('\nNext: read the plan and handoff, then only the selected proof dependencies.')
            print('Find checks: python3 scripts/research_context.py --commands --match TERM')
            print('Read a claim: python3 scripts/research_context.py --claim ID')
        return 0
    except (OSError, ValueError, TypeError, subprocess.CalledProcessError) as error:
        print(f'ERROR: {error}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    raise SystemExit(main())

