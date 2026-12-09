#!/usr/bin/env python3
"""Check classification-first routing, not any mathematical assertion."""
import argparse
import json
from pathlib import Path

RUNNABLE = {'pending', 'ready', 'in_progress', 'proved_pending_audit'}
DEFERRED = {'deferred_publication', 'deferred_formalization'}

def validate(state):
    if state.get('primary_goal') != 'complete_classification':
        raise ValueError('primary_goal must remain complete_classification')
    if state.get('priority_policy', {}).get('mode') != 'classification_first':
        raise ValueError('classification_first policy is required')
    tasks = state.get('tasks', [])
    ids = [t['id'] for t in tasks]
    if len(ids) != len(set(ids)):
        raise ValueError('duplicate task ids')
    by_id = dict(zip(ids, tasks))
    order = state.get('task_order', [])
    if len(order) != len(set(order)) or any(i not in by_id for i in order):
        raise ValueError('invalid task_order')
    selected = state.get('next_task_id')
    if state.get('project_status') == 'active':
        if selected not in by_id or by_id[selected]['status'] not in RUNNABLE:
            raise ValueError('active project needs a runnable next task')
        if by_id[selected].get('role') not in {'classification', 'classification_dependency'}:
            raise ValueError('next task must advance the classification')
    for task in tasks:
        for key in ('depends_on', 'alternative_task_ids'):
            if any(i not in by_id for i in task.get(key, [])):
                raise ValueError('unknown task reference: ' + task['id'])
        if task.get('role') in DEFERRED and state.get('project_status') == 'active':
            if task['status'] in RUNNABLE or task['id'] in order:
                raise ValueError('deferred work must not enter the automatic queue')
        if task['status'] in RUNNABLE:
            for other in task.get('alternative_task_ids', []):
                if by_id[other].get('role') in DEFERRED:
                    raise ValueError('publication/formalization is not a fallback')
    return by_id

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    root = args.root.resolve()
    state = json.loads((root/'research/STATE.json').read_text(encoding='utf-8'))
    by_id = validate(state)
    for task in by_id.values():
        path = (root/task['prompt']).resolve()
        if not path.is_relative_to(root) or not path.is_file():
            raise ValueError('missing or external prompt: ' + task['id'])
    print('PASS: classification-first routing; no mathematical certification')

if __name__ == '__main__':
    main()
