"""Declared mathematical milestones and bounded task selection.

STATE.json keeps only the latest milestone: revision, id, kind, summary, and
repository-relative evidence paths. Increment its revision and use a new id only
for a new mathematical result or audit. Compression, formatting, checksums, and
successful computation by themselves are not milestones. Editing an existing
milestone's wording or paths without increasing its revision is not progress.

These checks validate declarations and references, not mathematical truth,
novelty, proof completeness, or the independence of an audit. Their purpose is
to stop file activity from silently resetting the research budget. The local
runtime checkpoint retains route budgets even when unrelated files change.
"""
from pathlib import Path


MILESTONE_KINDS = frozenset({
    'theorem_verified', 'domain_reduced', 'assumption_removed',
    'structural_reduction', 'obstruction_proved', 'independent_audit',
    # Existing AS4 milestones use this precise classification-reduction label.
    # Accepting it preserves their identity; it does not approve their evidence.
    'exact_classification_reduction',
})
RUNNABLE_STATUSES = frozenset({
    'pending', 'ready', 'in_progress', 'proved_pending_audit',
})


def _nonempty_text(value):
    return isinstance(value, str) and bool(value.strip())


def _nonnegative_integer(value):
    return isinstance(value, int) and not isinstance(value, bool) and value >= 0


def milestone_record(value, root=None):
    """Validate a record; root=None permits reading an old runtime checkpoint."""
    if value is None:
        return None
    if not isinstance(value, dict):
        raise ValueError('STATE.progress must be an object or be absent.')
    revision = value.get('revision')
    if not _nonnegative_integer(revision) or revision == 0:
        raise ValueError('STATE.progress.revision must be a positive integer.')
    if not _nonempty_text(value.get('id')):
        raise ValueError('STATE.progress.id must identify a mathematical milestone.')
    if not isinstance(value.get('kind'), str) or value['kind'] not in MILESTONE_KINDS:
        raise ValueError('STATE.progress.kind must be a mathematical milestone kind; '
                         'formatting, compression and checksums do not qualify.')
    if not _nonempty_text(value.get('summary')):
        raise ValueError('STATE.progress.summary must state the mathematical change.')
    evidence = value.get('evidence')
    if not isinstance(evidence, list) or not evidence or any(not _nonempty_text(p) for p in evidence):
        raise ValueError('STATE.progress.evidence must list proof or audit files.')
    if len(set(evidence)) != len(evidence):
        raise ValueError('STATE.progress.evidence contains duplicate paths.')
    for name in evidence:
        path = Path(name)
        if (path.is_absolute() or '..' in path.parts
                or any(part in {'.git', '.research-runtime'} for part in path.parts)
                or path.as_posix() == 'research/STATE.json'):
            raise ValueError(f'Invalid milestone evidence path: {name}')
        if root is not None:
            base = root.resolve()
            actual = (base / path).resolve()
            if not actual.is_relative_to(base) or not actual.is_file():
                raise ValueError(f'Missing or external milestone evidence: {name}')
            relative = actual.relative_to(base)
            if (any(part in {'.git', '.research-runtime'} for part in relative.parts)
                    or relative.as_posix() == 'research/STATE.json'):
                raise ValueError(f'Runtime or Git metadata is not milestone evidence: {name}')
    return {'revision': revision, 'id': value['id'].strip(), 'kind': value['kind'],
            'summary': value['summary'].strip(), 'evidence': list(evidence)}


def state_milestone(root, state):
    return milestone_record(state.get('progress'), root)


def is_new_milestone(before, after, seen_ids=()):
    """Distinguish a new declaration from revisions to the same declaration."""
    if after is None:
        if before is not None:
            raise ValueError('Do not erase the milestone checkpoint; record a correction or audit explicitly.')
        return False
    if before is not None:
        if after['revision'] < before['revision']:
            raise ValueError('Milestone revision cannot move backwards.')
        if after['revision'] == before['revision']:
            if (after['id'], after['kind']) != (before['id'], before['kind']):
                raise ValueError('Changing the milestone id or kind requires a new revision.')
            return False
        if after['id'] == before['id']:
            raise ValueError('Increasing a revision for the same milestone id is not new progress.')
        if ' '.join(after['summary'].split()) == ' '.join(before['summary'].split()):
            raise ValueError('A new milestone must state a new mathematical change, not just a new id.')
    if after['id'] in seen_ids:
        raise ValueError('This milestone id was already counted by the runtime.')
    return True


class ProgressGate:
    """Keep per-task stagnation budgets until a new milestone is declared."""

    def __init__(self, milestone=None, counts=None, seen_ids=()):
        self.milestone = milestone
        self.counts = dict(counts or {})
        self.seen_ids = set(seen_ids)
        if milestone is not None:
            self.seen_ids.add(milestone['id'])

    @classmethod
    def restore(cls, previous, current, task):
        stored = previous.get('progress_gate')
        if stored is None:
            # Migrate the old driver without allowing a README edit to clear
            # an already reached no-progress limit.
            count = previous.get('consecutive_no_progress', 0)
            if not _nonnegative_integer(count):
                raise ValueError('Invalid previous no-progress counter.')
            return cls(current, {task: count} if task and count else {})
        if not isinstance(stored, dict) or stored.get('version') != 1:
            raise ValueError('Unrecognized runtime progress gate; inspect last.json before resuming.')
        counts = stored.get('blocked_rounds_by_task')
        seen = stored.get('seen_milestone_ids')
        if (not isinstance(counts, dict)
                or any(not _nonempty_text(k) or not _nonnegative_integer(v) for k, v in counts.items())
                or not isinstance(seen, list) or any(not _nonempty_text(k) for k in seen)):
            raise ValueError('Invalid runtime progress gate counters or milestone ids.')
        gate = cls(milestone_record(stored.get('milestone')), counts, seen)
        # A declaration made outside a successful managed round (including a
        # failed round's edits) must pass verification before it clears budgets.
        if not is_new_milestone(gate.milestone, current, gate.seen_ids):
            gate.observe(current)
        return gate

    def observe(self, milestone):
        advanced = is_new_milestone(self.milestone, milestone, self.seen_ids)
        if advanced:
            self.counts.clear()
            self.seen_ids.add(milestone['id'])
        self.milestone = milestone
        return advanced

    def record_round(self, task, milestone):
        advanced = self.observe(milestone)
        if not advanced:
            self.counts[task] = self.counts.get(task, 0) + 1
        return advanced

    def blocked_rounds(self, task):
        return self.counts.get(task, 0)

    def checkpoint(self):
        return {'version': 1, 'milestone': self.milestone,
                'blocked_rounds_by_task': dict(self.counts),
                'seen_milestone_ids': sorted(self.seen_ids)}


def validate_routes(state):
    by_id = {task['id']: task for task in state['tasks']}
    order = state.get('task_order', [])
    if (not isinstance(order, list)
            or any(not isinstance(ident, str) or ident not in by_id for ident in order)
            or len(set(order)) != len(order)):
        raise ValueError('STATE.task_order must list distinct existing task ids.')
    for task in by_id.values():
        alternatives = task.get('alternative_task_ids', [])
        if (not isinstance(alternatives, list)
                or any(not isinstance(ident, str) or ident not in by_id or ident == task['id']
                       for ident in alternatives)
                or len(set(alternatives)) != len(alternatives)):
            raise ValueError(f'Invalid alternative_task_ids for task {task["id"]}.')
    return by_id


def validation_commands(root, task):
    """Validate explicit, shell-free local checks; None denotes a legacy task.

    A source/literature audit may use an empty list with a validation_note. This
    means project contracts only, never a mathematical verification claim.
    """
    if 'validation_commands' not in task:
        return None
    commands = task['validation_commands']
    if not isinstance(commands, list):
        raise ValueError(f'validation_commands must be a list: {task["id"]}')
    if not commands and not _nonempty_text(task.get('validation_note')):
        raise ValueError(f'Empty validation_commands requires validation_note: {task["id"]}')
    base = root.resolve()
    result = []
    for argv in commands:
        if (not isinstance(argv, list) or len(argv) < 2
                or any(not _nonempty_text(arg) for arg in argv)
                or argv[0] not in {'python', 'python3', 'node'}):
            raise ValueError(f'Invalid validation argv (use python/python3/node and a local script): {task["id"]}')
        name = Path(argv[1])
        script = (base / name).resolve()
        suffixes = {'.py'} if argv[0] in {'python', 'python3'} else {'.js', '.mjs', '.cjs'}
        if (name.is_absolute() or '..' in name.parts
                or any(part in {'.git', '.research-runtime'} for part in name.parts)
                or name.suffix not in suffixes or not script.is_relative_to(base)
                or not script.is_file()):
            raise ValueError(f'Missing or external validation script for {task["id"]}: {argv[1]}')
        if argv not in result:
            result.append(list(argv))
    return result


def task_prompt(root, task):
    name = task.get('prompt')
    if not _nonempty_text(name):
        return None
    base = root.resolve()
    path = (base / name).resolve()
    if not path.is_relative_to(base) or not path.is_file():
        return None
    return path


def select_alternative(root, state, task_id, attempted_task_ids):
    """Use explicit alternatives, then task_order; never activate planned work.

    A planned task, including one with an activation_condition, must be moved
    to ready deliberately after its prerequisites have been reviewed.
    """
    by_id = validate_routes(state)
    attempted = set(attempted_task_ids) | {task_id}
    candidates = list(dict.fromkeys(by_id[task_id].get('alternative_task_ids', [])
                                    + state.get('task_order', [])))
    for ident in candidates:
        task = by_id[ident]
        if ident in attempted or task.get('status') not in RUNNABLE_STATUSES:
            continue
        if any(by_id[dep]['status'] != 'complete' for dep in task.get('depends_on', [])):
            continue
        if task_prompt(root, task) is not None:
            return task
    return None


