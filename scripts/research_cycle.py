#!/usr/bin/env python3
"""Run bounded, resumable Codex research cycles on main.

The driver inherits authentication, model, reasoning, and approval settings. It
selects workspace-write for this invocation, never edits global configuration,
never uses permission-bypass flags, and never runs an unbounded loop. Existing
main work is preserved on every failure. Runtime logs are local and ignored.

Official interface checked 2026-10-24:
https://learn.chatgpt.com/docs/non-interactive-mode
`codex exec - --json --output-last-message PATH --sandbox workspace-write`

A successful code check is not a mathematical proof or a completeness result.
Content fingerprints detect activity, not correctness or research significance.
Only an explicit mathematical milestone can reset the stagnation budget. When
a route reaches its limit, a configured runnable alternative is selected within
the same finite round budget; exhausted routes are not retried without progress.

Ordinary cycles run project contracts and explicit task validation_commands.
The complete suite is opt-in. When saving was requested, failed or timed-out
work is checkpointed as unverified WIP without accepting a new milestone.
"""
from argparse import ArgumentParser
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import signal
import socket
import subprocess
import sys
import time
import uuid

from check_project import check, validate_state
from research_progress import (ProgressGate, is_new_milestone, select_alternative,
                               state_milestone, task_prompt, validate_routes,
                               validation_commands)


class StopRun(Exception):
    def __init__(self, message, code=2):
        super().__init__(message)
        self.code = code


def now():
    return datetime.now(timezone.utc).isoformat(timespec='seconds')


def save_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    temporary.replace(path)


def git(root, *args, check_result=True):
    result = subprocess.run(['git', *args], cwd=root, capture_output=True, text=True,
                            encoding='utf-8', errors='replace', timeout=120)
    if check_result and result.returncode:
        # Do not echo remote URLs or credential-bearing diagnostics.
        raise StopRun(f'git {args[0]} failed (exit {result.returncode}); inspect locally.', 8)
    return result


def assert_main(root):
    if git(root, 'branch', '--show-current').stdout.strip() != 'main':
        raise StopRun('This driver requires main; it will not create or switch branches.')


def tracked_files(root):
    result = subprocess.run(['git', 'ls-files', '--cached', '--others', '--exclude-standard', '-z'],
                            cwd=root, capture_output=True, check=True)
    return sorted(set(result.stdout.decode('utf-8', errors='surrogateescape').split('\0')) - {''})


def fingerprint(root, research_only=False):
    """Hash Git blob identities, reading only changed/untracked file contents.

    The index supplies the blob identity of an unchanged tracked file. Git's
    ordinary index/stat comparison identifies changed files; their content is
    streamed to ``hash-object`` without ``-w``. This does not refresh or write
    the index, and content has the same identity before/after staging. As with
    Git itself, assume-unchanged/skip-worktree paths are handled explicitly.
    Repositories configured to distrust ctime or use minimal stat checking
    conservatively hash all tracked files. Identities include Git's clean/text
    conversion, not raw on-disk bytes. This is an activity check, not a proof
    or a validation cache.
    """
    environment = dict(os.environ, GIT_OPTIONAL_LOCKS='0')

    def git_bytes(*args, stdin=None):
        result = subprocess.run(['git', *args], cwd=root, stdin=stdin,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                env=environment, timeout=120)
        if result.returncode:
            raise StopRun(f'Read-only fingerprint git {args[0]} failed.', 8)
        return result.stdout

    def paths(data):
        return [part.decode('utf-8', errors='surrogateescape')
                for part in data.split(b'\0') if part]

    def config_value(name, boolean=False):
        args = ['git', 'config'] + (['--bool'] if boolean else []) + ['--get', name]
        result = subprocess.run(args, cwd=root, capture_output=True,
                                env=environment, timeout=120)
        if result.returncode == 1:
            return None
        if result.returncode:
            raise StopRun('Read-only fingerprint configuration lookup failed.', 8)
        return result.stdout.decode('utf-8', errors='replace').strip().lower()

    conservative = (config_value('core.trustctime', boolean=True) == 'false'
                    or config_value('core.checkstat') == 'minimal')
    honor_mode = config_value('core.filemode', boolean=True) != 'false'

    entries = {}
    for record in git_bytes('ls-files', '--stage', '-z').split(b'\0'):
        if not record:
            continue
        metadata, raw_name = record.split(b'\t', 1)
        mode, oid, stage = metadata.decode('ascii').split()
        if stage != '0':
            raise StopRun('Resolve unmerged index entries before running a research cycle.', 8)
        name = raw_name.decode('utf-8', errors='surrogateescape')
        entries[name] = (mode, oid)

    # --no-renames gives one path per raw record. Staged renames are already
    # represented by the index; unstaged renames are a deletion and a new file.
    records = git_bytes('-c', 'core.trustctime=true', '-c', 'core.checkstat=default',
                        '-c', 'core.fsmonitor=false',
                        'diff-files', '--raw', '--no-abbrev', '--no-ext-diff',
                        '--no-renames', '--ignore-submodules=none', '-z').split(b'\0')
    changed = {}
    for index in range(0, len(records) - 1, 2):
        if not records[index]:
            continue
        fields = records[index].decode('ascii').split()
        name = records[index + 1].decode('utf-8', errors='surrogateescape')
        changed[name] = fields[1]
    # Do not silently trust a worktree file hidden from diff-files by index
    # flags. Reading flagged files is conservative and normally unnecessary.
    for record in git_bytes('ls-files', '-v', '-z').split(b'\0'):
        if record and (record[:1].islower() or record[:1] == b'S'):
            name = record[2:].decode('utf-8', errors='surrogateescape')
            if name in entries:
                changed.setdefault(name, entries[name][0])
    if conservative:
        for name, (mode, _) in entries.items():
            changed.setdefault(name, mode)

    untracked = paths(git_bytes('ls-files', '--others', '--exclude-standard', '-z'))
    object_format = git_bytes('rev-parse', '--show-object-format').decode('ascii').strip()
    digest = hashlib.sha256()
    for name in sorted(set(entries) | set(untracked)):
        path = root / name
        if research_only:
            if name in {'research/STATE.json', 'research/HANDOFF.md'}:
                continue
            relevant = (name.startswith(('code/', 'certificates/', 'research_inputs/'))
                        or path.suffix == '.tex'
                        or (name.startswith('research/') and path.suffix in {'.md', '.tex', '.json'}))
            if not relevant:
                continue
        mode, oid = entries.get(name, ('100644', None))
        if not path.exists() and not path.is_symlink():
            # Staging a deletion must not change the fingerprint again.
            continue
        if mode == '160000' and path.is_dir() and (path / '.git').exists():
            # A submodule commit with unchanged files is not new file activity.
            # Use the same recursive identity before and after staging it.
            oid = fingerprint(path)
        elif name in changed or name not in entries:
            mode = changed.get(name, mode)
            if path.is_symlink():
                mode = '120000'
                target = os.fsencode(os.readlink(path))
                value = hashlib.new(object_format)
                value.update(b'blob ' + str(len(target)).encode('ascii') + b'\0')
                value.update(target)
                oid = value.hexdigest()
            elif path.is_file():
                if honor_mode:
                    mode = '100755' if path.stat().st_mode & 0o111 else '100644'
                elif mode not in {'100644', '100755'} or name not in entries:
                    mode = '100644'
                with path.open('rb') as source:
                    # Git applies this path's configured clean/text conversion
                    # as it does when staging, without writing objects/index.
                    oid = git_bytes('hash-object', '--path=' + name, '--stdin',
                                    stdin=source).decode('ascii').strip()
            elif mode == '160000' and path.is_dir():
                pass  # Uninitialized submodule: the index is its only identity.
            else:
                raise StopRun(f'Unsupported file type in research workspace: {name}', 8)
        digest.update(name.encode('utf-8', errors='surrogateescape') + b'\0')
        digest.update(mode.encode('ascii') + b'\0')
        if oid is not None:
            digest.update(oid.encode('ascii'))
        else:
            raise StopRun(f'Missing blob identity in research workspace: {name}', 8)
        digest.update(b'\0')
    return digest.hexdigest()


def record_workspace_fingerprint(root, summary):
    """Best-effort diagnostic at shutdown; never mask the original stop reason."""
    try:
        summary['workspace_fingerprint'] = fingerprint(root)
        summary.pop('workspace_fingerprint_error', None)
    except (StopRun, OSError, subprocess.SubprocessError) as error:
        # An unavailable fingerprint must not authorize resuming dirty work
        # from an older, unrelated checkpoint.
        summary.pop('workspace_fingerprint', None)
        summary['workspace_fingerprint_error'] = str(error)


def remote_matches(value, expected):
    accepted = {
        f'https://github.com/{expected}', f'https://github.com/{expected}.git',
        f'git@github.com:{expected}', f'git@github.com:{expected}.git',
        f'ssh://git@github.com/{expected}', f'ssh://git@github.com/{expected}.git',
    }
    return value.strip() in accepted


def check_remote(root, expected):
    if not re.fullmatch(r'[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+', expected or ''):
        raise StopRun('--push requires --expected-remote OWNER/REPO.')
    for flags in (('--all',), ('--push', '--all')):
        urls = git(root, 'remote', 'get-url', *flags, 'origin').stdout.splitlines()
        if not urls or not all(remote_matches(url, expected) for url in urls):
            raise StopRun('origin does not match the explicitly expected GitHub repository.', 8)
    mirror = git(root, 'config', '--get', 'remote.origin.mirror', check_result=False)
    if mirror.stdout.strip().lower() == 'true':
        raise StopRun('Mirror remotes are not supported.', 8)


def sync_start(root):
    git(root, 'fetch', 'origin', 'main')
    remote = git(root, 'rev-parse', 'FETCH_HEAD').stdout.strip()
    head = git(root, 'rev-parse', 'HEAD').stdout.strip()
    if remote == head:
        return
    if git(root, 'merge-base', '--is-ancestor', remote, head, check_result=False).returncode == 0:
        return  # Local main already contains the fetched remote main.
    if git(root, 'status', '--porcelain').stdout.strip():
        raise StopRun('Remote main advanced while local changes exist; changes were preserved.', 8)
    git(root, 'merge', '--ff-only', 'FETCH_HEAD')


def stop_process(process):
    if process.poll() is not None:
        return
    if os.name == 'posix':
        os.killpg(process.pid, signal.SIGTERM)
    else:
        process.terminate()
    try:
        process.wait(timeout=5)
    except subprocess.TimeoutExpired:
        if os.name == 'posix':
            os.killpg(process.pid, signal.SIGKILL)
        else:
            process.kill()
        process.wait()
    if os.name == 'posix':
        # The parent may exit before an orphaned descendant. Finish the owned
        # process group as well, rather than treating parent exit as group exit.
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass


def run_process(command, root, log_directory, prompt, seconds):
    with (log_directory / 'events.jsonl').open('w', encoding='utf-8') as output, \
         (log_directory / 'stderr.log').open('w', encoding='utf-8') as errors:
        process = subprocess.Popen(command, cwd=root, stdin=subprocess.PIPE,
                                   stdout=output, stderr=errors, text=True,
                                   encoding='utf-8', start_new_session=(os.name == 'posix'))
        try:
            process.communicate(input=prompt, timeout=seconds)
        except subprocess.TimeoutExpired:
            stop_process(process)
            raise StopRun('Per-cycle time limit reached; current files were preserved.', 7)
        except KeyboardInterrupt:
            stop_process(process)
            raise
    if process.returncode:
        raise StopRun(f'Codex exited with status {process.returncode}; no automatic retry.', 4)
    events, usage, last_turn = 0, None, None
    for line in (log_directory / 'events.jsonl').read_text(encoding='utf-8').splitlines():
        try:
            event = json.loads(line)
        except json.JSONDecodeError:
            continue
        if not isinstance(event, dict):
            continue
        events += 1
        if event.get('type') in {'turn.completed', 'turn.failed'}:
            last_turn = event['type']
            usage = event.get('usage')
    if last_turn != 'turn.completed':
        raise StopRun('Codex did not emit a successful turn.completed event.', 4)
    return {'json_events': events, 'usage': usage}


def verify(root, log_directory, seconds, commands=(), full=False):
    """Run contracts and the selected task's checks within one total budget."""
    checks = [[sys.executable, str(root / 'scripts/check_project.py')]]
    if full:
        checks[0].append('--verify')
    for argv in commands:
        command = list(argv)
        command[0] = sys.executable if command[0] in {'python', 'python3'} else command[0]
        checks.append(command)
    deadline = time.monotonic() + seconds
    with (log_directory / 'verification.log').open('w', encoding='utf-8') as output:
        for command in checks:
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise StopRun('Verification exceeded its total time limit; changes are unverified.', 5)
            output.write('COMMAND: ' + json.dumps(command, ensure_ascii=False) + '\n')
            output.flush()
            process = subprocess.Popen(command, cwd=root, stdout=output, stderr=subprocess.STDOUT,
                                       start_new_session=(os.name == 'posix'))
            try:
                process.wait(timeout=remaining)
            except subprocess.TimeoutExpired:
                stop_process(process)
                raise StopRun('Verification exceeded its total time limit; changes are unverified.', 5)
            except KeyboardInterrupt:
                stop_process(process)
                raise
            if process.returncode == 20:
                raise StopRun('BLOCKED_INPUT: fixed verification inputs were unavailable; see verification.log.', 5)
            if process.returncode:
                raise StopRun('Selected verification or project validation failed; changes are unverified.', 5)


def commit_changes(root, task, push, wip=False):
    assert_main(root)
    if not git(root, 'status', '--porcelain').stdout.strip():
        return None
    # Runtime/configuration caches and common credential files are ignored. Stage
    # only visible project files. Reject unexpected sensitive file names rather
    # than guessing whether they belong in a mathematical research repository.
    for name in tracked_files(root):
        basename = Path(name).name.lower()
        if basename in {'auth.json', 'credentials.json', 'id_rsa', 'id_ed25519'} or basename.startswith('.env'):
            raise StopRun('A credential-like file is included in the project file set.', 8)
    git(root, 'add', '-A', '--', '.')
    if git(root, 'diff', '--cached', '--quiet', check_result=False).returncode == 0:
        return None
    safe_task = re.sub(r'[^A-Za-z0-9_-]', '', str(task))[:80]
    label = 'WIP unverified checkpoint' if wip else 'checkpoint'
    git(root, 'commit', '-m', f'research: {label} {safe_task} ({now()})')
    sha = git(root, 'rev-parse', 'HEAD').stdout.strip()
    if push:
        # Explicit refspec, normal fast-forward checks, no tags and no force.
        git(root, 'push', 'origin', 'HEAD:refs/heads/main')
        remote = git(root, 'ls-remote', 'origin', 'refs/heads/main').stdout.split()
        if not remote or remote[0] != sha:
            raise StopRun('Push completed but remote main verification did not match local HEAD.', 8)
    return sha


ROUTE_NOTE = re.compile(r'<!-- research-cycle-route -->\n.*?<!-- /research-cycle-route -->\n*', re.DOTALL)
WIP_NOTE = re.compile(r'<!-- research-cycle-wip -->\n.*?<!-- /research-cycle-wip -->\n*', re.DOTALL)


def checkpoint_wip(root, task, reason, old_head, push):
    """Preserve failed/unfinished work visibly; never certify its milestone."""
    assert_main(root)
    if git(root, 'rev-parse', 'HEAD').stdout.strip() != old_head:
        raise StopRun('HEAD changed inside the cycle; automatic WIP checkpoint is unavailable.', 8)
    state_path = root / 'research/STATE.json'
    try:
        state = json.loads(state_path.read_text(encoding='utf-8'))
    except (OSError, json.JSONDecodeError):
        state = None  # Keep malformed or missing source intact for repair.
    if isinstance(state, dict):
        state['last_checkpoint'] = {
            'date': now(), 'status': 'wip_unverified', 'task_id': task,
            'summary': '未完了または検証に失敗した作業を保存。数学的到達点を承認したものではない。',
            'failure_reason': reason,
        }
        save_json(state_path, state)
    path = root / 'research/HANDOFF.md'
    body = WIP_NOTE.sub('', path.read_text(encoding='utf-8') if path.is_file() else '').lstrip('\n')
    note = ('<!-- research-cycle-wip -->\n'
            '## 検証未了の保存\n\n'
            f'課題 `{task}` は未完了または検証に失敗した。理由: {reason}\n\n'
            'この保存は WIP であり、全検証・新しい数学的到達点の承認ではない。'
            '再開時に変更と未解決箇所を点検し、関係する検証を完了する。\n'
            '<!-- /research-cycle-wip -->\n\n')
    path.write_text(note + body, encoding='utf-8')
    return commit_changes(root, task, push, wip=True)


def route_checkpoint(root, state, task, gate, limit):
    """Record one explicit strategy switch, without claiming a new result."""
    alternate = select_alternative(root, state, task, gate.counts)
    if alternate is None:
        return None
    target = alternate['id']
    state['next_task_id'] = target
    save_json(root / 'research/STATE.json', state)
    handoff = root / 'research/HANDOFF.md'
    body = ROUTE_NOTE.sub('', handoff.read_text(encoding='utf-8')).lstrip('\n')
    note = (f'<!-- research-cycle-route -->\n'
            f'## 自動継続の現在の課題\n\n'
            f'次の課題は `{target}`。`{task}` で新しい数学的到達点の宣言が '
            f'{gate.blocked_rounds(task)} 回連続して得られず、上限 {limit} 回に達したため切り替えた。'
            f'証明の成否を自動判定したものではない。課題の条件と証拠は STATE.json と個別プロンプトを参照。\n'
            f'<!-- /research-cycle-route -->\n\n')
    handoff.write_text(note + body, encoding='utf-8')
    validate_state(root)
    return {'from': task, 'to': target, 'reason': 'declared_milestone_limit',
            'blocked_rounds': gate.blocked_rounds(task)}


def save_gate(summary, gate, task):
    summary['progress_gate'] = gate.checkpoint()
    summary['consecutive_no_progress'] = sum(gate.counts.values())
    summary['blocked_rounds'] = gate.blocked_rounds(task)


def parse_args():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--rounds', type=int, default=1)
    parser.add_argument('--minutes', type=float, default=20,
                        help='Hard limit for each Codex cycle, not a monetary budget')
    parser.add_argument('--verification-minutes', type=float, default=5)
    parser.add_argument('--full-verify', action='store_true',
                        help='Opt in to the entire historical suite in addition to selected checks')
    parser.add_argument('--no-progress-limit', type=int, default=2,
                        help='Consecutive cycles per task without a new declared mathematical milestone')
    parser.add_argument('--prompt', default='prompts/CONTINUE.md')
    parser.add_argument('--codex', default='codex', help='Codex executable (test doubles can be explicit paths)')
    parser.add_argument('--sandbox', choices=['workspace-write', 'read-only'], default='workspace-write')
    parser.add_argument('--commit', action='store_true', help='Commit main checkpoints, marking failed/unfinished work as unverified WIP')
    parser.add_argument('--push', action='store_true', help='Push main checkpoints to an explicitly matched origin and verify its head')
    parser.add_argument('--expected-remote', help='Exact GitHub OWNER/REPO required with --push')
    args = parser.parse_args()
    if not 1 <= args.rounds <= 100:
        parser.error('--rounds must be between 1 and 100')
    if not 0 < args.minutes <= 1440 or not 0 < args.verification_minutes <= 1440:
        parser.error('time limits must be positive and at most 1440 minutes')
    if not 1 <= args.no_progress_limit <= 100:
        parser.error('--no-progress-limit must be between 1 and 100')
    if args.push and not args.commit:
        parser.error('--push requires --commit')
    return args


def main():
    args = parse_args()
    root = args.root.resolve()
    runtime = root / '.research-runtime'
    lock = runtime / 'lock'
    summary = {'started_at': now(), 'rounds_requested': args.rounds, 'rounds': [],
               'full_verification_requested': args.full_verify,
               'status': 'preflight', 'mathematical_completeness_certified': False}
    lock_owned = False
    gate = None
    previous_loaded = False
    try:
        check(root)
        assert_main(root)
        executable = shutil.which(args.codex)
        if executable is None:
            raise StopRun('Codex executable is unavailable. No model task was started.')
        prompt_path = (root / args.prompt).resolve()
        if not prompt_path.is_relative_to(root) or not prompt_path.is_file():
            raise StopRun('The prompt must be an existing file inside this repository.')
        runtime.mkdir(exist_ok=True)
        try:
            lock.mkdir()
        except FileExistsError:
            raise StopRun('Another run owns .research-runtime/lock. Check its owner.json; do not overlap writers.')
        lock_owned = True
        save_json(lock / 'owner.json', {'pid': os.getpid(), 'host': socket.gethostname(), 'started_at': now()})
        previous = runtime / 'last.json'
        old = json.loads(previous.read_text()) if previous.is_file() else {}
        if not isinstance(old, dict):
            raise ValueError('Runtime last.json must be an object; inspect it before resuming.')
        previous_loaded = True
        for key in ('progress_gate', 'consecutive_no_progress', 'blocked_rounds',
                    'pending_validation_commands', 'pending_full_verification'):
            if key in old:
                summary[key] = old[key]
        same_checkpoint = old.get('workspace_fingerprint') == fingerprint(root)
        if args.commit:
            git(root, 'var', 'GIT_AUTHOR_IDENT')  # Respect existing Git author configuration.
            if git(root, 'status', '--porcelain').stdout.strip():
                if not same_checkpoint:
                    raise StopRun('Uncheckpointed changes exist. Review/commit them on main first; nothing was overwritten.')
        if args.push:
            check_remote(root, args.expected_remote)
            sync_start(root)
        if args.commit and args.minutes + args.verification_minutes > 30:
            print('WARNING: the selected cycle and verification limits exceed 30 minutes; '
                  'this bounded driver checkpoints only after the cycle or its failure, '
                  'so it cannot guarantee a checkpoint within 30 minutes.', file=sys.stderr, flush=True)
        state = validate_state(root)
        validate_routes(state)
        milestone = state_milestone(root, state)
        if milestone is None:
            print('WARNING: STATE.progress is absent. Legacy state is supported, but file changes '
                  'alone do not count as mathematical progress.', file=sys.stderr, flush=True)
        gate = ProgressGate.restore(old, milestone, state.get('next_task_id'))
        save_gate(summary, gate, state.get('next_task_id'))
        pending = old.get('pending_validation_commands', [])
        pending_full = old.get('pending_full_verification', False)
        if not isinstance(pending_full, bool):
            raise ValueError('Runtime pending_full_verification must be boolean.')
        new_external_milestone = is_new_milestone(gate.milestone, milestone, gate.seen_ids)
        if new_external_milestone or pending or pending_full:
            directory = runtime / ('milestone-check-' + uuid.uuid4().hex[:8])
            directory.mkdir()
            summary['resumed_milestone_verification'] = str(directory.relative_to(root))
            selected = next((t for t in state['tasks'] if t['id'] == state.get('next_task_id')), None)
            commands = (validation_commands(root, selected) or []) if selected else []
            if pending:
                preserved = validation_commands(root, {'id': 'preserved-WIP', 'validation_commands': pending})
                commands = [list(x) for x in dict.fromkeys(tuple(x) for x in preserved + commands)]
            verify(root, directory, args.verification_minutes * 60, commands, args.full_verify or pending_full)
            if new_external_milestone:
                gate.observe(milestone)
            summary.pop('pending_validation_commands', None)
            summary.pop('pending_full_verification', None)
            save_gate(summary, gate, state.get('next_task_id'))
        for cycle in range(1, args.rounds + 1):
            state = validate_state(root)
            by_id = validate_routes(state)
            if state.get('project_status') in {'paused', 'blocked', 'complete', 'completed'}:
                summary['status'] = 'state_stop'
                break
            task = state.get('next_task_id')
            if task is None:
                summary['status'] = 'no_queued_task'
                break
            if gate.blocked_rounds(task) >= args.no_progress_limit:
                switch = route_checkpoint(root, state, task, gate, args.no_progress_limit)
                if switch is None:
                    raise StopRun('The mathematical milestone limit remains reached and no fresh runnable '
                                  'alternative task is configured. The checkpoint is preserved.', 3)
                summary.setdefault('route_changes', []).append(switch)
                task = state['next_task_id']
                save_gate(summary, gate, task)
            assert_main(root)
            old_head = git(root, 'rev-parse', 'HEAD').stdout.strip()
            before_activity = fingerprint(root, research_only=True)
            old_state = (root / 'research/STATE.json').read_bytes()
            old_handoff = (root / 'research/HANDOFF.md').read_bytes()
            selected_checks = validation_commands(root, by_id[task])
            if selected_checks is None:
                print(f'WARNING: legacy task {task} has no validation_commands; '
                      'only project contracts are configured, not a mathematical check.',
                      file=sys.stderr, flush=True)
            selected_checks = selected_checks or []
            summary['pending_validation_commands'] = selected_checks
            summary['pending_full_verification'] = args.full_verify
            run_id = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ') + '-' + uuid.uuid4().hex[:8]
            directory = runtime / run_id
            directory.mkdir()
            round_record = {'cycle': cycle, 'task': task, 'run_id': run_id, 'started_at': now(), 'status': 'running'}
            round_record['validation_commands'] = selected_checks
            summary['rounds'].append(round_record)
            instruction = prompt_path.read_text(encoding='utf-8')
            selected_prompt = task_prompt(root, by_id[task])
            if selected_prompt is not None and selected_prompt != prompt_path:
                instruction += ('\n\n## Selected task prompt: ' + task + '\n'
                                + selected_prompt.read_text(encoding='utf-8'))
            round_record['task_prompt'] = str((selected_prompt or prompt_path).relative_to(root))
            instruction += f'''

## Runtime contract for this invocation
Run identifier: {run_id}. Durable next task: {task}.
This is cycle {cycle} of at most {args.rounds}; wall limit {args.minutes:g} minutes.
Registered selected-task verification commands: {len(selected_checks)} (argv, no shell).
Inspect only needed entries with: python3 scripts/research_context.py --task {task} --commands --match TERM
Use --commands without --match to print all registered entries. The driver still runs all of them;
this shorter prompt does not weaken the validation gate or its total time limit.
Verification has a separate total limit of {args.verification_minutes:g} minutes.
An empty list means project contracts only; record the substantive manual audit separately.
Read research/plan_ja.tex, AGENTS.md, research/HANDOFF.md, and the selected task prompt.
Use python3 scripts/research_context.py for STATE's current task and latest evidence;
query only needed claim IDs and validation entries instead of reading the complete registries.
Do actual mathematics and exact computation, then update STATE.json and HANDOFF.md
before the limit. Record reusable negative results if a proof attempt fails.
Do not confuse numerical evidence, a task status, or successful code with a proof.
Only a new mathematical milestone may increase STATE.progress.revision. Give it
a new stable id, a precise summary, an allowed kind, and existing proof or audit
evidence paths. Allowed kinds: theorem_verified, domain_reduced,
assumption_removed, structural_reduction, obstruction_proved, independent_audit.
Existing classification reductions may use exact_classification_reduction.
Compression, formatting, new checksums, and rerunning a verifier alone do not
qualify. Keep the revision unchanged when no new mathematical milestone is
established. The runtime validates declarations, not their mathematical truth.
This task has {gate.blocked_rounds(task)} blocked rounds; its limit is {args.no_progress_limit}.
At the limit the driver selects a configured fresh runnable alternative, or
stops at the validated checkpoint. Do not invent progress to avoid the limit.
Do not modify Git refs/index, commit, push, create a branch or PR, or start another
research_cycle.py from this task. This driver performs main commits only when its
explicit --commit/--push flags were selected. Failed or timed-out work may be saved
as explicitly unverified WIP, without accepting a mathematical milestone. Do not change global
credentials, model settings, approval policies, or permissions. Do not use GitHub
Actions. Preserve failed attempts and state exact outstanding proof obligations.
End with a concise Japanese report of results, evidence, blockers, and next task.
'''
            (directory / 'prompt.txt').write_text(instruction, encoding='utf-8')
            command = [executable, 'exec', '-', '--json', '--sandbox', args.sandbox,
                       '--output-last-message', str(directory / 'final.md')]
            print(f'Cycle {cycle}/{args.rounds}: {task}; logs {directory.relative_to(root)}', flush=True)
            started = time.monotonic()
            try:
                round_record.update(run_process(command, root, directory, instruction, args.minutes * 60))
                if not (directory / 'final.md').is_file() or not (directory / 'final.md').read_text().strip():
                    raise StopRun('Codex final message is missing; completion was not verified.', 4)
                assert_main(root)
                if git(root, 'rev-parse', 'HEAD').stdout.strip() != old_head:
                    raise StopRun('The agent changed HEAD inside a managed cycle; inspect the preserved commit before resuming.', 8)
                state = validate_state(root)
                validate_routes(state)
                milestone = state_milestone(root, state)
                if old_state == (root / 'research/STATE.json').read_bytes() or old_handoff == (root / 'research/HANDOFF.md').read_bytes():
                    raise StopRun('STATE.json and HANDOFF.md must both be checkpointed each cycle.', 6)
                current_task = next((t for t in state['tasks'] if t['id'] == task), None)
                if current_task is None:
                    raise StopRun('The selected task was removed during execution; checkpoint it before replacing it.', 6)
                current_checks = validation_commands(root, current_task) or []
                combined_checks = [list(x) for x in dict.fromkeys(tuple(x) for x in selected_checks + current_checks)]
                round_record['validation_commands'] = combined_checks
                summary['pending_validation_commands'] = combined_checks
                verify(root, directory, args.verification_minutes * 60, combined_checks, args.full_verify)
                summary.pop('pending_validation_commands', None)
                summary.pop('pending_full_verification', None)
                handoff_path = root / 'research/HANDOFF.md'
                handoff_body = handoff_path.read_text(encoding='utf-8')
                handoff_clean = WIP_NOTE.sub('', handoff_body).lstrip('\n')
                if handoff_clean != handoff_body:
                    handoff_path.write_text(handoff_clean, encoding='utf-8')
                changed = before_activity != fingerprint(root, research_only=True)
                round_record['research_content_changed'] = changed
                round_record['verification'] = 'full_and_selected_passed' if args.full_verify else 'contracts_and_selected_passed'
                advanced = gate.record_round(task, milestone)
                round_record['declared_mathematical_progress'] = advanced
                round_record['milestone_id'] = milestone['id'] if milestone else None
                round_record['blocked_rounds'] = gate.blocked_rounds(task)
                no_alternative = False
                if (gate.blocked_rounds(task) >= args.no_progress_limit
                        and state.get('project_status') == 'active' and state.get('next_task_id') is not None):
                    switch = route_checkpoint(root, state, task, gate, args.no_progress_limit)
                    if switch is None:
                        no_alternative = True
                    else:
                        round_record['route_change'] = switch
                        summary.setdefault('route_changes', []).append(switch)
                else:
                    # A previous automatic switch note must not override the
                    # newly checkpointed handoff after the selected task ran.
                    handoff = root / 'research/HANDOFF.md'
                    body = handoff.read_text(encoding='utf-8')
                    clean = WIP_NOTE.sub('', ROUTE_NOTE.sub('', body)).lstrip('\n')
                    if clean != body:
                        handoff.write_text(clean, encoding='utf-8')
                save_gate(summary, gate, state.get('next_task_id'))
                round_record['commit'] = commit_changes(root, task, args.push) if args.commit else None
                round_record['status'] = 'validated_checkpoint'
                if no_alternative:
                    raise StopRun('No new declared mathematical milestone within the task limit and no fresh '
                                  'runnable alternative remains. The validated checkpoint is preserved.', 3)
            except (StopRun, ValueError, TypeError, OSError, subprocess.SubprocessError) as error:
                if round_record['status'] != 'validated_checkpoint':
                    round_record['status'] = 'stopped'
                round_record['reason'] = str(error)
                # A failed computation must not block durable preservation of
                # reviewable work. Ref/identity failures are intentionally excluded.
                if args.commit and (not isinstance(error, StopRun) or error.code in {4, 5, 6, 7}):
                    round_record['verification'] = 'failed_or_incomplete'
                    try:
                        round_record['commit'] = checkpoint_wip(root, task, str(error), old_head, args.push)
                        round_record['status'] = 'wip_checkpoint'
                    except (StopRun, ValueError, TypeError, OSError, subprocess.SubprocessError) as save_error:
                        round_record['wip_checkpoint_error'] = str(save_error)
                        print('WIP checkpoint could not be completed: ' + str(save_error), file=sys.stderr, flush=True)
                raise
            finally:
                round_record['elapsed_seconds'] = round(time.monotonic() - started, 3)
                round_record['finished_at'] = now()
                save_json(directory / 'outcome.json', round_record)
                record_workspace_fingerprint(root, summary)
                save_json(runtime / 'last.json', summary)
        else:
            summary['status'] = 'round_budget_exhausted'
        print(f'Stopped: {summary["status"]}. Current work and checkpoints are preserved.', flush=True)
        return 0
    except (StopRun, ValueError, TypeError, OSError, json.JSONDecodeError, subprocess.SubprocessError) as error:
        summary['status'] = 'stopped'
        summary['reason'] = str(error)
        print(f'STOP: {error}', file=sys.stderr, flush=True)
        return error.code if isinstance(error, StopRun) else 2
    except KeyboardInterrupt:
        summary['status'] = 'interrupted'
        print('Interrupted. Work has been preserved.', file=sys.stderr)
        return 130
    finally:
        if lock_owned:
            try:
                summary['finished_at'] = now()
                record_workspace_fingerprint(root, summary)
                if previous_loaded:
                    save_json(runtime / 'last.json', summary)
            except (OSError, subprocess.SubprocessError) as error:
                print('Runtime shutdown checkpoint could not be saved: ' + str(error),
                      file=sys.stderr, flush=True)
            finally:
                # Even a failed final fingerprint/checkpoint must release the
                # lock we own. Do not mask the original stop code on cleanup.
                try:
                    (lock / 'owner.json').unlink(missing_ok=True)
                    lock.rmdir()
                except OSError as error:
                    print('Runtime lock could not be released: ' + str(error),
                          file=sys.stderr, flush=True)


if __name__ == '__main__':
    raise SystemExit(main())


