#!/usr/bin/env bash
# Push current AS4 main after checking the freshly fetched remote branch.
set -euo pipefail
cd "$(dirname "$0")/.."
expected='https://github.com/uedakazushi/as4.git'
branch="$(git symbolic-ref --quiet --short HEAD)"
if [[ "$branch" != 'main' ]]; then
  echo 'Refusing: checkout main first.' >&2
  exit 2
fi
if [[ -n "$(git status --porcelain)" ]]; then
  echo 'Refusing: uncommitted modifications present.' >&2
  exit 2
fi
if git remote get-url origin >/dev/null 2>&1; then
  url="$(git remote get-url origin)"
  if [[ "$url" != "$expected" && "$url" != 'git@github.com:uedakazushi/as4.git' ]]; then
    echo "Refusing: unexpected origin: $url" >&2
    exit 2
  fi
else
  git remote add origin "$expected"
fi
printf '%s\n' 'Checking the current remote main...'
existing="$(git ls-remote --heads origin refs/heads/main | awk '{print $1}')"
if [[ -n "$existing" ]]; then
  git fetch --no-tags origin refs/heads/main
  remote_main="$(git rev-parse --verify FETCH_HEAD)"
  if ! git merge-base --is-ancestor "$remote_main" HEAD; then
    echo 'Refusing: local main does not contain the current remote main.' >&2
    echo 'Start from current remote main and transfer any needed local file changes.' >&2
    exit 3
  fi
fi
printf '%s\n' 'Pushing the current main branch...'
git -c push.followTags=false push -u origin HEAD:refs/heads/main
local_sha="$(git rev-parse HEAD)"
remote_sha="$(git ls-remote --heads origin refs/heads/main | awk '{print $1}')"
if [[ "$local_sha" != "$remote_sha" ]]; then
  echo "Verification failed: local $local_sha, remote $remote_sha" >&2
  exit 4
fi
printf 'Verified pushed main: %s\n' "$remote_sha"
