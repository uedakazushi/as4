#!/usr/bin/env python3
"""Select, verify and restore pinned AS4 inputs; never run mathematical checks.

Only ``fetch`` uses the network. ``pin`` copies an already registered catalog
entry into the local lock. Neither operation publishes or deletes any data.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import shlex
import subprocess
import sys
import tarfile
import tempfile
from urllib import error, parse, request


BLOCKED_INPUT = 20
CHUNK = 1024 * 1024
ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,127}\Z")
SHA256 = re.compile(r"[0-9a-f]{64}\Z")
REPOSITORY = re.compile(r"[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+\Z")
ASSET_FIELDS = {"release_id", "asset_id", "name", "size", "sha256", "format", "members"}
REDIRECT_HOSTS = {"api.github.com", "release-assets.githubusercontent.com",
                  "objects.githubusercontent.com"}


class AssetError(Exception):
    """An unavailable or invalid input, not a mathematical failure."""


def require(condition, message):
    if not condition:
        raise AssetError(message)


def object_fields(value, fields, label):
    require(isinstance(value, dict) and set(value) == fields,
            f"{label}: unexpected or missing fields")


def valid_path(value):
    require(isinstance(value, str) and 0 < len(value) <= 4096,
            "member path must be a nonempty relative POSIX path")
    path = PurePosixPath(value)
    require(not path.is_absolute() and str(path) == value and
            not any(p in {".", "..", ".git", ".hg", ".svn"} for p in path.parts) and
            "\\" not in value and not any(ord(c) < 32 or ord(c) == 127 for c in value),
            "unsafe member path")
    require(value.startswith(("certificates/", "research_inputs/",
                              "research/experiments/", "work/")),
            "member path is outside the calculation-input directories")
    return value


def validate_asset(asset):
    object_fields(asset, ASSET_FIELDS, "asset")
    for key in ("release_id", "asset_id"):
        require(type(asset[key]) is int and asset[key] > 0, f"invalid {key}")
    name = asset["name"]
    require(isinstance(name, str) and name not in {"", ".", ".."} and
            "/" not in name and "\\" not in name and
            not any(ord(c) < 32 or ord(c) == 127 for c in name), "invalid asset name")
    require(type(asset["size"]) is int and 0 <= asset["size"] < 2**31,
            "asset size must be less than 2 GiB")
    require(isinstance(asset["sha256"], str) and SHA256.fullmatch(asset["sha256"]),
            "invalid asset SHA-256")
    require(isinstance(asset["format"], str) and asset["format"] in {"file", "tar"},
            "unsupported asset format")
    members = asset["members"]
    require(isinstance(members, list) and members, "asset has no members")
    paths = set()
    for member in members:
        object_fields(member, {"path", "size", "sha256"}, "member")
        path = valid_path(member["path"])
        require(path not in paths, "duplicate member path")
        paths.add(path)
        require(type(member["size"]) is int and member["size"] >= 0, "invalid member size")
        require(isinstance(member["sha256"], str) and SHA256.fullmatch(member["sha256"]),
                "invalid member SHA-256")
    if asset["format"] == "file":
        require(len(members) == 1 and all(members[0][k] == asset[k] for k in ("size", "sha256")),
                "file asset must have one member with identical size and SHA-256")


def validate_assets(assets):
    require(isinstance(assets, dict), "assets must be an object keyed by asset ID")
    for key, asset in assets.items():
        require(ID.fullmatch(key) is not None, "invalid logical asset ID")
        validate_asset(asset)


def no_duplicate_keys(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate JSON key")
        result[key] = value
    return result


def read_json(path):
    require(not path.is_symlink(), "metadata must not be a symlink")
    try:
        return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=no_duplicate_keys)
    except (OSError, ValueError) as exc:
        raise AssetError(f"cannot read JSON metadata: {path}") from exc


def load_lock(root):
    lock = read_json(root / "assets/lock.json")
    object_fields(lock, {"schema_version", "data_repository", "catalog_path", "assets"}, "lock")
    require(type(lock["schema_version"]) is int and lock["schema_version"] == 1, "unsupported lock schema")
    require(isinstance(lock["data_repository"], str) and
            REPOSITORY.fullmatch(lock["data_repository"]) and
            all(p not in {".", ".."} for p in lock["data_repository"].split("/")),
            "invalid data repository")
    require(lock["catalog_path"] == "catalog.json", "unsupported catalog path")
    validate_assets(lock["assets"])
    return lock


def load_catalog(root, lock, data_root=None):
    location = Path(data_root or os.environ.get("AS4_DATA_ROOT") or root.parent / "as4-data").resolve()
    path = location / lock["catalog_path"]
    info = {"status": "missing", "path": str(path), "repository": lock["data_repository"]}
    if not path.exists() and not path.is_symlink():
        return None, info
    catalog = read_json(path)
    object_fields(catalog, {"schema_version", "repository", "assets"}, "catalog")
    require(type(catalog["schema_version"]) is int and catalog["schema_version"] == 1 and
            catalog["repository"] == lock["data_repository"],
            "catalog schema or repository does not match the lock")
    validate_assets(catalog["assets"])
    info["status"] = "recognized"
    return catalog, info


def load_profile(root, name, lock):
    require(ID.fullmatch(name) is not None, "invalid profile name")
    profile = read_json(root / "assets/profiles" / (name + ".json"))
    object_fields(profile, {"schema_version", "description", "assets", "commands"}, "profile")
    require(type(profile["schema_version"]) is int and profile["schema_version"] == 1 and
            isinstance(profile["description"], str),
            "invalid profile schema or description")
    require(isinstance(profile["assets"], list) and all(isinstance(a, str) for a in profile["assets"])
            and len(set(profile["assets"])) == len(profile["assets"]), "invalid profile asset IDs")
    require(isinstance(profile["commands"], list) and
            all(isinstance(c, str) and c for c in profile["commands"]), "invalid profile commands")
    validate_selection(profile["assets"], lock)
    return profile


def validate_selection(ids, lock):
    paths = set()
    for key in ids:
        require(key in lock["assets"], f"unregistered asset in selection: {key}")
        for member in lock["assets"][key]["members"]:
            require(member["path"] not in paths, "selection assigns the same path to multiple assets")
            paths.add(member["path"])


def select_paths(root, requested, lock):
    by_path = {}
    for key, asset in lock["assets"].items():
        for member in asset["members"]:
            by_path.setdefault(member["path"], []).append((key, member))

    def locate(path):
        choices = by_path.get(path, [])
        require(choices, f"unregistered input path: {path}")
        require(len(choices) == 1, f"multiple pinned assets for {path}; choose a profile")
        return choices[0]

    selected = {}
    for path in requested:
        valid_path(path)
        if path in by_path:
            selected[locate(path)[0]] = None
            continue
        manifest_path = destination(root, path + ".parts.json")
        require(manifest_path.is_file(), f"unregistered input path: {path}")
        manifest = read_json(manifest_path)
        basename = PurePosixPath(path).name
        require(isinstance(manifest, dict) and manifest.get("logical_filename") == basename,
                f"split manifest does not describe {path}")
        chunks = manifest.get("chunks")
        require(isinstance(chunks, list) and chunks, f"split manifest has no chunks: {path}")
        for index, chunk in enumerate(chunks):
            name = f"{basename}.part{index:03d}"
            require(isinstance(chunk, dict) and chunk.get("filename") == name,
                    f"invalid split member name or order: {path}")
            relative = str(PurePosixPath(path).with_name(name))
            key, item = locate(relative)
            require((chunk.get("bytes"), chunk.get("sha256")) == (item["size"], item["sha256"]),
                    f"split manifest differs from the lock: {relative}")
            selected[key] = None
    ids = list(selected)
    validate_selection(ids, lock)
    return {"description": "Assets selected by original input path.", "assets": ids, "commands": []}


def destination(root, relative, create_parents=False):
    """Do not follow an existing symlink in any restored member's path."""
    valid_path(relative)
    current = root
    for part in PurePosixPath(relative).parts:
        current = current / part
        require(not current.is_symlink(), f"symlink in input path: {relative}")
        if current != root / relative:
            if create_parents:
                current.mkdir(exist_ok=True)
            require(not current.exists() or current.is_dir(), f"non-directory in input path: {relative}")
    return current


def digest_file(path):
    digest = hashlib.sha256()
    size = 0
    with path.open("rb") as stream:
        while chunk := stream.read(CHUNK):
            size += len(chunk)
            digest.update(chunk)
    return size, digest.hexdigest()


def matches(path, item):
    return (path.is_file() and not path.is_symlink() and path.stat().st_size == item["size"] and
            digest_file(path) == (item["size"], item["sha256"]))


def validation_selection(root, name, lock):
    """Resolve a registered command to the static paths found during migration."""
    index = root / "assets/migration/registered-candidates-8795269b.json.gz"
    with gzip.open(index, "rt", encoding="utf-8") as stream:
        entries = json.load(stream)["entries"]
    matches = []
    for entry in entries:
        command = entry["command"]
        script = command[1] if len(command) > 1 else command[0]
        if name in (shlex.join(command), script, Path(script).name):
            matches.append(entry)
    require(matches, f"unknown registered verification: {name}")
    require(len(matches) == 1, f"ambiguous verification: {name}; use the full command")
    entry = matches[0]
    registered = {member["path"] for asset in lock["assets"].values() for member in asset["members"]}
    paths = sorted(registered.intersection(entry["candidate_paths"]))
    selection = select_paths(root, paths, lock)
    selection["description"] = "Static asset candidates for a registered verification."
    selection["commands"] = [shlex.join(entry["command"])]
    selection["review_flags"] = entry["review_flags"]
    return selection


def inspect(root, profile_name, data_root=None, verify=True, paths=(), *, selection=None):
    lock = load_lock(root)
    catalog, catalog_info = load_catalog(root, lock, data_root)
    profile = selection
    if profile is None:
        profile = select_paths(root, paths, lock) if paths else load_profile(root, profile_name, lock)
    validate_selection(profile["assets"], lock)
    inputs, problems = [], []
    missing_bytes = restore_bytes = temporary_bytes = 0
    for key in profile["assets"]:
        asset = lock["assets"][key]
        if catalog is not None:
            require(catalog["assets"].get(key) == asset, f"catalog differs from pinned asset: {key}")
        members = []
        for item in asset["members"]:
            path = destination(root, item["path"])
            if not path.exists():
                state = "missing"
                restore_bytes += item["size"]
            elif not path.is_file() or path.stat().st_size != item["size"]:
                state = "conflict"
            elif verify:
                state = "verified" if matches(path, item) else "conflict"
            else:
                state = "present_unverified"
            if state in {"missing", "conflict"}:
                problems.append(f"{state}: {item['path']}")
            members.append({"path": item["path"], "status": state})
        needed = any(m["status"] in {"missing", "conflict"} for m in members)
        # Plan uses only stat, so existing bytes remain unverified. Count their
        # package too rather than claiming a zero-byte upper bound prematurely.
        if needed or (not verify and members):
            missing_bytes += asset["size"]
            temporary_bytes = max(temporary_bytes, asset["size"] + sum(m["size"] for m in asset["members"]))
        inputs.append({"id": key, "members": members, "restore_needed": needed})
    result = {"status": ("BLOCKED_INPUT" if problems else "READY") if verify else "PLANNED",
              "profile": profile_name, "description": profile["description"],
              "required_assets": len(profile["assets"]),
              "required_bytes": sum(lock["assets"][key]["size"] for key in profile["assets"]),
              "download_bytes_upper_bound": missing_bytes, "restore_bytes": restore_bytes,
              "temporary_bytes_upper_bound": temporary_bytes,
              "catalog": catalog_info, "inputs": inputs, "commands": profile["commands"],
              "transport_verified": False, "problems": problems,
              "scope": "Input availability only; no mathematical verifier was run."}
    if "review_flags" in profile:
        result["review_flags"] = profile["review_flags"]
        result["scope"] = "Static dependency candidates; runtime inputs and outputs can differ."
    return result, lock


class SafeRedirect(request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        try:
            target = parse.urlsplit(newurl)
            allowed = (target.scheme == "https" and target.hostname in REDIRECT_HOSTS and
                       target.port in {None, 443} and not target.username and not target.password)
        except ValueError:
            allowed = False
        require(allowed, "asset redirect requires an unapproved host or insecure URL")
        redirected = super().redirect_request(req, fp, code, msg, headers, newurl)
        if redirected is not None and target.hostname != parse.urlsplit(req.full_url).hostname:
            for key in list(redirected.headers):
                if key.lower() in {"authorization", "cookie", "proxy-authorization"}:
                    del redirected.headers[key]
            for key in list(redirected.unredirected_hdrs):
                if key.lower() in {"authorization", "cookie", "proxy-authorization"}:
                    del redirected.unredirected_hdrs[key]
        return redirected


def github_token():
    """Only documented explicit environment inputs or the normal gh login."""
    token = os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN")
    if not token and shutil.which("gh"):
        try:
            result = subprocess.run(["gh", "auth", "token", "--hostname", "github.com"],
                                    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                                    text=True, timeout=15, check=False)
            if result.returncode == 0:
                token = result.stdout.strip()
        except (OSError, subprocess.SubprocessError):
            pass
    require(not token or re.fullmatch(r"[A-Za-z0-9_.~+/-]+=*", token), "invalid credential format")
    return token


def copy_checked(source, target, item):
    """Bound the stream by the pinned size, including compressed archive members."""
    digest = hashlib.sha256()
    size = 0
    with target.open("xb") as output:
        while chunk := source.read(CHUNK):
            size += len(chunk)
            require(size <= item["size"], "asset stream exceeds its pinned size")
            digest.update(chunk)
            output.write(chunk)
    require((size, digest.hexdigest()) == (item["size"], item["sha256"]),
            "asset size or SHA-256 mismatch")


def download(repository, asset, target):
    headers = {"Accept": "application/octet-stream", "User-Agent": "as4-assets/1"}
    token = github_token()
    if token:
        headers["Authorization"] = "Bearer " + token
    url = f"https://api.github.com/repos/{repository}/releases/assets/{asset['asset_id']}"
    try:
        with request.build_opener(SafeRedirect()).open(request.Request(url, headers=headers), timeout=60) as stream:
            copy_checked(stream, target, asset)
    except error.HTTPError as exc:
        raise AssetError(f"asset download returned HTTP {exc.code}; check repository read access") from None
    except (error.URLError, TimeoutError) as exc:
        raise AssetError("asset download failed; check authentication and allowed network hosts") from None


def cache_blob(asset, repository, cache_root):
    cache_root = cache_root.resolve()
    cache_root.mkdir(parents=True, exist_ok=True)
    cached = cache_root / asset["sha256"]
    require(not cached.is_symlink(), "cache entry must not be a symlink")
    if cached.exists():
        require(matches(cached, asset), "cache hash mismatch; remove that cache entry before retrying")
        return cached, False
    with tempfile.TemporaryDirectory(prefix="download-", dir=cache_root) as temporary:
        staged = Path(temporary) / "payload"
        download(repository, asset, staged)
        staged.chmod(0o444)
        try:
            os.link(staged, cached)  # Atomic cache creation; never links a working input.
        except FileExistsError:
            require(matches(cached, asset), "another process created an inconsistent cache entry")
    return cached, True


def install_copy(source, root, member):
    target = destination(root, member["path"], create_parents=True)
    if target.exists():
        require(matches(target, member), f"refusing to overwrite input: {member['path']}")
        return
    with tempfile.TemporaryDirectory(prefix=".as4-copy-", dir=target.parent) as temporary:
        copied = Path(temporary) / "input"
        with source.open("rb") as stream:
            copy_checked(stream, copied, member)
        try:
            # This verified independent copy is linked once for no-clobber atomic
            # installation, then its temporary name is removed. No cache inode
            # is shared with the writable result.
            os.link(copied, target)
        except FileExistsError:
            require(matches(target, member), f"input changed during restoration: {member['path']}")


def restore(root, asset, blob):
    if asset["format"] == "file":
        install_copy(blob, root, asset["members"][0])
        return
    expected = {m["path"]: m for m in asset["members"]}
    seen = set()
    with tempfile.TemporaryDirectory(prefix="as4-restore-") as temporary:
        staging = Path(temporary)
        try:
            with tarfile.open(blob, "r:*") as archive:
                for entry in archive:
                    valid_path(entry.name)
                    require(entry.name in expected and entry.name not in seen and
                            entry.isfile() and entry.sparse is None,
                            "archive contains an unregistered, duplicate or non-regular member")
                    seen.add(entry.name)
                    item = expected[entry.name]
                    require(entry.size == item["size"], "archive member size differs from the lock")
                    target = destination(staging, entry.name, create_parents=True)
                    with archive.extractfile(entry) as stream:
                        copy_checked(stream, target, item)
        except (tarfile.TarError, EOFError) as exc:
            raise AssetError("invalid asset archive") from exc
        require(seen == set(expected), "archive is missing registered members")
        for member in asset["members"]:
            install_copy(staging / member["path"], root, member)


def fetch(root, profile_name, data_root=None, cache_root=None, paths=(), *, selection=None):
    result, lock = inspect(root, profile_name, data_root, paths=paths, selection=selection)
    require(not any(m["status"] == "conflict" for a in result["inputs"] for m in a["members"]),
            "existing input differs from the lock; preserve or move it before fetching")
    cache_root = Path(cache_root or os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "as4/sha256"
    downloaded = []
    for item in result["inputs"]:
        if item["restore_needed"]:
            asset = lock["assets"][item["id"]]
            blob, online = cache_blob(asset, lock["data_repository"], cache_root)
            if online:
                downloaded.append(item["id"])
            restore(root, asset, blob)
    checked, _ = inspect(root, profile_name, data_root, paths=paths, selection=selection)
    checked["downloaded_assets"] = downloaded
    checked["transport_verified"] = bool(downloaded)
    return checked


def pin(root, ids, data_root=None):
    require(ids, "pin requires at least one --asset ID")
    path = root / "assets/lock.json"
    before = path.read_bytes()
    lock = load_lock(root)
    catalog, _ = load_catalog(root, lock, data_root)
    require(catalog is not None, "pin requires the local as4-data catalog")
    for key in ids:
        require(key in catalog["assets"], f"asset has not been registered: {key}")
        require(key not in lock["assets"] or lock["assets"][key] == catalog["assets"][key],
                f"refusing to change an existing asset pin: {key}")
        lock["assets"][key] = catalog["assets"][key]
    if read_json(path) == lock:
        return {"status": "PINNED", "assets": ids, "scope": "Pins already match; no files changed."}
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        json.dump(lock, stream, ensure_ascii=False, indent=2)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    try:
        require(path.read_bytes() == before, "lock changed during pin; retry without overwriting parallel edits")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return {"status": "PINNED", "assets": ids, "scope": "Local metadata only; no input fetched or verified."}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("plan", "check", "fetch", "pin"))
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--profile")
    selection.add_argument("--path", action="append", help="original input path to select; repeat as needed")
    selection.add_argument("--validation", help="plan static candidates by registered script or full command")
    selection.add_argument("--all-assets", action="store_true", help="explicitly select the entire fixed lock")
    parser.add_argument("--data-root", type=Path)
    parser.add_argument("--asset", action="append", help="registered ID to pin; repeat for multiple IDs")
    parser.add_argument("--json", action="store_true", help="machine-readable result")
    args = parser.parse_args(argv)
    profile_name = args.profile or args.validation or ("all-assets" if args.all_assets else "paths" if args.path else "core")
    root = Path(__file__).resolve().parents[1]
    try:
        require(args.action == "pin" or not args.asset, "--asset is only used with pin")
        require(args.action != "pin" or not any((args.path, args.validation, args.all_assets, args.profile)),
                "pin uses --asset instead of an input selection")
        require(not args.validation or args.action == "plan",
                "static candidates are a plan only; use --profile, --path or --all-assets to fetch inputs")
        chosen = None
        if args.validation:
            chosen = validation_selection(root, args.validation, load_lock(root))
        elif args.all_assets:
            chosen = {"description": "All fixed calculation assets.", "commands": [],
                      "assets": list(load_lock(root)["assets"])}
        if args.action == "pin":
            result = pin(root, args.asset, args.data_root)
        elif args.action == "fetch":
            result = fetch(root, profile_name, args.data_root, paths=args.path, selection=chosen)
        else:
            result, _ = inspect(root, profile_name, args.data_root, verify=args.action == "check",
                                paths=args.path, selection=chosen)
    except (AssetError, OSError) as exc:
        # Never include HTTP exception URLs, gh stderr or credential values.
        message = str(exc) if isinstance(exc, AssetError) else "local filesystem operation failed"
        result = {"status": "BLOCKED_INPUT", "profile": profile_name, "problems": [message],
                  "transport_verified": False, "scope": "No mathematical verifier was run."}
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        print(result["status"] + ": " + result.get("description", result.get("scope", "")))
        for key in ("required_assets", "required_bytes", "download_bytes_upper_bound", "restore_bytes"):
            if key in result:
                print(f"{key}: {result[key]}")
        if "catalog" in result:
            print("catalog: " + result["catalog"]["status"])
        if "review_flags" in result:
            for item in result["inputs"]:
                print("candidate asset: " + item["id"])
            for flag in result["review_flags"]:
                print("review: " + flag)
        for problem in result.get("problems", []):
            print(problem)
        for command in result.get("commands", []):
            print("command (not run): " + command)
    return BLOCKED_INPUT if result["status"] == "BLOCKED_INPUT" else 0


if __name__ == "__main__":
    sys.exit(main())
