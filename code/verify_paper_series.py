"""Verify the current paper series without running TeX or external services.

Run from any directory: python code/verify_paper_series.py
Use --json for a machine-readable report. --baseline PATH optionally compares
with an old repository during a reorganization; ordinary verification needs
only the current sources and papers/series.json, not the old repository.

Inputs are repository-root-relative. Comments and verbatim material are ignored;
macro input arguments containing # are skipped. This is a static source check,
not a TeX interpreter or a mathematical proof verification.
"""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from difflib import SequenceMatcher
from hashlib import sha256
from pathlib import Path
import json
import re


ROOT = Path(__file__).resolve().parents[1]
CONTROL = re.compile(r"\\([A-Za-z@]+|[^\n])(?:\*)?")
VERBATIM_ENVIRONMENTS = {"verbatim", "verbatim*", "Verbatim", "lstlisting", "minted", "comment"}
REFERENCE_COMMANDS = {
    "ref", "eqref", "pageref", "autoref", "cref", "Cref", "vref", "Vref",
    "nameref", "cpageref", "Cpageref", "labelcref", "labelcpageref",
}
RANGE_COMMANDS = {"crefrange", "Crefrange", "cpagerefrange", "Cpagerefrange"}
CITATION_COMMANDS = {
    "cite", "citep", "citet", "citealp", "citealt", "citeauthor", "citeyear",
    "citeyearpar", "parencite", "textcite", "autocite", "footcite", "smartcite",
    "supercite", "nocite",
}


def group(text, start, opening="{", closing="}"):
    """Read a balanced TeX group, preserving braces inside optional arguments."""
    while start < len(text) and text[start].isspace():
        start += 1
    if start == len(text) or text[start] != opening:
        return None, start
    depth, braces, pos = 1, 0, start + 1
    while pos < len(text):
        char = text[pos]
        if char == "\\":
            match = CONTROL.match(text, pos)
            pos = match.end() if match else pos + 1
            continue
        if opening == "[":
            if char == "{":
                braces += 1
            elif char == "}":
                braces -= 1
        if not braces:
            if char == opening:
                depth += 1
            elif char == closing:
                depth -= 1
                if not depth:
                    return text[start + 1:pos], pos + 1
        pos += 1
    raise ValueError("unclosed TeX argument")


def mask_noncode(text):
    """Replace ignored text by spaces, retaining offsets and line numbers."""
    chars = list(text)

    def blank(start, end):
        for pos in range(start, end):
            if chars[pos] != "\n":
                chars[pos] = " "

    pos = 0
    while pos < len(text):
        if text[pos] == "%":
            end = text.find("\n", pos)
            end = len(text) if end < 0 else end
            blank(pos, end)
            pos = end
        elif text[pos] == "\\":
            match = CONTROL.match(text, pos)
            if not match:
                pos += 1
                continue
            name = match.group(1)
            if name == "verb" and match.end() < len(text):
                delimiter = text[match.end()]
                end = text.find(delimiter, match.end() + 1)
                if end >= 0:
                    blank(pos, end + 1)
                    pos = end + 1
                    continue
            if name == "begin":
                environment, end = group(text, match.end())
                if environment in VERBATIM_ENVIRONMENTS:
                    ending = "\\end{" + environment + "}"
                    finish = text.find(ending, end)
                    finish = len(text) if finish < 0 else finish + len(ending)
                    blank(pos, finish)
                    pos = finish
                    continue
            # Control symbols consume escaped percent signs and double slashes.
            pos = match.end()
        else:
            pos += 1
    return "".join(chars)


def commands(text):
    for match in CONTROL.finditer(text):
        name = match.group(1)
        if name == "endinput":
            return
        if name not in ({"input", "include", "label", "bibitem", "hyperref"}
                        | REFERENCE_COMMANDS | RANGE_COMMANDS | CITATION_COMMANDS):
            continue
        pos = match.end()
        options = []
        while True:
            option, end = group(text, pos, "[", "]")
            if option is None:
                break
            options.append(option)
            pos = end
        if name == "hyperref":
            if options:
                yield "ref", options[0], match.start()
            continue
        argument, pos = group(text, pos)
        if argument is None and name == "input":
            bare = re.match(r"\s*([^\s{}]+)", text[pos:])
            argument = bare.group(1) if bare else None
        if argument is None:
            continue
        yield name, argument.strip(), match.start()
        if name in RANGE_COMMANDS:
            argument, pos = group(text, pos)
            if argument is not None:
                yield "ref", argument.strip(), match.start()


def is_proof(path):
    return path.startswith("research/proofs/")


class Sources:
    def __init__(self, root):
        self.root = Path(root).resolve()
        self.cache = {}
        self.visits = Counter()
        self.proofs = Counter()
        self.entry_proofs = Counter()
        self.labels = defaultdict(list)
        self.references = defaultdict(list)
        self.citations = defaultdict(list)
        self.bibliography = defaultdict(list)
        self.skipped_macro_inputs = []
        self.errors = []

    def error(self, code, message, locations=()):
        self.errors.append({"code": code, "message": message, "locations": list(locations)})

    def read(self, path):
        if path not in self.cache:
            raw = (self.root / path).read_bytes()
            text = mask_noncode(raw.decode("utf-8"))
            self.cache[path] = (raw, text, list(commands(text)))
        return self.cache[path]

    def walk(self, path, paper, active=(), origin=None):
        if path in active:
            self.error("input-cycle", " -> ".join((*active, path)), [origin] if origin else [])
            return
        if not (self.root / path).is_file():
            self.error("missing-input", path, [origin] if origin else [])
            return
        try:
            _, text, events = self.read(path)
        except (OSError, UnicodeError, ValueError) as error:
            self.error("unreadable-source", f"{path}: {error}")
            return
        self.visits[(paper, path)] += 1
        if is_proof(path):
            self.proofs[path] += 1
            if not active or not is_proof(active[-1]):
                self.entry_proofs[path] += 1
        for command, value, offset in events:
            location = {"paper": paper, "path": path, "line": text.count("\n", 0, offset) + 1}
            if command in {"input", "include"}:
                if "#" in value:
                    self.skipped_macro_inputs.append(location)
                    continue
                if "\\" in value:
                    self.error("dynamic-input", f"Cannot resolve input {value!r}", [location])
                    continue
                child = (self.root / value).resolve()
                if not child.is_file() and not child.suffix:
                    child = child.with_suffix(".tex")
                try:
                    relative = child.relative_to(self.root).as_posix()
                except ValueError:
                    self.error("outside-input", value, [location])
                    continue
                self.walk(relative, paper, (*active, path), location)
                continue
            if "#" in value:
                continue
            if command == "label":
                self.labels[value].append(location)
            elif command == "bibitem":
                self.bibliography[value].append(location)
            else:
                destination = (self.citations if command in CITATION_COMMANDS else self.references)
                for key in value.split(","):
                    key = key.strip()
                    if key and not (command == "nocite" and key == "*"):
                        destination[key].append(location)

    def digest(self, paths):
        digest = sha256()
        for path in sorted(paths):
            digest.update(path.encode("utf-8"))
            digest.update(b"\0")
            digest.update(sha256(self.read(path)[0]).digest())
        return digest.hexdigest()


def read_series_sources(root, manifest_path="papers/series.json"):
    """Read the actual recursive series inputs in manifest and source order.

    Coverage validators use this collector instead of assuming that every proof
    is a direct input of the main paper. It checks source readability, not the
    mathematical claims or the recorded dependency certificates.
    """
    sources = Sources(root)
    manifest = json.loads((sources.root / manifest_path).read_text(encoding="utf-8"))
    papers = [paper["path"] for paper in manifest["papers"]]
    if len(papers) != len(set(papers)):
        raise ValueError(f"Duplicate paper paths in {manifest_path}")
    for paper in papers:
        sources.walk(paper, paper)
    if sources.errors:
        details = "\n".join(f"{error['code']}: {error['message']}" for error in sources.errors)
        raise ValueError(f"Paper series source errors:\n{details}")
    return sources


def proof_blocks(text):
    """Locate inline proof environments for the optional migration comparison."""
    expression = re.compile(r"\\(begin|end)\{proof\}")
    depth, start = 0, None
    for match in expression.finditer(text):
        if match.group(1) == "begin":
            if depth == 0:
                start = match.start()
            depth += 1
        else:
            depth -= 1
            if depth == 0 and start is not None:
                yield text[start:match.end()], text.count("\n", 0, start) + 1


def compare_baseline(current, baseline_root):
    baseline = Sources(baseline_root)
    baseline.walk("papers/as4.tex", "papers/as4.tex")
    current.errors.extend(baseline.errors)
    old, new = set(baseline.proofs), set(current.proofs)
    for path in sorted(old - new):
        current.error("baseline-missing-proof", path)
    for path in sorted(new - old):
        current.error("baseline-extra-proof", path)
    for path in sorted(old & new):
        if baseline.proofs[path] != current.proofs[path]:
            current.error("baseline-proof-multiplicity", f"{path}: {baseline.proofs[path]} -> {current.proofs[path]}")
        if baseline.read(path)[0] != current.read(path)[0]:
            current.error("baseline-proof-content", path)
    for label in sorted(set(baseline.labels) - set(current.labels)):
        current.error("baseline-missing-label", label, baseline.labels[label])

    candidates = []
    normalize = lambda text: re.sub(r"\s+", "", text)
    for path, (_, text, _) in current.cache.items():
        if not is_proof(path):
            for block, line in proof_blocks(text):
                candidates.append((normalize(block), path, line))
    original = list(proof_blocks(baseline.read("papers/as4.tex")[1]))
    unchanged, revised = [], []
    for block, line in original:
        content = normalize(block)
        exact = [candidate for candidate in candidates if candidate[0] == content]
        if exact:
            unchanged.append({"baseline_line": line, "path": exact[0][1], "line": exact[0][2]})
        else:
            best = max(candidates, key=lambda candidate: SequenceMatcher(None, content, candidate[0], autojunk=False).ratio(), default=None)
            revised.append({"baseline_line": line,
                            "closest_path": best[1] if best else None,
                            "closest_line": best[2] if best else None,
                            "note": "Inline proof is not verbatim; inspect the revision mathematically."})
    return {"proof_count": sum(baseline.proofs.values()),
            "unique_proofs": len(baseline.proofs), "labels": len(baseline.labels),
            "inline_proofs": len(original), "inline_unchanged": unchanged,
            "inline_revised_needing_review": revised}


def verify(root, manifest_path="papers/series.json", baseline_root=None):
    sources = Sources(root)
    manifest = json.loads((sources.root / manifest_path).read_text(encoding="utf-8"))
    papers = [paper["path"] for paper in manifest["papers"]]
    if len(papers) != len(set(papers)):
        sources.error("duplicate-paper", "The manifest repeats a paper path")
    for paper in papers:
        sources.walk(paper, paper)
    for path, count in sources.proofs.items():
        if count != 1:
            locations = [{"paper": paper, "path": path, "count": visits}
                         for (paper, name), visits in sources.visits.items() if name == path]
            sources.error("duplicate-proof", f"{path}: {count} occurrences", locations)
    for label, locations in sources.labels.items():
        if len(locations) != 1:
            sources.error("duplicate-label", label, locations)
    for label in sorted(set(sources.references) - set(sources.labels)):
        sources.error("undefined-reference", label, sources.references[label])

    bibliography = Sources(root)
    bibliography.walk("references.tex", "references.tex")
    sources.errors.extend(bibliography.errors)
    for key, locations in bibliography.bibliography.items():
        if len(locations) != 1:
            sources.error("duplicate-bibliography-key", key, locations)
    for key, locations in sources.citations.items():
        if key not in bibliography.bibliography:
            sources.error("undefined-citation", key, locations)
        else:
            available = {location["paper"] for location in sources.bibliography[key]}
            missing = [location for location in locations if location["paper"] not in available]
            if missing:
                sources.error("paper-missing-bibliography-key", key, missing)

    actual = {
        "proof_input_count": len(sources.entry_proofs),
        "proof_sources_sha256": sources.digest(sources.entry_proofs),
        "recursive_proof_input_count": len(sources.proofs),
        "recursive_proof_sources_sha256": sources.digest(sources.proofs),
    }
    for field, value in actual.items():
        if manifest.get(field) != value:
            sources.error("manifest-mismatch", f"{field}: expected {manifest.get(field)!r}; actual {value!r}")
    baseline_report = compare_baseline(sources, baseline_root) if baseline_root else None
    return {"status": "PASS" if not sources.errors else "FAIL", "papers": papers,
            **actual, "proof_occurrences": sum(sources.proofs.values()),
            "unique_source_files": len(sources.cache), "labels": len(sources.labels),
            "reference_keys": len(sources.references), "citation_keys": len(sources.citations),
            "bibliography_keys": len(bibliography.bibliography),
            "skipped_macro_inputs": sources.skipped_macro_inputs,
            "baseline": baseline_report, "errors": sources.errors}


def main(argv=None):
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--manifest", default="papers/series.json")
    parser.add_argument("--baseline", type=Path, help="Old repository root for the optional migration check")
    parser.add_argument("--json", action="store_true", help="Print the complete report as JSON")
    args = parser.parse_args(argv)
    try:
        result = verify(args.root, args.manifest, args.baseline)
    except (OSError, UnicodeError, ValueError, KeyError, TypeError) as error:
        result = {"status": "FAIL", "errors": [{"code": "configuration", "message": str(error), "locations": []}]}
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        if "papers" in result:
            print(f"{result['status']}: {len(result['papers'])} papers; "
                  f"{result['proof_input_count']} entry proof inputs; "
                  f"{result['recursive_proof_input_count']} recursive proof sources; "
                  f"{result['proof_occurrences']} proof occurrences; {result['labels']} labels; "
                  f"{result['citation_keys']}/{result['bibliography_keys']} citation/bibliography keys")
            print("Recursive proof SHA256: " + result["recursive_proof_sources_sha256"])
        for error in result["errors"]:
            print(f"ERROR [{error['code']}]: {error['message']}")
            for location in error["locations"]:
                print(f"  {location['path']}:{location.get('line', '?')} ({location.get('paper', '')})")
        baseline = result.get("baseline")
        if baseline:
            print(f"BASELINE: {baseline['unique_proofs']} unique proof sources; "
                  f"{len(baseline['inline_unchanged'])}/{baseline['inline_proofs']} inline proofs retained verbatim")
            for revision in baseline["inline_revised_needing_review"]:
                print(f"REVIEW: baseline inline proof at line {revision['baseline_line']}; "
                      f"closest current proof: {revision['closest_path']}:{revision['closest_line']}")
    return 0 if result["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
