"""Fail-closed identity and transcript checks for the one pinned subject."""
import hashlib
import json
import re
import subprocess
import tarfile
from collections import Counter
from pathlib import Path, PurePosixPath

PKG = "BreastSubtypeR"
VERSION = "1.7.1"
TARBALL = f"{PKG}_{VERSION}.tar.gz"
PIN = "435ddf764d239c7483f9506c5c4180b744c2ac05"
TREE = "07dfa8a7082f39f56c309d9c1b645b699026ae79"
INPUTS = "3412871440792f0597517b2870b5844825b70e772fbc804ca567702441207e7a"
TOTAL = "[ FAIL 0 | WARN 16 | SKIP 0 | PASS 59616 ]"
BTPE = "Buggy BTPE algorithm used for rbinom()"
CANDIDATE = "b4abc44185231e766347d0e312d35698e206ec2f"
CANDIDATE_TREE = "8c7964e96f183733b84aee6f1e9802a15b500088"
CANDIDATE_INPUTS = "bfcb5b5b5ccbfd4a602f5cc585c0d3ef35068a07aec11b529656425c99ae6b4a"
LONG_INPUTS = "92f8172a63c2b4cec275a1bea912a2ffc21e3ed394842bf88c245b753b71e824"
# 59,616 minus 1,248 paired AUTO assertions plus 20 new plot assertions.
DAILY = "[ FAIL 0 | WARN 16 | SKIP 0 | PASS 58388 ]"
DAILY_BLOCKS = "36e41adf08ecdd2360762cf3bdb7c94d507ca40ec02c6003a59c0bad017ceee3"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def save(path, data):
    path.write_text(json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(path):
    require(path.is_file() and not path.is_symlink(), "missing or linked " + path.name)
    return sha(path.read_bytes())


def files(root):
    require(root.is_dir() and not root.is_symlink(), "missing or linked " + root.name)
    return {f.relative_to(root).as_posix(): digest(f) for f in root.rglob("*")
            if f.is_file() or f.is_symlink()}


def checkout(path, revision, tree=None):
    def git(*args):
        return subprocess.check_output(["git", "--no-optional-locks", "-C", str(path), *args]).strip()
    require(git("rev-parse", "HEAD").decode() == revision, "HEAD mismatch in " + path.name)
    if tree:
        require(git("rev-parse", "HEAD^{tree}").decode() == tree, "wrong package tree")
    require(not git("status", "--porcelain", "--untracked-files=all", "--ignored"),
            "dirty checkout " + path.name)


def description(data):
    text = data.decode("utf-8")
    fields = {}
    for key in ("Package", "Version", "Packaged"):
        values = re.findall("^" + key + r":[ \t]+(.+)$", text, re.M)
        require(len(values) == 1 and values[0].strip(), "missing or duplicate " + key)
        fields[key] = values[0].strip()
    require((fields["Package"], fields["Version"]) == (PKG, VERSION), "wrong package or version")
    return fields


def unpack(tar, source, tests, out, candidate=False):
    """Only materialize authenticated tests. No archive-supplied path is extracted blindly."""
    expected = files(source / "tests")
    save(out / "test-inputs.json", expected)
    n, fingerprint = (101, CANDIDATE_INPUTS) if candidate else (100, INPUTS)
    require(len(expected) == n and sha(json.dumps(expected, sort_keys=True).encode()) == fingerprint,
            "source test inventory drift")
    long = files(source / "longtests") if candidate else {}
    if candidate:
        require(len(long) == 2 and sha(json.dumps(long, sort_keys=True).encode()) == LONG_INPUTS,
                "Long Tests inventory drift")
        require((source / ".BBSoptions").read_bytes() == b"RunLongTests: TRUE\n", "enrolment drift")
        save(out / "long-inputs.json", long)
    hashes = {}
    with tarfile.open(tar, "r:gz") as archive:
        for entry in archive:
            parts = PurePosixPath(entry.name).parts
            require(parts and parts[0] == PKG and ".." not in parts and "\\" not in entry.name
                    and ".github" not in parts, "unexpected tarball path")
            if entry.isdir():
                continue
            key = "/".join(parts[1:])
            require(entry.isfile() and key and key not in hashes, "non-regular or duplicate tar entry")
            data = archive.extractfile(entry).read()
            hashes[key] = sha(data)
            if key == "DESCRIPTION":
                desc = description(data)
            elif key.startswith("tests/"):
                name = key[6:]
                require(expected.get(name) == hashes[key], "test-input mismatch " + name)
                dest = tests / name
                dest.parent.mkdir(parents=True, exist_ok=True)
                dest.write_bytes(data)
    require("DESCRIPTION" in hashes, "missing tarball DESCRIPTION")
    require({k[10:]: v for k, v in hashes.items() if k.startswith("longtests/")} == long,
            "Long Tests tarball mismatch")
    require(files(tests) == expected, "missing or extra extracted tests")
    for folder in ("R", "data"):
        for name, value in files(source / folder).items():
            require(hashes.get(folder + "/" + name) == value, folder + " payload changed")
    require(hashes["NAMESPACE"] == digest(source / "NAMESPACE"), "NAMESPACE mismatch")
    save(out / "tar-contents.json", hashes)
    return expected, desc, hashes


def installation(check, desc, hashes, expected):
    lib = check / PKG
    require(not lib.is_symlink() and lib.resolve().parent == check.resolve(), "wrong library")
    require(description((lib / "DESCRIPTION").read_bytes()) == desc, "installed metadata mismatch")
    require(f"* DONE ({PKG})" in (check / "00install.out").read_text(encoding="utf-8").splitlines(),
            "installation did not complete")
    manifest = files(lib)
    for name in ("Meta/package.rds", f"R/{PKG}.rdb", f"R/{PKG}.rdx"):
        require(name in manifest and (lib / name).stat().st_size, "incomplete installation")
    for name in hashes:
        if name == "NAMESPACE" or name.startswith("data/"):
            require(manifest.get(name) == hashes[name], "installed payload mismatch " + name)
        if name.startswith("R/"):
            require(digest(check / "00_pkg_src" / PKG / name) == hashes[name], "checked R source changed")
    for name, value in expected.items():
        require(digest(check / "tests" / name) == value, "checked test changed " + name)
    require(files(check / "tests/testthat") == {k[9:]: v for k, v in expected.items()
            if k.startswith("testthat/")}, "unexpected testthat input")
    return manifest


def original_clock(check, out, total=TOTAL):
    rout = check / "tests/testthat.Rout"
    require(not (check / "tests/testthat.Rout.fail").exists(), "failed test transcript")
    lines = rout.read_text(encoding="utf-8").rstrip().splitlines()
    require(lines.count('> test_check("BreastSubtypeR")') == 1 and
            lines.count("> proc.time()") == 1 and lines[-3] == "> proc.time()" and
            lines[-2].split() == ["user", "system", "elapsed"], "incomplete original clock")
    values = lines[-1].split()
    require(len(values) == 3 and all(re.fullmatch(r"\d+(?:\.\d+)?", v) for v in values)
            and float(values[2]) > 0, "invalid original proc.time")
    starts = [i for i, line in enumerate(lines) if line.startswith("[ FAIL ")]
    warnings = Counter()
    for i, line in enumerate(lines):
        match = re.search(r"Warning \('([^:]+):\d+:\d+'\)", line)
        if match:
            require(lines[i+1].strip() == BTPE, "unexpected original warning text")
            warnings[match[1]] += 1
    clock = dict(zip(("user", "system", "elapsed"), map(float, values)))
    save(out / "original-test.json", dict(clock, totals=[lines[i] for i in starts], warnings=warnings))
    require(starts and all(lines[i] == total for i in starts) and
            lines.index('> test_check("BreastSubtypeR")') < starts[0] and
            not any(x.strip() not in ("", ">") for x in lines[starts[-1]+1:-3]),
            "ambiguous or changed original result")
    require(warnings == {"test-issue199-itr-bounds.R": 12, "test-pcapam50-locale-reference.R": 4}
            and lines.count(BTPE) == 16, "original warning drift")
    return clock


def check_gate(check, out, candidate=False):
    total = DAILY if candidate else TOTAL
    result = json.loads((out / "rcmdcheck-result.json").read_text(encoding="utf-8"))
    lines = (check / "00check.log").read_text(encoding="utf-8").splitlines()
    statuses = [s for s in lines if s.startswith("Status: ")]
    require(len(statuses) == 1 and statuses[0] == result["status_line"]
            and re.fullmatch(r"Status: (OK|[1-9]\d* NOTEs?)", statuses[0])
            and lines.count("* DONE") == 1 and "* checking tests ... OK" in lines
            and result["stage"] == "R CMD check" and result["completed"] is True
            and result["run_outcome"] == "success" and Path(result["rcheck_dir"]).resolve() == check.resolve()
            and result["counts"] == {"error": 0, "warning": 0, "note": 0 if statuses[0] == "Status: OK"
                                      else int(statuses[0].split()[1])}
            and result["tests"] == ["testthat.Rout"] and result["test_summary"] == [total],
            "ambiguous or failed validation gate")
    return original_clock(check, out, total)
