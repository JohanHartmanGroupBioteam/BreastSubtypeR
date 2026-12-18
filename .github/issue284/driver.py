"""Matched independent ordinary checks on one native runner. Python standard library only. Run with python3 -B."""
import csv
import json
import ctypes
import math
import os
import platform
import shutil
import subprocess as sp
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path

from checks import (CANDIDATE, CANDIDATE_TREE, DAILY_BLOCKS, PIN, TREE, PKG, TARBALL,
                    BTPE, check_gate, checkout, digest, files, sha,
                    installation, require, save, unpack)


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def verify(root, out, prepare=False):
    subject, controller = root / "subject", root / "controller"
    require((os.environ["PIN"], os.environ["TREE"]) == (PIN, TREE), "package pin changed")
    revision = os.environ["GITHUB_SHA"]
    checkout(subject, PIN, TREE)
    checkout(controller, revision)
    require(os.environ["CANDIDATE"] == CANDIDATE, "candidate pin changed")
    checkout(root / "candidate", CANDIDATE, CANDIDATE_TREE)
    index = int(os.environ["PAIR"])
    require(index in (1, 2, 3), "unexpected pair")
    order = ["B", "A"] if index == 2 else ["A", "B"]
    refs = dict(controller=revision, subject=PIN, tree=TREE, replicate=os.environ["REPLICATE"],
                run=os.environ["GITHUB_RUN_ID"], attempt=os.environ["GITHUB_RUN_ATTEMPT"])
    refs.update(candidate=CANDIDATE, candidate_tree=CANDIDATE_TREE, order=order, pair=index,
                cpu=os.environ["CPU"], candidate_ci=files(root / "candidate/.github"))
    for name in ("DESCRIPTION", "NAMESPACE", ".github/ci/lanes.json"):
        require(digest(subject / name) == digest(root / "candidate" / name), "package drift " + name)
    refs["drivers"] = files(controller / ".github/issue284")
    refs["workflow"] = digest(controller / ".github/workflows/issue-284-timing.yaml")
    refs["subject_ci"] = files(subject / ".github")
    record = out / "inputs.json"
    if prepare:
        save(record, refs)
    else:
        require(json.loads(record.read_text(encoding="utf-8")) == refs, "input digest mismatch")


def host(out):
    machine = {"ARM64": "aarch64", "X64": "x86_64"}[os.environ["RUNNER_ARCH"]]
    require(platform.system() == "Linux" and platform.machine() == machine, "wrong platform")
    info = platform.freedesktop_os_release()
    require(info["ID"] == "ubuntu" and info["VERSION_ID"] == "26.04", "wrong Ubuntu image")
    limit = Path("/sys/fs/cgroup")
    cpu = Path("/proc/cpuinfo").read_text().splitlines()
    # ARM Linux commonly reports implementer, part and revision instead of model name.
    model = next((row.split(":", 1)[1].strip() for row in cpu if row.startswith("model name")), None)
    if not model:
        model = "; ".join(sorted({row.strip() for row in cpu if row.startswith(
            ("CPU implementer", "CPU part", "CPU variant", "CPU revision", "Hardware"))}))
    require(model, "missing CPU identification")
    save(out / "runner.json", dict(os=info["PRETTY_NAME"], kernel=platform.release(),
        machine=platform.machine(), image=os.environ["ImageVersion"], cpu=model,
        cpus=os.cpu_count(), affinity=sorted(os.sched_getaffinity(0)),
        memory=Path("/proc/meminfo").read_text().splitlines()[0],
        cgroup={f: (limit / f).read_text().strip() if (limit / f).is_file() else None
                for f in ("cpu.max", "memory.max", "cpuset.cpus.effective")},
        python=platform.python_version(), clock=time.get_clock_info("monotonic").implementation))


def blas(out):
    # Independent query of the library R reported. No worker is started by the harness.
    path = (out / "blas-path.txt").read_text().strip()
    require(path.startswith("/usr/") and "openblas" in path.lower(), "review BLAS vendor or path")
    lib = ctypes.CDLL(path)
    count = lib.openblas_get_num_threads()
    save(out / "openblas.json", dict(path=path, reported_threads=count))
    require(count == 1, "unexpected OpenBLAS configuration")


def watcher(log, out, stage):
    """Sample at most 64 KiB per poll. Follow the same inode after .fail rename."""
    pos, tail, identity = 0, b"", None
    token = b"Mapping() -> RawCounts = "
    obs = out / (stage + "-observations.csv")
    obs.write_text("first_observed_utc,stage_seconds,filename,byte_offset\n", encoding="utf-8")

    def poll(start):
        nonlocal pos, tail, identity
        for path in (log, log.with_suffix(log.suffix + ".fail")):
            try:
                with path.open("rb") as f:
                    st = os.fstat(f.fileno())
                    if identity != (st.st_dev, st.st_ino) or st.st_size < pos:
                        pos, tail, identity = 0, b"", (st.st_dev, st.st_ino)
                    f.seek(pos)
                    data = tail + f.read(65536)
                    base, pos = pos - len(tail), f.tell()
            except FileNotFoundError:
                continue
            stamp, delta = utc(), time.monotonic() - start
            tail = data[-(len(token)-1):]
            i = data.find(token)
            if i >= 0:
                with obs.open("a", encoding="utf-8", newline="") as stream:
                    while i >= 0:
                        csv.writer(stream).writerow([stamp, round(delta, 6), path.name, base + i])
                        i = data.find(token, i + len(token))
            return
    return poll


def stage(name, argv, cwd, out, env, watch=None):
    """Append start and exit records. Observers have no background process or thread."""
    log = out / (name + ".log")
    poll = watcher(watch, out, name) if watch else None
    meta = dict(stage=name, started_utc=utc(), status="started")
    path = out / (name + ".time.json")
    save(path, meta)
    with log.open("wb") as stream:
        cpu = os.times()
        start = time.monotonic()
        with sp.Popen(argv, cwd=cwd, env=env, stdout=stream, stderr=sp.STDOUT) as proc:
            try:
                while True:
                    try:
                        rc = proc.wait(timeout=1 if poll else None)
                        break
                    except sp.TimeoutExpired:
                        poll(start)
            except BaseException:
                proc.kill()
                raise
            wall = time.monotonic() - start
            after = os.times()
    meta.update(status="exited", ended_utc=utc(), exit_code=rc, wall=wall,
                user=after.children_user-cpu.children_user, system=after.children_system-cpu.children_system)
    save(path, meta)
    if poll:
        poll(start)
    print(f"{name} exited {rc} after {wall:.3f} s", flush=True)
    if rc:
        raise sp.CalledProcessError(rc, argv)
    return wall


def replay_times(out, wall):
    with (out / "replay-phases.csv").open(newline="", encoding="utf-8") as f:
        row, = csv.DictReader(f)
    phases = {key: float(row[key]) for key in ("loading", "call", "conversion")}
    require(all(math.isfinite(x) and x >= 0 for x in phases.values()) and phases["call"] > 0,
            "invalid replay phases")
    other = wall - sum(phases.values())
    require(other >= -0.03, "phase clocks exceed replay elapsed")
    save(out / "replay-accounting.json", dict(process=wall, other=other, **phases))


def ordinary(root, out, work, candidate):
    base = root / ("candidate" if candidate else "subject")
    driver = root / "controller/.github/issue284"
    gate = base / ".github/scripts/package-validation-ci.R"
    tar = work / TARBALL
    check = work / (PKG + ".Rcheck")
    tests = work / "replay" / PKG / "tests"
    archived = out / "check"
    archived.mkdir()
    env = dict(os.environ, OUT=str(out))
    # Rscript can source an inherited R_TESTS even with --vanilla.
    # R CMD check supplies its own startup file to its own test child.
    env.pop("R_TESTS", None)
    verify(root, out.parent)
    host(out)
    stage("environment", ["Rscript", "--vanilla", driver / "environment.R"], work, out, env)
    blas(out)
    stage("build", ["R", "CMD", "build", "--no-manual", base], work, out, env)
    require(list(work.glob("*.tar.gz")) == [tar], "unexpected tarball inventory")
    initial = digest(tar)
    (out / "tarball.sha256").write_text(f"{initial}  {TARBALL}\n", encoding="ascii")
    expected, desc, hashes = unpack(tar, base, tests, out, candidate)
    verify(root, out.parent)
    require(digest(tar) == initial and not check.exists(), "build changed or reused check path")
    try:
        stage("check", ["R", "CMD", "check", "--no-manual", "--timings", tar],
              work, out, env, check / "tests/testthat.Rout")
    finally:
        for name in ("00install.out", "00check.log", "tests/testthat.Rout", "tests/testthat.Rout.fail",
                     PKG + "-Ex.timings"):
            if (check / name).is_file():
                shutil.copyfile(check / name, archived / Path(name).name)
    # Preserve the subject's own check assessment. Warnings fail before replay.
    stage("gate", ["Rscript", "--vanilla", gate, "rcmdcheck", check, archived],
          work, out, dict(env, RCMDCHECK_RUN_OUTCOME="success"))
    check_gate(check, archived, candidate)
    save(archived / "files.json", dict(example_timings=(archived / (PKG + "-Ex.timings")).is_file(),
                                       transcript_sha256=digest(archived / "testthat.Rout")))
    installed = installation(check, desc, hashes, expected)
    save(out / "installation.json", dict(description=desc, files=installed))
    verify(root, out.parent)
    require(digest(tar) == initial and files(tests) == expected, "pre-replay digest or input drift")
    return check, tar, initial, tests, expected, installed, env


def coverage(root, out, state, replay_once):
    check, tar, initial, tests, expected, installed, env = state
    driver = root / "controller/.github/issue284"
    gate = root / "candidate/.github/scripts/package-validation-ci.R"
    source = check / "00_pkg_src" / PKG
    require(files(source / "tests") == expected and
            files(source / "longtests") == files(root / "candidate/longtests"),
            "checked source for Long Tests changed")
    # Keep both ordinary checks ahead of all supplemental work, even in BA.
    stage("longtests", ["Rscript", "--vanilla", gate, "longtests", check, out],
          check.parent, out, env)
    result = json.loads((out / "longtests-result.json").read_text())
    require(result["completed"] is True and result["passed"] == 1248 and result["elapsed"] > 0,
            "Long Tests outcome drift")
    require(digest(tar) == initial and files(tests) == expected and
            files(check / PKG) == installed, "post-Long Tests drift")
    if not replay_once:
        return
    env["CHECK_LIB"] = str(check)
    env["R_LIBS"] = os.pathsep.join(filter(None, (str(check), env.get("R_LIBS"))))
    replay = stage("replay", ["Rscript", "--vanilla", driver / "timing.R", driver, "candidate"],
                   tests, out, env, out / "replay.log")
    replay_times(out, replay)
    require(digest(tar) == initial and files(tests) == expected and
            files(check / PKG) == installed, "post-replay identity drift")
    verify(root, out.parent)
    for name in ("blocks.csv", "ranked-blocks.csv", "ranked-files.csv", "summary.csv",
                 "warnings.csv", "active-packages.csv", "session-after.txt"):
        require((out / name).stat().st_size > 0, "missing or empty replay evidence " + name)


    # Derived from the original replay in discovery order. Only the paired
    # AUTO block (-1248) and two real plot blocks (+12 and +8) change.
    keys = ("file", "test", "passed", "failed", "error", "skipped", "warning")
    with (out / "blocks.csv").open(newline="", encoding="utf-8") as f:
        rows = [[r[k] for k in keys] for r in csv.DictReader(f)]
    require(sha(json.dumps(rows).encode()) == DAILY_BLOCKS, "per-block coverage drift")
    with (out / "warnings.csv").open(newline="", encoding="utf-8") as f:
        warnings = list(csv.DictReader(f))
    require(len(warnings) == 16 and all(w["text"] == BTPE for w in warnings),
            "replay warning text drift")


def measure(root, out, work):
    verify(root, out)
    order = json.loads((out / "inputs.json").read_text())["order"]
    states = {}
    for side in order:
        (out / side).mkdir()
        (work / side).mkdir()
        states[side] = ordinary(root, out / side, work / side, side == "B")
    for name in ("runner.json", "dependencies.csv", "settings.csv", "openblas.json"):
        require(digest(out / "A" / name) == digest(out / "B" / name), "environment drift " + name)
    for check, tar, initial, tests, expected, installed, _ in states.values():
        require(digest(tar) == initial and files(tests) == expected and
                files(check / PKG) == installed, "within-pair identity drift")
    coverage(root, out / "B", states["B"],
             os.environ["CPU"] == "x64" and os.environ["PAIR"] == "1")
    verify(root, out)


def main(mode):
    root, out = Path(os.environ["GITHUB_WORKSPACE"]), Path(os.environ["OUT"])
    if mode in ("prepare", "verify"):
        verify(root, out, prepare=mode == "prepare")
        return 0
    require(mode == "measure", "unknown mode")
    work = Path(tempfile.mkdtemp(prefix="issue284-", dir=os.environ["RUNNER_TEMP"]))
    result = out / "result.json"
    save(result, dict(status="incomplete", eligible=False))
    try:
        measure(root, out, work)
    except sp.CalledProcessError as e:
        save(result, dict(status="command failed", exit_code=e.returncode, eligible=False))
        return e.returncode if e.returncode > 0 else 128 - e.returncode
    except Exception as e:
        save(result, dict(status="validation failed", reason=str(e), eligible=False))
        raise
    save(result, dict(status="measurement complete", eligible=None, review="job and comparability pending"))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
