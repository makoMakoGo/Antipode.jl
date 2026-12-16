"""Compare Antipode.jl to the archived C++ and HC.jl runs, with no baseline reruns."""
import argparse
import csv
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "benchmark"
sys.dont_write_bytecode = True


def fingerprint():
    from experiments.runner import source_hash
    return source_hash(ROOT)


def run_one(section, form, source, tmp):
    from experiments import inputs, runner
    target = inputs.encode(form)
    warm = inputs.encode(inputs.quartic_D())
    cmd = ["julia", "--startup-file=no", "--history-file=no", "--threads=1",
           f"--project={ROOT}", str(HERE / "solve.jl")]
    with TemporaryDirectory(dir=tmp) as d:
        workspace = Path(d)
        (workspace / "warm.json").write_bytes(warm)
        (workspace / "target.json").write_bytes(target)
        record = dict(section=section, name=form["name"], n=form["n"], m=form["m"],
                      solver="Antipode.jl", source_sha256=source, threads=1,
                      input_sha256=runner.digest(target), timeout=runner.TIMEOUT,
                      warmup="D", warmup_sha256=runner.digest(warm), vectors=[],
                      eigenvalues=[], started=datetime.now(timezone.utc).isoformat())
        record.update(runner.timed_process(cmd, workspace))
        record["finished"] = datetime.now(timezone.utc).isoformat()
    return record


def check(form, run, refs):
    from experiments.compare import compare
    from experiments.inputs import encode
    from experiments.verify import verify
    native = run.get("native", {})
    ok = run["status"] == "OK"
    row = dict(name=form["name"], group=form["group"], m=form["m"], n=form["n"],
               input_sha256=run["input_sha256"], status=native.get("Status", run["status"]),
               seconds=run.get("seconds"), boxes=native.get("Nodes"), k=None, records=None,
               verified=None, error=run.get("error", ""))
    if ok:
        proof = verify(encode(form), run)
        row.update(k=proof["unique"], records=proof["records"], verified=proof["verified"])
    for label, key in [("cpp", "antipode"), ("hc", "hc")]:
        ref = refs[key]
        row[label + "_status"] = ref["status"]
        row[label + "_seconds"] = ref.get("seconds")
        row[label + "_agree"] = None
        if ok and ref["status"] == "OK":
            row[label + "_agree"] = compare(run["vectors"], ref["vectors"], form["n"])["agree"]
    return row


def package(dest, payloads):
    with ZipFile(dest, "w", compression=ZIP_DEFLATED, compresslevel=6) as z:
        for key, data in payloads.items():
            z.writestr(key, data)
        z.writestr("SHA256SUMS", "".join(f"{sha256(v).hexdigest()}  {k}\n" for k,v in payloads.items()))
    with ZipFile(dest) as z:
        if any(data != z.read(name) for name, data in payloads.items()):
            raise ValueError("archive readback failed")
    dest.with_suffix(".sha256").write_text(sha256(dest.read_bytes()).hexdigest()+"  "+dest.name+"\n",
                                           encoding="ascii", newline="\n")


def section(key, methods, output, source, check_only):
    from experiments import inputs, runner
    from experiments.compare import records
    tmp = ROOT / "build/tmp"
    work = tmp / (source[:12] + "-" + key)
    if not check_only:
        work.mkdir(parents=True, exist_ok=True)
    archive = output / (key + ".zip")
    old = {}
    if archive.exists():
        if sha256(archive.read_bytes()).hexdigest() != archive.with_suffix(".sha256").read_text().split()[0]:
            raise ValueError(f"checksum mismatch in {archive}")
        with ZipFile(archive) as z:
            old = {k: z.read(k) for k in z.namelist() if k.startswith("julia/")}
    payloads, rows = {}, []
    for form, refs in records(key, None, methods):
        name = form["name"]
        filename = name + ".json"
        path = work / filename
        member = "julia/" + filename
        if member in old:
            data = old[member]
        elif check_only:
            raise FileNotFoundError(member)
        else:
            if not path.exists():
                if source != fingerprint():
                    raise ValueError("the Julia solver changed during the run")
                answer = run_one(key, form, source, tmp)
                runner.write_json(path, answer)
            data = path.read_bytes()
        run = json.loads(data)
        if (run["source_sha256"], run["input_sha256"], run["section"], run["name"]) != (
                source, refs["antipode"]["input_sha256"], key, name):
            raise ValueError(f"wrong input or solver for {name}")
        row = check(form, run, refs)
        rows.append(row)
        payloads["inputs/" + filename] = inputs.encode(form)
        payloads[member] = data
        print(key, name, row["status"], row["k"], row["seconds"], row["cpp_agree"],
              row["hc_agree"], row["error"][:120], flush=True)
    if check_only:
        return
    if not old:
        package(archive, payloads)
    with (output / (key + ".csv")).open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path, help="Checkout containing the Section 5 archives and checker")
    p.add_argument("--out", type=Path, default=ROOT / "build/results")
    p.add_argument("--sections", nargs="+", default=["sec51", "sec52", "sec53"])
    p.add_argument("--check-only", action="store_true", help="Audit existing .zip files, never solve")
    args = p.parse_args()
    ref = args.reference.resolve()
    sys.path.insert(0, str(ref))
    from experiments.run import SECTIONS
    if not args.check_only:
        args.out.mkdir(parents=True, exist_ok=True)
    source = fingerprint()
    # A read-only audit can verify an earlier release against its own
    # recorded fingerprint. New solves always require the current source.
    metadata = args.out / "run.json"
    if args.check_only and metadata.is_file():
        source = json.loads(metadata.read_bytes())["julia_source_sha256"]
    for key in args.sections:
        section(key, SECTIONS[key][1], args.out, source, args.check_only)


if __name__ == "__main__":
    main()
