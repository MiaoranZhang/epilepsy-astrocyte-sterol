import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


REPOSITORY = Path(__file__).resolve().parent
WORKFLOW = json.loads((REPOSITORY / "workflow.json").read_text(encoding="utf-8"))


def paths(root, patterns):
    files = set()
    missing = []
    for pattern in patterns:
        matches = [file for file in root.glob(pattern) if file.is_file()]
        if not matches:
            missing.append(pattern)
        files.update(file.relative_to(root) for file in matches)
    return sorted(files), missing


def sha256(file):
    with file.open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def copy_inputs(source, target, files):
    for rel in files:
        destination = target / rel
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / rel, destination)


def require_missing(source, stage):
    files, missing = paths(source, stage["inputs"])
    if missing:
        raise FileNotFoundError("\n".join([stage["id"] + " requires:"] + missing))
    return files


def prepare(source, target, stages):
    inventories = [require_missing(source, stage) for stage in stages]
    files = sorted({file for inventory in inventories for file in inventory})
    target.mkdir(parents=True, exist_ok=False)
    copy_inputs(source, target, files)
    manifest = [{"path": file.as_posix(), "bytes": (target / file).stat().st_size,
                 "sha256": sha256(target / file)} for file in files]
    (target / "checksums.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Prepared {len(files)} inputs ({sum(item['bytes'] for item in manifest):,} bytes).")


def verify(source):
    manifest = json.loads((source / "checksums.json").read_text(encoding="utf-8"))
    for item in manifest:
        relative = Path(item["path"])
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError(f"Invalid input path {relative}")
        file = source / relative
        if file.stat().st_size != item["bytes"] or sha256(file) != item["sha256"]:
            raise ValueError(f"Input checksum mismatch: {relative}")
    print(f"Verified {len(manifest)} input checksums.")


def run_stage(source, destination, stage):
    inputs = require_missing(source, stage)
    output = destination / stage["id"]
    output.mkdir(parents=True, exist_ok=False)
    work = output / "work"
    work.mkdir()
    copy_inputs(source, work, inputs)
    for directory in stage["dirs"]:
        (work / directory).mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["STUDY_ROOT"] = str(work)
    env["STUDY_PROJECT"] = str(work / WORKFLOW["project"])
    if stage["id"] == "cellchat" and env.get("CELLCHAT_R_LIBS"):
        env["R_LIBS"] = env["CELLCHAT_R_LIBS"]
    project = Path(env["STUDY_PROJECT"])
    project.mkdir(exist_ok=True)
    for script in WORKFLOW.get("support", []):
        shutil.copyfile(REPOSITORY / "analysis" / script, project / script)
    for script in stage["scripts"]:
        file = REPOSITORY / "analysis" / script
        if file.suffix == ".R":
            launcher = [env.get("RSCRIPT", "Rscript"), "--vanilla"]
        else:
            launcher = [env.get("ANALYSIS_PYTHON", sys.executable)]
        log = output / (script + ".log")
        print(f"{stage['id']}  {script}", flush=True)
        with log.open("wb") as stream:
            run = subprocess.run([*launcher, str(file)], cwd=work, env=env,
                                 stdout=stream, stderr=subprocess.STDOUT)
        if run.returncode:
            raise RuntimeError(f"{script} exited with {run.returncode}. See {log}")
    generated, missing = paths(work, stage["outputs"])
    if missing:
        raise FileNotFoundError("\n".join(["Missing expected outputs:", *missing]))
    if set(generated) & set(inputs):
        raise RuntimeError("An expected output was also listed as an input.")
    (output / "generated.json").write_text(
        json.dumps([f.as_posix() for f in generated], indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser()
    subcommands = parser.add_subparsers(dest="action", required=True)
    subcommands.add_parser("list")
    for name in ("check", "prepare", "run"):
        command = subcommands.add_parser(name)
        command.add_argument("--inputs", required=True, type=Path)
        command.add_argument("--stages", nargs="+", default=["all"])
        if name != "check":
            command.add_argument("--output", required=True, type=Path)
        if name == "run":
            command.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    stages = WORKFLOW["stages"]
    if args.action == "list":
        for stage in stages:
            print(f"{stage['id']:23s} {stage['panels']}")
        return
    if args.stages != ["all"]:
        lookup = {stage["id"]: stage for stage in stages}
        unknown = set(args.stages) - lookup.keys()
        if unknown:
            parser.error("unknown stages: " + ", ".join(sorted(unknown)))
        stages = [lookup[key] for key in dict.fromkeys(args.stages)]
    source = args.inputs.resolve()
    if args.action == "check":
        failed = False
        for stage in stages:
            files, missing = paths(source, stage["inputs"])
            print(stage["id"], len(files), "files")
            for item in missing:
                print(f"  Missing: {item}")
            failed = failed or bool(missing)
        sys.exit(int(failed))
    output = args.output.resolve()
    if output == source or source in output.parents:
        parser.error("output must be outside the input directory")
    if args.action == "prepare":
        prepare(source, output, stages)
    else:
        if args.verify:
            verify(source)
        for stage in stages:
            require_missing(source, stage)
        for stage in stages:
            run_stage(source, output, stage)


if __name__ == "__main__":
    main()
