#!/usr/bin/env python3
"""Optional, one-job strict-fenv replay; never edits or runs the queue supervisor."""
from pathlib import Path
import argparse
import hashlib
import json
import platform
import re
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
CATALOG = ROOT.parent / "midhigh/large16"
FLAGS = ["-std=c++20", "-O3", "-ffp-contract=off", "-fno-fast-math",
         "-frounding-math", "-ftrapping-math"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(command):
    start = time.monotonic()
    result = subprocess.run(command, capture_output=True, text=True)
    return {"command": command, "exit": result.returncode,
            "seconds": time.monotonic() - start,
            "stdout": result.stdout, "stderr": result.stderr}


def diagnostics(result):
    lines = [s.removeprefix("AFFINE_GUARD ") for s in result["stderr"].splitlines()
             if s.startswith("AFFINE_GUARD ")]
    return json.loads(lines[-1]) if lines else None


def compile_source(source, executable, extra=()):
    result = run(["c++", *FLAGS, *extra, str(source), "-o", str(executable)])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--self-test", action="store_true")
    choice.add_argument("--job", help="Exact id from remaining-large-manifest.json")
    parser.add_argument("--force", action="store_true", help="Explicitly repeat an existing guard run")
    args = parser.parse_args()
    slug = "self-test" if args.self_test else re.sub(r"[^A-Za-z0-9_.-]+", "_", args.job)
    out = ROOT / "runs" / slug
    out.mkdir(parents=True, exist_ok=True)
    report = out / "result.json"
    if report.exists() and not args.force:
        saved = json.loads(report.read_text())
        print(f"Existing guard result: {report} (pass={saved['pass']}); use --force to repeat.")
        return 0 if saved["pass"] else 1
    metadata = {"platform": platform.platform(), "machine": platform.machine(),
                "compiler": run(["c++", "--version"]),
                "header_sha256": sha(ROOT / "environment.hpp"), "flags": FLAGS}
    executable = out / "guarded"
    if args.self_test:
        compilation = compile_source(ROOT / "probe.cpp", executable)
        metadata["compile"] = compilation
        checks = []
        if compilation["exit"] == 0:
            for mode, field in [("", None), ("overflow", "overflow"),
                                ("invalid", "invalid"), ("zero", "division_by_zero"),
                                ("rounding", "environment_ok")]:
                trial = run([str(executable), *([mode] if mode else [])])
                diag = diagnostics(trial)
                expected = 0 if field is None else 86
                trial["pass"] = trial["exit"] == expected and diag is not None and (
                    diag["environment_ok"] if field is None else
                    (not diag[field] if field == "environment_ok" else diag[field]))
                checks.append(trial)
        # This compilation must fail at the explicit macro guard.
        rejected = run(["c++", *FLAGS, "-ffast-math", str(ROOT / "probe.cpp"),
                        "-o", str(out / "must-not-build")])
        metadata.update(checks=checks, fast_math_compile=rejected)
        metadata["pass"] = (len(checks) == 5 and all(c["pass"] for c in checks)
                            and rejected["exit"] != 0
                            and "affine guard forbids" in rejected["stderr"])
    else:
        manifest = CATALOG / "remaining-large-manifest.json"
        matches = [j for j in json.loads(manifest.read_text()) if j["id"] == args.job]
        if len(matches) != 1:
            parser.error(f"Expected one catalog match, found {len(matches)}")
        job = matches[0]
        source = CATALOG / (job["program"] + ".cpp")
        if "struct A{" not in source.read_text():
            parser.error("This harness accepts the affine A sources only, not Q32 programs")
        # No textual change to the original source. The sole macro renames main.
        wrapper = out / "wrapper.cpp"
        wrapper.write_text(
            '#include "' + str(ROOT / 'environment.hpp') + '"\n'
            'static affine_guard::startup check_before_certificate_globals;\n'
            '#define main affine_certificate_main\n'
            '#include "' + str(source) + '"\n'
            '#undef main\n'
            'int main(int argc, char** argv) {\n'
            '  int status = affine_certificate_main(argc, argv);\n'
            '  return affine_guard::finish(status);\n}\n')
        metadata.update(job=job, source=str(source), source_sha256=sha(source),
                        manifest_sha256=sha(manifest), wrapper_sha256=sha(wrapper))
        compilation = compile_source(wrapper, executable, ["-I" + str(CATALOG / "shim")])
        metadata["compile"] = compilation
        metadata["pass"] = False
        if compilation["exit"] == 0:
            result = run([str(executable), *job["args"]])
            diag = diagnostics(result)
            metadata.update(replay=result, diagnostics=diag)
            originals = [json.loads(s) for s in (CATALOG / "remaining.replay.jsonl").read_text().splitlines()]
            baseline = [j for j in originals if j["id"] == job["id"]]
            if len(baseline) != 1 or baseline[0]["args"] != job["args"]:
                raise RuntimeError("Missing/ambiguous or argument-mismatched completed baseline")
            # Only the final CPU-time field differs; every other emitted field is compared.
            fields = lambda text: [line.split()[:-1] for line in text.splitlines() if line.strip()]
            match = fields(result["stdout"]) == fields(baseline[0]["stdout"])
            metadata["baseline_non_time_match"] = match
            metadata["pass"] = (result["exit"] == 0 and diag is not None and
                                diag.get("environment_ok") and diag.get("certificate_exit") == 0
                                and not any(diag.get(k) for k in ("invalid", "division_by_zero", "overflow"))
                                and match)
    report.write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"{'PASS' if metadata['pass'] else 'FAIL'}: {report}")
    return 0 if metadata["pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
