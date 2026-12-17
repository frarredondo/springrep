"""Run the WASI test harnesses in parallel. Cargo runs doctests separately."""

import argparse
import concurrent.futures
import json
import os
import subprocess
import sys
import time


def binaries(targets):
    # Use only this build's test executables, never stale files in target/.
    build = subprocess.run(
        ["cargo", "test", "--release", "--locked", "--target", "wasm32-wasip1",
         *targets, "--no-run", "--message-format=json-render-diagnostics"],
        stdout=subprocess.PIPE, text=True, check=True,
    )
    for line in build.stdout.splitlines():
        item = json.loads(line)
        if item["reason"] == "compiler-artifact" and item["profile"]["test"] and item["executable"]:
            yield item["target"]["name"], item["executable"]


def shards(name, path):
    # These two harnesses alone can keep a worker busy for several minutes.
    # Interleave the sorted names to spread each module across batches. Exact
    # filters keep similarly named tests distinct; libtest still handles #[ignore].
    count = {"springrep": 8, "crowned_bar_rounds": 4}.get(name, 1)
    command = ["wasmtime", path]
    if count == 1:
        yield name, command
        return

    listing = subprocess.check_output(command + ["--list", "--format", "terse"], text=True)
    lines = listing.splitlines()
    if not lines or len(lines) != len(set(lines)) or not all(line.endswith(": test") for line in lines):
        raise RuntimeError(f"Unexpected test list for {name}: {listing}")
    tests = sorted(line.removesuffix(": test") for line in lines)
    count = min(count, len(tests))
    for i in range(count):
        yield f"{name} {i + 1}/{count}", command + ["--exact", *tests[i::count]]


def run(command):
    start = time.monotonic()
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return result, time.monotonic() - start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--lib", dest="targets", action="store_const", const=["--lib"],
                       help="run library tests only")
    # Cargo's --tests includes the library tests too.
    group.add_argument("--tests", dest="targets", action="store_const", const=["--test", "*"],
                       help="run integration tests only")
    targets = parser.parse_args().targets or []

    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    workers = min(4, cpus or 1)
    # Start the longest suites first, then let each free worker take the next job.
    first = ["crowned_bar_rounds", "wheelhouse_eaves", "sweeps", "tumbling", "springrep"]
    jobs = sorted(binaries(targets), key=lambda job: first.index(job[0]) if job[0] in first else len(first))
    if not jobs:
        raise RuntimeError("Cargo produced no WASI tests")
    print(f"Running {len(jobs)} WASI binaries with {workers} workers", flush=True)
    batches = [batch for job in jobs for batch in shards(*job)]
    failed = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {pool.submit(run, cmd): label for label, cmd in batches}
        for future in concurrent.futures.as_completed(pending):
            label = pending[future]
            result, seconds = future.result()
            print(f"::group::{label} ({seconds:.2f}s)")
            print(result.stdout, end="")
            print("::endgroup::", flush=True)
            if result.returncode:
                failed.append(label)
    if failed:
        sys.exit("Failed WASI tests: " + ", ".join(failed))


if __name__ == "__main__":
    main()
