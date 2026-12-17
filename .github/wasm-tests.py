"""Run the WASI test harnesses in parallel. Cargo runs doctests separately."""

import concurrent.futures
import json
import os
import subprocess
import sys
import time


# Priority suites in launch order (longest first) mapped to their batch counts.
# Unlisted suites run unsharded after these, tie-broken alphabetically so parallel
# compile order cannot push a medium suite onto the tail.
SUITES = {
    "crowned_bar_rounds": 4,
    "wheelhouse_eaves": 4,
    "sweeps": 4,
    "tumbling": 4,
    "springrep": 16,
    "crossed_rim_rounds": 1,
    "blends": 1,
    "offsets_past_curvature": 1,
    "grazing": 1,
    "drum_end_through_rod": 1,
    "rim_rounds": 1,
    "elliptic_offsets": 1,
    "rolling_blends": 1,
    "mirrors": 1,
}


def binaries():
    # Use only this build's test executables, never stale files in target/.
    build = subprocess.run(
        ["cargo", "test", "--release", "--locked", "--target", "wasm32-wasip1",
         "--no-run", "--message-format=json-render-diagnostics"],
        stdout=subprocess.PIPE, text=True, check=True,
    )
    for line in build.stdout.splitlines():
        item = json.loads(line)
        if item["reason"] == "compiler-artifact" and item["profile"]["test"] and item["executable"]:
            yield item["target"]["name"], item["executable"]


def shards(name, path):
    # Harnesses with count > 1 can keep a worker busy for several minutes.
    # Interleave the sorted names to spread each module across batches. Exact
    # filters keep similarly named tests distinct; libtest still handles #[ignore].
    count = SUITES.get(name, 1)
    command = ["wasmtime", path]
    if count == 1:
        yield name, command
        return

    listing = subprocess.check_output(command + ["--list", "--format", "terse"], text=True)
    lines = listing.splitlines()
    if not lines or len(lines) != len(set(lines)) or not all(line.endswith(": test") for line in lines):
        raise RuntimeError(f"Unexpected test list for {name}: {listing}")
    tests = sorted(line.removesuffix(": test") for line in lines)
    if name == "springrep":
        # Start the first two batches with the slow STEP tests. Alphabetical
        # interleaving alone can put both on one worker as other tests change.
        slow = (
            "step::tests::a_face_round_more_than_a_turn_of_its_surface_is_written_as_two_within_one_each",
            "step::tests::edges_along_a_curve_that_crosses_itself_are_written_over_their_own_ranges",
        )
        tests.sort(key=lambda test: test not in slow)
    count = min(count, len(tests))
    for i in range(count):
        yield f"{name} {i + 1}/{count}", command + ["--exact", *tests[i::count]]


def run(command):
    start = time.monotonic()
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return result, time.monotonic() - start


def main():
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    workers = min(4, cpus or 1)
    # Start the longest suites first, then let each free worker take the next job.
    priority = {name: i for i, name in enumerate(SUITES)}
    jobs = sorted(
        binaries(),
        key=lambda job: (priority.get(job[0], len(priority)), job[0]),
    )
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
