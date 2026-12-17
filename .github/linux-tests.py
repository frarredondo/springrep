"""Build and run one shard of the integration tests in parallel across CPU workers."""

import argparse
import concurrent.futures
import json
import os
import re
import subprocess
import sys
import time

# Heavy integration suites mapped to (total_weight, max_test_weight) in approximate
# single-thread seconds. Total weight balances shards; max test weight launches the
# longest work first inside a shard. Unlisted suites default to (1, 1).
SUITES = {
    "crowned_bar_rounds": (239, 68),
    "tumbling": (67, 21),
    "wheelhouse_eaves": (60, 29),
    "sweeps": (52, 51),
    "crossed_rim_rounds": (35, 15),
    "blends": (29, 4),
    "offsets_past_curvature": (26, 5),
    "grazing": (21, 14),
    "rim_rounds": (17, 6),
    "elliptic_offsets": (13, 6),
    "drum_end_through_rod": (13, 13),
    "rolling_blends": (12, 3),
    "wheelhouse_roof": (10, 10),
    "mirrors": (10, 10),
}

# Cap batches per sharded binary so heavy suites split across workers without
# spawning a separate subprocess for every fast test in a large file like blends.
MAX_BATCHES_PER_BINARY = 8


def parse_shard(spec):
    match = re.fullmatch(r"(\d+)/(\d+)", spec)
    if not match:
        raise argparse.ArgumentTypeError(f"Expected SHARD/TOTAL (e.g. 1/2), got {spec!r}")
    index, total = int(match[1]), int(match[2])
    if index < 1 or index > total:
        raise argparse.ArgumentTypeError(f"Shard {index}/{total} out of range")
    return index, total


def integration_targets():
    meta = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--no-deps", "--locked", "--format-version", "1"],
        text=True,
    ))
    targets = sorted(
        target["name"]
        for pkg in meta["packages"]
        for target in pkg["targets"]
        if "test" in target["kind"] and target.get("test", True)
    )
    if not targets:
        raise RuntimeError("Cargo metadata reported no integration test targets")
    return targets


def partition(targets, index, total):
    buckets = [[] for _ in range(total)]
    loads = [0] * total
    for name in sorted(targets, key=lambda n: (-SUITES.get(n, (1, 1))[0], n)):
        slot = min(range(total), key=lambda i: (loads[i], len(buckets[i]), i))
        buckets[slot].append(name)
        loads[slot] += SUITES.get(name, (1, 1))[0]
    selected = buckets[index - 1]
    if not selected:
        raise RuntimeError(f"Shard {index}/{total} has no integration test targets")
    return sorted(
        selected,
        key=lambda n: (-SUITES.get(n, (1, 1))[1], -SUITES.get(n, (1, 1))[0], n),
    )


def build_binaries(selected):
    # Use only this build's test executables, never stale files in target/.
    flags = [arg for name in selected for arg in ("--test", name)]
    build = subprocess.run(
        ["cargo", "test", "--release", "--locked", *flags,
         "--no-run", "--message-format=json-render-diagnostics"],
        stdout=subprocess.PIPE, text=True, check=True,
    )
    built = {}
    for line in build.stdout.splitlines():
        item = json.loads(line)
        if item["reason"] == "compiler-artifact" and item["profile"]["test"] and item["executable"]:
            built[item["target"]["name"]] = item["executable"]
    if set(built) != set(selected):
        missing = sorted(set(selected) - set(built))
        extra = sorted(set(built) - set(selected))
        raise RuntimeError(f"Unexpected Cargo test targets: missing={missing}, extra={extra}")
    return [(name, built[name]) for name in selected]


def batches_for(name, path):
    if name not in SUITES:
        yield name, [path, "--test-threads=1"]
        return

    listing = subprocess.check_output([path, "--list", "--format", "terse"], text=True)
    lines = listing.splitlines()
    if not lines or len(lines) != len(set(lines)) or not all(line.endswith(": test") for line in lines):
        raise RuntimeError(f"Unexpected test list for {name}: {listing}")
    tests = sorted(line.removesuffix(": test") for line in lines)
    count = min(MAX_BATCHES_PER_BINARY, len(tests))
    if count == 1:
        yield name, [path, "--test-threads=1"]
        return
    for i in range(count):
        yield f"{name} {i + 1}/{count}", [path, "--test-threads=1", "--exact", *tests[i::count]]


def worker_count():
    override = os.environ.get("RUST_TEST_THREADS")
    if override:
        return max(1, int(override))
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    return max(1, cpus or 1)


def run(command):
    start = time.monotonic()
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return result, time.monotonic() - start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shard", nargs="?", default="1/1", type=parse_shard,
                        help="shard selector SHARD/TOTAL (default: 1/1)")
    index, total = parser.parse_args().shard

    selected = partition(integration_targets(), index, total)
    jobs = build_binaries(selected)
    workers = worker_count()
    batches = [batch for name, path in jobs for batch in batches_for(name, path)]
    print(f"Running shard {index}/{total}: {len(jobs)} binaries in {len(batches)} batches with {workers} workers",
          flush=True)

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
        sys.exit("Failed integration tests: " + ", ".join(failed))


if __name__ == "__main__":
    main()
