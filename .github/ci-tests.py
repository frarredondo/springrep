"""Build and run one shard of library or integration tests across parallel workers.

The SUITES and LIB_TESTS weight tables guide LPT shard balancing and launch the slowest work
first inside each shard. Weights are approximate release-mode single-thread seconds measured on
an M1 Max after the geometry/measure/step optimizations; unlisted tests fall back to defaults.
To refresh them, run the release test binaries with --test-threads=1 (or inspect the
`::group::... (Xs)` timings logged by this script) and update the entries below. Any table key
that no longer matches a discovered target or test emits a GitHub Actions `::warning::`.
"""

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
    "crowned_bar_rounds": (74, 38),
    "tumbling": (68, 20),
    "wheelhouse_eaves": (55, 28),
    "sweeps": (51, 50),
    "crossed_rim_rounds": (32, 14),
    "blends": (28, 4),
    "offsets_past_curvature": (26, 5),
    "grazing": (21, 14),
    "rim_rounds": (16, 6),
    "elliptic_offsets": (14, 6),
    "drum_end_through_rod": (13, 13),
    "rounds_up_a_boss_foot": (13, 6),
    "rolling_blends": (12, 3),
    "wheelhouse_roof": (11, 10),
    "mirrors": (9, 9),
}

# Slowest unit tests in src/lib.rs in approximate single-thread seconds so library
# shards balance evenly and launch their longest tests first without collisions.
LIB_TESTS = {
    "step::tests::a_face_round_more_than_a_turn_of_its_surface_is_written_as_two_within_one_each": 30.0,
    "blend::prism::tests::a_top_loop_whose_corners_are_tighter_than_the_ball_is_rounded_outright_as_the_general_fillet_rounds_it": 16.0,
    "sweep::solid::moving::tests::no_moving_candidate_face_holds_a_fold_inside_it": 14.0,
    "sweep::solid::tests::a_leaning_v_wheel_turned_a_whole_turn_cuts_a_rod_as_its_near_part_does": 14.0,
    "sweep::solid::trim::tests::trimmed_thin_near_orthogonal_tumbling_torus": 14.0,
    "sweep::solid::trim::tests::a_trimmed_sweep_is_the_one_the_plain_searches_trim": 14.0,
    "sweep::solid::trim::tests::trimmed_thick_near_orthogonal_tumbling_torus": 13.0,
    "edit::offset_convex::tests::an_elliptic_cylinder_s_pipe_rounds_are_named_by_its_rims": 12.0,
    "sweep::solid::trim::tests::a_ball_screwed_round_a_helix_tighter_than_itself_is_trimmed_where_it_folds": 11.0,
    "sweep::solid::tests::a_tumbling_cube_is_bounded_where_the_cube_never_holds_a_point": 11.0,
    "sheet::tests::a_rounded_thicken_follows_bowed_loft_walls": 11.0,
    "ctx::tests::an_operation_canceled_part_way_then_run_again_gives_what_it_gives_alone": 11.0,
    "step::tests::a_solid_cut_for_writing_then_renamed_writes_its_new_names": 10.0,
    "sweep::solid::trim::tests::trimmed_tumbling_cube": 10.0,
    "sweep::solid::tests::a_ring_whose_fold_bends_near_where_the_motion_starts_is_bounded_where_it_never_holds_a_point": 10.0,
    "ctx::tests::an_offset_canceled_at_any_poll_is_canceled_or_the_plain_offset": 9.0,
    "sweep::solid::tests::a_sweep_built_on_orbits_is_the_one_built_on_traces": 9.0,
    "sweep::solid::tests::a_tumbled_cone_is_bounded_where_it_never_holds_a_point": 9.0,
    "sweep::solid::tests::a_tumbled_cone_drawn_along_its_seam_is_bounded_where_it_never_holds_a_point": 8.0,
    "blend::rolling::tests::a_round_whose_edge_curls_past_its_end_runs_on_straight_as_before": 8.0,
    "blend::rolled_mixed::tests::a_leaning_rod_s_foot_round_crosses_from_a_plane_wall_onto_a_cylindrical_deck": 8.0,
    "step::twin_tests::a_read_canceled_at_any_poll_is_canceled_or_the_plain_read": 8.0,
    "sweep::solid::tests::a_cylinder_tumbled_from_along_its_seam_is_bounded_where_it_never_holds_a_point": 7.0,
    "sweep::solid::tests::a_ring_whose_folds_cross_its_seam_round_the_tube_is_bounded_where_it_never_holds_a_point": 7.0,
    "sweep::solid::tests::a_tumbling_torus_keeps_its_pcurves_on_its_sheets": 7.0,
    "step::tests::edges_along_a_curve_that_crosses_itself_are_written_over_their_own_ranges": 4.0,
}
DEFAULT_LIB_WEIGHT = 0.08

# Cap batches per sharded integration binary so heavy suites split across workers without
# spawning a separate subprocess for every fast test in a large file like blends.
MAX_BATCHES_PER_BINARY = 8

# Keep every subprocess command line well below Windows' 32,767-character CreateProcessW limit.
MAX_CMD_CHARS = 8000


def parse_shard(spec):
    match = re.fullmatch(r"(\d+)/(\d+)", spec)
    if not match:
        raise argparse.ArgumentTypeError(f"Expected SHARD/TOTAL (e.g. 1/2), got {spec!r}")
    index, total = int(match[1]), int(match[2])
    if index < 1 or index > total:
        raise argparse.ArgumentTypeError(f"Shard {index}/{total} out of range")
    return index, total


def warn_stale_weights(known, discovered, table_name):
    present = set(discovered)
    for name in sorted(k for k in known if k not in present):
        print(
            f"::warning file=.github/ci-tests.py::{table_name} entry {name!r} "
            "no longer matches any discovered test",
            flush=True,
        )


def integration_targets():
    meta = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--no-deps", "--locked", "--format-version", "1"],
        text=True, encoding="utf-8", errors="replace",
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


def partition_targets(targets, index, total):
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


def partition_lib_tests(tests, index, total):
    buckets = [[] for _ in range(total)]
    loads = [0.0] * total
    for name in sorted(tests, key=lambda t: (-LIB_TESTS.get(t, DEFAULT_LIB_WEIGHT), t)):
        slot = min(range(total), key=lambda i: (loads[i], len(buckets[i]), i))
        buckets[slot].append(name)
        loads[slot] += LIB_TESTS.get(name, DEFAULT_LIB_WEIGHT)
    selected = buckets[index - 1]
    if not selected:
        raise RuntimeError(f"Shard {index}/{total} has no library tests")
    return selected


def build_binaries(flags, target):
    # Use only this build's test executables, never stale files in target/.
    cmd = ["cargo", "test", "--release", "--locked"]
    if target:
        cmd.extend(["--target", target])
    cmd.extend(flags)
    cmd.extend(["--no-run", "--message-format=json-render-diagnostics"])
    build = subprocess.run(
        cmd, stdout=subprocess.PIPE, text=True, encoding="utf-8", errors="replace", check=True,
    )
    built = {}
    for line in build.stdout.splitlines():
        item = json.loads(line)
        if item["reason"] == "compiler-artifact" and item["profile"]["test"] and item["executable"]:
            built[item["target"]["name"]] = item["executable"]
    return built


def base_command(path, runner, target):
    cmd = [runner, path] if runner else [path]
    if not (target and target.startswith("wasm32")):
        cmd.append("--test-threads=1")
    return cmd


def list_tests(name, path, runner):
    cmd = ([runner, path] if runner else [path]) + ["--list", "--format", "terse"]
    listing = subprocess.check_output(cmd, text=True, encoding="utf-8", errors="replace")
    lines = listing.splitlines()
    if not lines or len(lines) != len(set(lines)) or not all(line.endswith(": test") for line in lines):
        raise RuntimeError(f"Unexpected test list for {name}: {listing}")
    return sorted(line.removesuffix(": test") for line in lines)


def chunk_by_cmdline(prefix, tests):
    base_len = sum(len(arg) + 3 for arg in prefix) + len("--exact") + 3
    chunks = []
    current = []
    size = base_len
    for test in tests:
        step = len(test) + 3
        if current and size + step > MAX_CMD_CHARS:
            chunks.append(current)
            current = [test]
            size = base_len + step
        else:
            current.append(test)
            size += step
    if current:
        chunks.append(current)
    return chunks


def lib_batches(name, path, index, total, workers, runner, target):
    all_tests = list_tests(name, path, runner)
    warn_stale_weights(LIB_TESTS, all_tests, "LIB_TESTS")
    selected = partition_lib_tests(all_tests, index, total)
    prefix = base_command(path, runner, target)
    heavy = sorted(
        (t for t in selected if t in LIB_TESTS),
        key=lambda t: (-LIB_TESTS[t], t),
    )
    rest = sorted(t for t in selected if t not in LIB_TESTS)
    groups = [[t] for t in heavy]
    if rest:
        # Spread modules evenly across workers, then split any group that would exceed MAX_CMD_CHARS.
        spread = min(len(rest), max(workers * 3, 12))
        for i in range(spread):
            groups.extend(chunk_by_cmdline(prefix, rest[i::spread]))
    count = len(groups)
    return [
        (f"{name} {i + 1}/{count}", [*prefix, "--exact", *group])
        for i, group in enumerate(groups)
    ]


def integration_batches(name, path, runner, target):
    prefix = base_command(path, runner, target)
    if name not in SUITES:
        return [(name, prefix)]

    tests = list_tests(name, path, runner)
    count = min(MAX_BATCHES_PER_BINARY, len(tests))
    if count == 1:
        return [(name, prefix)]
    groups = []
    for i in range(count):
        groups.extend(chunk_by_cmdline(prefix, tests[i::count]))
    total = len(groups)
    return [
        (f"{name} {i + 1}/{total}", [*prefix, "--exact", *group])
        for i, group in enumerate(groups)
    ]


def worker_count(target):
    override = os.environ.get("RUST_TEST_THREADS")
    if override:
        return max(1, int(override))
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count()
    workers = max(1, cpus or 1)
    if target and target.startswith("wasm32"):
        return min(4, workers)
    return workers


def run(command):
    start = time.monotonic()
    result = subprocess.run(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    return result, time.monotonic() - start


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")

    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--lib", metavar="SHARD/TOTAL", type=parse_shard,
                      help="build and run one shard of library tests")
    mode.add_argument("--tests", metavar="SHARD/TOTAL", type=parse_shard,
                      help="build and run one shard of integration tests")
    parser.add_argument("--target", help="Cargo target triple (e.g. wasm32-wasip1)")
    parser.add_argument("--runner", help="executable runner prefix (e.g. wasmtime)")
    args = parser.parse_args()

    workers = worker_count(args.target)
    if args.lib:
        index, total = args.lib
        built = build_binaries(["--lib"], args.target)
        if len(built) != 1:
            raise RuntimeError(f"Expected 1 library test binary, got {sorted(built)}")
        name, path = next(iter(built.items()))
        batches = lib_batches(name, path, index, total, workers, args.runner, args.target)
        kind = "library"
        binary_count = 1
    else:
        index, total = args.tests
        targets = integration_targets()
        warn_stale_weights(SUITES, targets, "SUITES")
        selected = partition_targets(targets, index, total)
        flags = [arg for name in selected for arg in ("--test", name)]
        built = build_binaries(flags, args.target)
        if set(built) != set(selected):
            missing = sorted(set(selected) - set(built))
            extra = sorted(set(built) - set(selected))
            raise RuntimeError(f"Unexpected Cargo test targets: missing={missing}, extra={extra}")
        batches = [
            batch
            for name in selected
            for batch in integration_batches(name, built[name], args.runner, args.target)
        ]
        kind = "integration"
        binary_count = len(selected)

    print(
        f"Running {kind} shard {index}/{total}: {binary_count} binaries in "
        f"{len(batches)} batches with {workers} workers",
        flush=True,
    )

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
        sys.exit(f"Failed {kind} tests: " + ", ".join(failed))


if __name__ == "__main__":
    main()
