//! Work spread over the machine's threads.

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

/// How many threads the machine offers a job that takes at most `most`. For one it isn't asked: the
/// system's answer can take longer than a small job.
fn offered(most: usize) -> usize {
    if most <= 1 {
        return most;
    }
    std::thread::available_parallelism().map_or(1, |n| n.get().min(most))
}

/// Runs `work` on as many threads as the machine offers, at most `most`, and returns what each run
/// returned. `work` takes its items from a queue its runs share until none is left, so however
/// many runs there are, between them they do all of it.
///
/// One run is always the calling thread's, so nothing is spawned where there is one thread to use.
/// A thread that cannot be spawned is done without: a count of processors does not say that a
/// thread can be had, as on a WebAssembly host without threads, and the calling thread's run then
/// does the work alone. A panic in `work` is the caller's, whichever thread it struck.
pub(crate) fn spread<T: Send>(most: usize, work: impl Fn() -> T + Sync) -> Vec<T> {
    on(offered(most), work)
}

/// [`spread`] over `threads` threads, the calling thread among them, or over as many of them as
/// can be spawned.
fn on<T: Send>(threads: usize, work: impl Fn() -> T + Sync) -> Vec<T> {
    std::thread::scope(|scope| {
        // Spawning stops at the first thread refused: the next would be refused too.
        let spawned: Vec<_> = (1..threads)
            .map_while(|_| std::thread::Builder::new().spawn_scoped(scope, &work).ok())
            .collect();
        let mut out = vec![work()];
        for worker in spawned {
            match worker.join() {
                Ok(done) => out.push(done),
                Err(panic) => std::panic::resume_unwind(panic),
            }
        }
        out
    })
}

/// `lead` on the calling thread, `help` on as many more as the machine offers and can be spawned
/// beside it. `help` must end once `lead` has, however that ends. A panic in either is the caller's.
pub(crate) fn beside<T>(help: impl Fn() + Sync, lead: impl FnOnce() -> T) -> T {
    let offered = std::thread::available_parallelism().map_or(1, |n| n.get());
    std::thread::scope(|scope| {
        let spawned: Vec<_> = (1..offered)
            .map_while(|_| std::thread::Builder::new().spawn_scoped(scope, &help).ok())
            .collect();
        let out = lead();
        for helper in spawned {
            if let Err(panic) = helper.join() {
                std::panic::resume_unwind(panic);
            }
        }
        out
    })
}

/// `f(0..n)` in order, spread over the machine's threads, at most `threads` of them.
pub(crate) fn map<T: Send>(threads: usize, n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let threads = offered(threads.min(n));
    if threads <= 1 {
        return (0..n).map(f).collect();
    }
    let next = AtomicUsize::new(0);
    let runs = on(threads, || {
        let mut mine = Vec::new();
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= n {
                break mine;
            }
            mine.push((i, f(i)));
        }
    });
    let mut parts: Vec<(usize, T)> = runs.into_iter().flatten().collect();
    parts.sort_by_key(|p| p.0);
    parts.into_iter().map(|p| p.1).collect()
}

/// Runs `work(state, start..end)` across chunks of `0..total` of size `chunk` on at most `workers`
/// threads, stopping early if any chunk returns `Err` or panics. Each worker initializes its own
/// scratch state with `init()`. Returns per-worker results in arbitrary worker order.
pub(crate) fn spread_try_chunks<S, T: Send, E: Send>(
    workers: usize,
    total: usize,
    chunk: usize,
    init: impl Fn() -> S + Sync,
    work: impl Fn(&mut S, std::ops::Range<usize>) -> std::result::Result<T, E> + Sync,
) -> std::result::Result<Vec<T>, E> {
    spread_try_chunks_on(offered(workers), total, chunk, init, work)
}

/// [`spread_try_chunks`] over at most `threads` threads directly (without clamping to
/// `available_parallelism`), so tests can exercise specific worker counts deterministically.
fn spread_try_chunks_on<S, T: Send, E: Send>(
    threads: usize,
    total: usize,
    chunk: usize,
    init: impl Fn() -> S + Sync,
    work: impl Fn(&mut S, std::ops::Range<usize>) -> std::result::Result<T, E> + Sync,
) -> std::result::Result<Vec<T>, E> {
    if total == 0 {
        return Ok(Vec::new());
    }
    let step = chunk.max(1);
    let max_workers = threads.min(total.div_ceil(step));
    if max_workers <= 1 {
        let mut state = init();
        let mut out = Vec::with_capacity(total.div_ceil(step));
        let mut start = 0;
        while start < total {
            let end = (start + step).min(total);
            out.push(work(&mut state, start..end)?);
            start = end;
        }
        return Ok(out);
    }
    struct StopOnPanic<'a>(&'a AtomicBool);
    impl Drop for StopOnPanic<'_> {
        fn drop(&mut self) {
            if std::thread::panicking() {
                self.0.store(true, Ordering::Relaxed);
            }
        }
    }
    let next = AtomicUsize::new(0);
    let failed = AtomicBool::new(false);
    let runs: Vec<std::result::Result<Vec<T>, E>> = on(max_workers, || {
        let _panic_guard = StopOnPanic(&failed);
        let mut state = init();
        let mut mine = Vec::new();
        loop {
            if failed.load(Ordering::Relaxed) {
                return Ok(mine);
            }
            let start = next.fetch_add(step, Ordering::Relaxed);
            if start >= total {
                return Ok(mine);
            }
            let end = (start + step).min(total);
            match work(&mut state, start..end) {
                Ok(val) => mine.push(val),
                Err(e) => {
                    failed.store(true, Ordering::Relaxed);
                    return Err(e);
                }
            }
        }
    });
    let mut all = Vec::with_capacity(total.div_ceil(step));
    for run in runs {
        all.extend(run?);
    }
    Ok(all)
}

/// The threads one operation may still spread its work over, beyond those its runs are on: made
/// for the operation and dropped with it, and shared by work nested within it, so that a run that
/// spreads work of its own takes only the threads that are free at that moment, and none that
/// another run is on.
///
/// It starts with every thread the machine offers but the calling thread. A spawned run gives its
/// thread back as soon as it has no more work, so that work still going, as one long item late in
/// a spread, may take it. A spread's calling thread is its caller's, and is not lent while it
/// waits for the others. So no more threads work at once than the budget started with, and the
/// calling thread.
pub(crate) struct Budget {
    spare: AtomicUsize,
}

impl Budget {
    /// Every thread the machine offers but the calling thread's.
    pub(crate) fn new() -> Budget {
        let offered = std::thread::available_parallelism().map_or(1, |n| n.get());
        Budget::of(offered - 1)
    }

    fn of(spare: usize) -> Budget {
        Budget {
            spare: AtomicUsize::new(spare),
        }
    }

    /// As many as `want` of the threads free now, taken.
    fn take(&self, want: usize) -> usize {
        let mut now = self.spare.load(Ordering::Acquire);
        loop {
            let k = now.min(want);
            if k == 0 {
                return 0;
            }
            let taken = (self.spare).compare_exchange_weak(
                now,
                now - k,
                Ordering::AcqRel,
                Ordering::Acquire,
            );
            match taken {
                Ok(_) => return k,
                Err(seen) => now = seen,
            }
        }
    }

    fn give(&self, n: usize) {
        self.spare.fetch_add(n, Ordering::AcqRel);
    }

    #[cfg(test)]
    fn spare(&self) -> usize {
        self.spare.load(Ordering::Acquire)
    }
}

/// Gives a thread back to a budget when let go, by a panic too.
struct Back<'a>(&'a Budget);

impl Drop for Back<'_> {
    fn drop(&mut self) {
        self.0.give(1);
    }
}

/// `f(0..n)` in order, on the calling thread and on as many of `budget`'s threads as are free now
/// and the items can use. Each result is `f` of its own item, so they are the same whichever
/// threads took them, and how many.
pub(crate) fn map_within<T: Send>(
    budget: &Budget,
    n: usize,
    f: impl Fn(usize) -> T + Sync,
) -> Vec<T> {
    let next = AtomicUsize::new(0);
    let run = || {
        let mut mine = Vec::new();
        loop {
            let i = next.fetch_add(1, Ordering::Relaxed);
            if i >= n {
                break mine;
            }
            mine.push((i, f(i)));
        }
    };
    let run = &run;
    let lent = budget.take(n.saturating_sub(1));
    if lent == 0 {
        return (0..n).map(f).collect();
    }
    let mut parts = std::thread::scope(|scope| {
        // Spawning stops at the first thread refused: the next would be refused too, and those
        // not spawned go back.
        let spawned: Vec<_> = (0..lent)
            .map_while(|_| {
                let work = move || {
                    let _back = Back(budget);
                    run()
                };
                std::thread::Builder::new().spawn_scoped(scope, work).ok()
            })
            .collect();
        budget.give(lent - spawned.len());
        let mut out = run();
        for worker in spawned {
            match worker.join() {
                Ok(done) => out.extend(done),
                Err(panic) => std::panic::resume_unwind(panic),
            }
        }
        out
    });
    parts.sort_unstable_by_key(|p| p.0);
    parts.into_iter().map(|p| p.1).collect()
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::{AtomicUsize, Ordering};

    use super::{Budget, map, map_within, on};

    /// Work that keeps a thread busy for a while, its result `i` itself.
    fn busy(i: usize) -> usize {
        let mut x = i as u64 | 1;
        for _ in 0..20_000 {
            x = std::hint::black_box(x.wrapping_mul(6364136223846793005).wrapping_add(1));
        }
        std::hint::black_box(x);
        i
    }

    // Spreads nested within spreads give the results in order, and no more threads work at once
    // than the budget started with and the calling thread. Every thread is back once they are done.
    #[test]
    fn nested_spreads_within_one_budget_keep_order_and_the_threads_it_holds() {
        for spare in [0usize, 1, 3, 7] {
            let budget = Budget::of(spare);
            let (now, most) = (AtomicUsize::new(0), AtomicUsize::new(0));
            let got = map_within(&budget, 6, |i| {
                map_within(&budget, 40, |j| {
                    let k = now.fetch_add(1, Ordering::SeqCst) + 1;
                    most.fetch_max(k, Ordering::SeqCst);
                    let v = busy(100 * i + j);
                    now.fetch_sub(1, Ordering::SeqCst);
                    v
                })
            });
            let row = |i: usize| (0..40).map(|j| 100 * i + j).collect();
            let want: Vec<Vec<usize>> = (0..6).map(row).collect();
            assert_eq!(got, want, "with {spare} spare");
            let most = most.load(Ordering::SeqCst);
            assert!(most <= spare + 1, "{most} at once with {spare} spare");
            assert_eq!(budget.spare(), spare);
        }
    }

    // One long item late in a spread: once the other runs are done their spawned threads go back,
    // and the long item's own spread takes them.
    #[test]
    fn finished_workers_release_their_slots_for_later_rounds() {
        let budget = Budget::of(3);
        assert_eq!(budget.take(3), 3);
        let active = super::Back(&budget);
        drop([super::Back(&budget), super::Back(&budget)]);
        assert_eq!(budget.take(3), 2);
        budget.give(2);
        drop(active);
        assert_eq!(budget.spare(), 3);
    }

    /// The squares of `0..n` in order, each run of the work taking the next number until none is
    /// left, as the kernel's workers take their items; and how many runs there were.
    fn squares(threads: usize, n: usize) -> (Vec<usize>, usize) {
        let next = AtomicUsize::new(0);
        let runs = on(threads, || {
            let mut mine = Vec::new();
            loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                if i >= n {
                    break mine;
                }
                mine.push((i, i * i));
            }
        });
        let count = runs.len();
        let mut all: Vec<(usize, usize)> = runs.into_iter().flatten().collect();
        all.sort_unstable();
        (all.into_iter().map(|p| p.1).collect(), count)
    }

    #[test]
    fn work_gives_the_same_results_on_one_thread_and_on_several() {
        let want: Vec<usize> = (0..1000).map(|i| i * i).collect();
        for threads in [0, 1, 2, 8] {
            let (got, runs) = squares(threads, 1000);
            assert_eq!(got, want, "on {threads} threads");
            // The calling thread's run, and one for each thread spawned: fewer than asked for
            // where a thread is refused, as every one is on a target without threads.
            assert!(
                (1..=threads.max(1)).contains(&runs),
                "{runs} runs on {threads} threads"
            );
        }
    }

    #[test]
    fn map_gives_each_result_in_its_place() {
        // However many threads take the items, and whichever takes each.
        let want: Vec<usize> = (0..1000).map(|i| 3 * i + 1).collect();
        for threads in [1, 3, usize::MAX] {
            assert_eq!(map(threads, 1000, |i| 3 * i + 1), want);
            assert_eq!(map(threads, 0, |i| i), Vec::<usize>::new());
        }
    }

    #[test]
    fn the_calling_thread_always_takes_a_run() {
        let here = std::thread::current().id();
        assert_eq!(on(1, || std::thread::current().id()), [here]);
        assert!(on(4, || std::thread::current().id()).contains(&here));
    }

    #[cfg(panic = "unwind")]
    #[test]
    fn a_panic_in_the_work_is_the_callers_whichever_thread_it_struck() {
        use std::panic::{AssertUnwindSafe, catch_unwind};
        use std::sync::atomic::AtomicBool;

        let message = |caught: std::thread::Result<Vec<()>>| {
            caught
                .err()
                .and_then(|panic| panic.downcast_ref::<&str>().copied())
        };
        // On the calling thread.
        let caught = catch_unwind(|| on(1, || panic!("the work failed")));
        assert_eq!(message(caught), Some("the work failed"));
        // On every other thread, the calling thread's own run ending well: the caller sees a
        // spawned run's panic, where a thread could be spawned to make one.
        let here = std::thread::current().id();
        let struck = AtomicBool::new(false);
        let caught = catch_unwind(AssertUnwindSafe(|| {
            on(4, || {
                if std::thread::current().id() != here {
                    struck.store(true, Ordering::Relaxed);
                    panic!("the work failed");
                }
            })
        }));
        let want = struck.load(Ordering::Relaxed).then_some("the work failed");
        assert_eq!(message(caught), want);
    }

    #[test]
    fn spread_try_chunks_covers_all_indices_identically_across_thread_counts() {
        let want: Vec<usize> = (0..103).collect();
        for workers in [1, 2, 8] {
            let batches = super::spread_try_chunks_on(
                workers,
                103,
                7,
                || 0usize,
                |seen, range| -> Result<Vec<usize>, usize> {
                    *seen += range.len();
                    Ok(range.collect())
                },
            )
            .unwrap();
            let mut flat: Vec<usize> = batches.into_iter().flatten().collect();
            flat.sort_unstable();
            assert_eq!(flat, want, "workers={workers}");
        }
        let empty =
            super::spread_try_chunks_on(4, 0, 7, || (), |_, _| -> Result<(), ()> { Ok(()) })
                .unwrap();
        assert!(empty.is_empty());
    }

    #[test]
    fn spread_try_chunks_stops_all_workers_on_canceled_ctx() {
        use crate::{ctx::Ctx, error::Error};

        let ctx = Ctx::new();
        let started = AtomicUsize::new(0);
        let res = super::spread_try_chunks_on(
            4,
            2_000,
            1,
            || (),
            |_, _| -> crate::error::Result<()> {
                ctx.poll()?;
                let n = started.fetch_add(1, Ordering::Relaxed) + 1;
                if n >= 8 {
                    ctx.cancel();
                }
                Ok(())
            },
        );
        assert!(matches!(res, Err(Error::Canceled)), "{res:?}");
        assert!(
            started.load(Ordering::Relaxed) < 500,
            "workers did not stop early after cancel: started={}",
            started.load(Ordering::Relaxed)
        );
    }

    #[cfg(panic = "unwind")]
    #[test]
    fn spread_try_chunks_propagates_worker_panic_via_resume_unwind() {
        use std::panic::{AssertUnwindSafe, catch_unwind};
        use std::sync::atomic::AtomicBool;

        let message = |caught: std::thread::Result<Result<Vec<()>, ()>>| {
            caught
                .err()
                .and_then(|panic| panic.downcast_ref::<&str>().copied())
        };
        // Calling-thread panic (1 worker).
        let caught = catch_unwind(|| {
            super::spread_try_chunks_on(
                1,
                10,
                2,
                || (),
                |_, _| -> Result<(), ()> { panic!("worker boom") },
            )
        });
        assert_eq!(message(caught), Some("worker boom"));

        // Spawned-worker panic (4 workers): only a non-caller thread panics.
        let here = std::thread::current().id();
        let struck = AtomicBool::new(false);
        let caught = catch_unwind(AssertUnwindSafe(|| {
            super::spread_try_chunks_on(
                4,
                1_000,
                1,
                || (),
                |_, _| -> Result<(), ()> {
                    if std::thread::current().id() != here {
                        struck.store(true, Ordering::Relaxed);
                        panic!("worker boom");
                    }
                    std::thread::yield_now();
                    Ok(())
                },
            )
        }));
        let want = struck.load(Ordering::Relaxed).then_some("worker boom");
        assert_eq!(message(caught), want);
    }
}
