//! A spline evaluated only a few times, or a clone of one, works out just the spans it is evaluated
//! on, with no heap memory, and gives the same bits as it does once repeated evaluation has built
//! every span's polynomials.

use std::alloc::{GlobalAlloc, Layout, System};
use std::f64::consts::TAU;
use std::hint::black_box;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

use springrep::geom::BSpline;
use springrep::math::{Point3, Vec3};

struct CountingAlloc;

static COUNTING: AtomicBool = AtomicBool::new(false);
static BYTES: AtomicUsize = AtomicUsize::new(0);

unsafe impl GlobalAlloc for CountingAlloc {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if COUNTING.load(Ordering::Relaxed) {
            BYTES.fetch_add(layout.size(), Ordering::Relaxed);
        }
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }
}

#[global_allocator]
static ALLOC: CountingAlloc = CountingAlloc;

/// The bytes `f` allocates.
fn allocated(f: impl FnOnce()) -> usize {
    BYTES.store(0, Ordering::SeqCst);
    COUNTING.store(true, Ordering::SeqCst);
    f();
    COUNTING.store(false, Ordering::SeqCst);
    BYTES.load(Ordering::SeqCst)
}

fn bits(v: [Vec3; 3]) -> [[u64; 3]; 3] {
    v.map(|d| [d.x, d.y, d.z].map(f64::to_bits))
}

/// Evaluates every parameter in `ts` with both derivatives.
fn sweep(s: &BSpline, ts: &[f64]) {
    for &t in ts {
        black_box(s.eval_ders(t, 2));
    }
}

#[test]
fn a_few_evaluations_allocate_nothing_and_match_repeated_ones() {
    let pts: Vec<Point3> = (0..64)
        .map(|i| {
            let t = i as f64 / 63.0 * TAU;
            Point3::new(10.0 * t.cos(), 10.0 * t.sin(), 2.0 * t)
        })
        .collect();
    let helix = BSpline::interpolate(&pts).unwrap();
    let (t0, t1) = helix.domain();
    let ts: Vec<f64> = (0..=20).map(|k| t0 + (t1 - t0) * k as f64 / 20.0).collect();

    let first = allocated(|| {
        black_box(helix.eval(0.5));
    });
    assert_eq!(first, 0, "the first evaluation allocated {first} B");
    let few = allocated(|| sweep(&helix, &ts));
    assert_eq!(few, 0, "a few more evaluations allocated {few} B");
    let cold: Vec<_> = ts.iter().map(|&t| bits(helix.eval_ders(t, 2))).collect();

    let many: Vec<f64> = (0..1000)
        .map(|k| t0 + (t1 - t0) * k as f64 / 999.0)
        .collect();
    let parent = BSpline::interpolate(&pts).unwrap();
    sweep(&parent, &many[..101]);
    let clone = parent.clone();
    let cloned = allocated(|| sweep(&clone, &many[..30]));
    assert_eq!(
        cloned, 0,
        "a few evaluations of a clone of a lightly evaluated spline allocated {cloned} B"
    );

    let built = allocated(|| sweep(&helix, &many));
    assert!(
        built > 0,
        "repeated evaluation never built the span polynomials"
    );
    let warm = allocated(|| sweep(&helix, &many));
    assert_eq!(
        warm, 0,
        "evaluation allocated {warm} B once the polynomials were built"
    );
    let repeated: Vec<_> = ts.iter().map(|&t| bits(helix.eval_ders(t, 2))).collect();
    assert_eq!(repeated, cold);
}
