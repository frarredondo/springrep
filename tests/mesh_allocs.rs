use std::alloc::{GlobalAlloc, Layout, System};
use std::f64::consts::PI;
use std::hint::black_box;
use std::sync::atomic::{AtomicUsize, Ordering};

use springrep::math::{Frame, Vec2};
use springrep::mesh::{MeshOptions, report, tessellate};
use springrep::profile::{NamedSegment, Profile, ProfileLoop};
use springrep::sweep::extrude;

struct CountingAlloc;

static ALLOCS: AtomicUsize = AtomicUsize::new(0);

unsafe impl GlobalAlloc for CountingAlloc {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let ptr = unsafe { System.alloc(layout) };
        if !ptr.is_null() {
            ALLOCS.fetch_add(1, Ordering::Relaxed);
        }
        ptr
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        unsafe { System.dealloc(ptr, layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        let ptr = unsafe { System.alloc_zeroed(layout) };
        if !ptr.is_null() {
            ALLOCS.fetch_add(1, Ordering::Relaxed);
        }
        ptr
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        let out = unsafe { System.realloc(ptr, layout, new_size) };
        if !out.is_null() {
            ALLOCS.fetch_add(1, Ordering::Relaxed);
        }
        out
    }
}

#[global_allocator]
static ALLOC: CountingAlloc = CountingAlloc;

#[test]
fn tessellating_a_holed_plate_stays_within_allocation_budget() {
    let mut loops = Vec::with_capacity(101);
    let corners = [
        Vec2::new(0.0, 0.0),
        Vec2::new(100.0, 0.0),
        Vec2::new(100.0, 100.0),
        Vec2::new(0.0, 100.0),
    ];
    loops.push(ProfileLoop {
        segments: (0..4)
            .map(|i| NamedSegment::line(corners[i], corners[(i + 1) % 4], &format!("e{i}")))
            .collect(),
    });
    for iy in 0..10 {
        for ix in 0..10 {
            let c = Vec2::new(5.0 + ix as f64 * 10.0, 5.0 + iy as f64 * 10.0);
            loops.push(ProfileLoop {
                segments: vec![
                    NamedSegment::arc(c, 2.0, 0.0, -PI, &format!("h_{ix}_{iy}_a")),
                    NamedSegment::arc(c, 2.0, -PI, -PI, &format!("h_{ix}_{iy}_b")),
                ],
            });
        }
    }
    let plate = extrude(&Profile { loops }, &Frame::WORLD, 4.0, "plate").unwrap();
    assert_eq!(plate.face_count(), 206);

    let opt = MeshOptions::new(0.05, 0.3);
    black_box(tessellate(&plate, &opt).unwrap());

    let before = ALLOCS.load(Ordering::Relaxed);
    let mesh = tessellate(&plate, &opt).unwrap();
    let allocs = ALLOCS.load(Ordering::Relaxed) - before;

    // Each semicircle of radius 2 mm with angular limit 0.3 rad takes ceil(pi / 0.3) = 11 chords,
    // so each cap has 4 + 100 * 22 = 2204 boundary vertices and 2204 + 2 * 100 - 2 = 2402
    // triangles; 100 hole walls add 4400 triangles and the four sides add 8.
    assert_eq!(mesh.faces.len(), 206);
    assert_eq!(mesh.positions.len(), 4408);
    assert_eq!(mesh.triangles.len(), 9212);
    for s in plate.solid_ids() {
        let r = report(&plate, &mesh, s);
        assert!(r.watertight(), "{r:?}");
        assert_eq!(r.degenerate_triangles, 0);
    }

    assert!(
        allocs < 150_000,
        "expected fewer than 150,000 allocation calls, got {allocs}"
    );
}
