//! What two faces' surfaces were traced to meet in, kept on the first face's memo with everything
//! the trace was worked out from, so a boolean that meets the same two faces again (the union,
//! intersection and differences of one pair of solids all trace the same face pairs from the same
//! seeds) takes the trace it made before.
//!
//! [`super::march::trace`] reads nothing but its surfaces, its region and its seeds: no clock, no
//! count and no state another call leaves behind that changes its answer. What a surface works
//! out of itself on first use depends on that surface alone, so it comes out alike whichever call
//! asks first. The same inputs to the last bit therefore give the same answer to the last bit,
//! and an answer is given again only where all of them are the same to the bit. The faces only
//! say where an answer is kept and looked for: a memo can pass to a face a hair away from its
//! own, so the bits of both surfaces are compared all the same.

use std::sync::{Arc, MutexGuard, Weak};

use super::Found;
use crate::{
    Result,
    codec::{Codec, Writer},
    geom::{Curve, Surface},
    math::{Aabb, Point3},
    topo::FaceMemo,
};

/// What one trace returns.
pub(super) type Traced = Result<Found>;

/// How many traces one face keeps: a boolean of two solids traces each face against a few faces
/// of the other, and the next boolean of the same two traces them again. A face carried through a
/// long run of booleans keeps no more, the oldest going first.
const MOST: usize = 16;

/// The two faces a boolean traces, by their memos, in the order the trace takes their surfaces.
/// What the trace finds is kept on `a`'s memo, for `b`'s.
#[derive(Clone, Copy)]
pub(crate) struct Faces<'a> {
    pub a: &'a Arc<FaceMemo>,
    pub b: &'a Arc<FaceMemo>,
}

/// The traces kept on a face's memo (see [`FaceMemo::meetings`]), for the builder alone: the
/// checker never reads them.
#[derive(Debug, Default)]
pub(crate) struct Meetings {
    entries: Vec<Meeting>,
    /// Memos whose `entries` hold a trace against this memo, kept weakly so dropping this memo
    /// reclaims those entries right away.
    owners: Vec<Weak<FaceMemo>>,
}

/// One kept trace: the memo of the face it was traced against, held weakly so the entry goes
/// once that memo does, its two surfaces in order, the bits of its region and seeds, and its
/// answer.
#[derive(Debug)]
struct Meeting {
    other: Weak<FaceMemo>,
    a: Surface,
    b: Surface,
    rest: Vec<u8>,
    answer: Traced,
}

impl Meetings {
    /// Removes every entry whose other face's memo is gone, returning them so the caller can drop
    /// them after releasing the lock.
    fn take_dead(&mut self) -> Vec<Meeting> {
        let mut dead = Vec::new();
        let mut i = 0;
        while i < self.entries.len() {
            if self.entries[i].other.strong_count() == 0 {
                dead.push(self.entries.remove(i));
            } else {
                i += 1;
            }
        }
        if self.entries.is_empty() {
            self.entries = Vec::new();
        }
        dead
    }

    fn has_partner(&self, partner: *const FaceMemo) -> bool {
        self.entries
            .iter()
            .any(|m| std::ptr::eq(m.other.as_ptr(), partner))
    }

    fn add_owner(&mut self, owner: &Arc<FaceMemo>) {
        self.owners.retain(|w| w.strong_count() > 0);
        let ptr = Arc::as_ptr(owner);
        if !self.owners.iter().any(|w| std::ptr::eq(w.as_ptr(), ptr)) {
            self.owners.push(Arc::downgrade(owner));
        }
    }

    fn remove_owner(&mut self, owner: *const FaceMemo) {
        self.owners
            .retain(|w| w.strong_count() > 0 && !std::ptr::eq(w.as_ptr(), owner));
        self.shrink_owners();
    }

    fn prune_owners(&mut self) {
        self.owners.retain(|w| w.strong_count() > 0);
        self.shrink_owners();
    }

    fn shrink_owners(&mut self) {
        if self.owners.is_empty() {
            self.owners = Vec::new();
        } else if self.owners.capacity() > MOST && self.owners.len() * 4 <= self.owners.capacity() {
            self.owners.shrink_to(self.owners.len().max(MOST));
        }
    }

    /// Reclaims every trace other faces kept against this memo and unregisters this memo from the
    /// partners of every trace it kept. Called only from [`FaceMemo::drop`], once this memo's
    /// strong count has already reached zero.
    pub(crate) fn drop_memo(&mut self) {
        if self.entries.is_empty() && self.owners.is_empty() {
            return;
        }
        let entries = std::mem::take(&mut self.entries);
        let owners = std::mem::take(&mut self.owners);
        for owner in owners {
            if let Some(owner) = owner.upgrade() {
                let dead = owner
                    .meetings
                    .lock()
                    .map(|mut kept| kept.take_dead())
                    .unwrap_or_default();
                drop(dead);
                drop(owner);
            }
        }
        // Keep `entries` alive through the scan so every `Weak::as_ptr` stays distinct.
        let mut seen = Vec::new();
        for entry in &entries {
            let ptr = entry.other.as_ptr();
            if !seen.iter().any(|&p| std::ptr::eq(p, ptr)) {
                seen.push(ptr);
                if let Some(partner) = entry.other.upgrade() {
                    if let Ok(mut kept) = partner.meetings.lock() {
                        kept.prune_owners();
                    }
                    drop(partner);
                }
            }
        }
        drop(entries);
    }
}

/// Locks two distinct memos' meeting tables in `FaceMemo::id` order so concurrent threads never
/// deadlock.
fn lock_pair<'a>(
    a: &'a FaceMemo,
    b: &'a FaceMemo,
) -> Option<(MutexGuard<'a, Meetings>, MutexGuard<'a, Meetings>)> {
    debug_assert_ne!(a.id, b.id);
    if a.id < b.id {
        let ga = a.meetings.lock().ok()?;
        let gb = b.meetings.lock().ok()?;
        Some((ga, gb))
    } else {
        let gb = b.meetings.lock().ok()?;
        let ga = a.meetings.lock().ok()?;
        Some((ga, gb))
    }
}

/// If `evicted` was the last entry on `owner` for a still-live partner other than `owner` itself
/// and `incoming` (which is about to be pushed), returns that partner so the caller can unregister
/// `owner` from its reverse links after releasing the current locks.
fn evicted_partner(
    kept: &Meetings,
    owner: &Arc<FaceMemo>,
    incoming: &Arc<FaceMemo>,
    evicted: &Meeting,
) -> Option<Arc<FaceMemo>> {
    let ptr = evicted.other.as_ptr();
    if std::ptr::eq(ptr, Arc::as_ptr(owner))
        || std::ptr::eq(ptr, Arc::as_ptr(incoming))
        || kept.has_partner(ptr)
    {
        return None;
    }
    evicted.other.upgrade()
}

fn detach_owner(owner: &Arc<FaceMemo>, partner: &Arc<FaceMemo>) {
    if let Some((kept_owner, mut kept_partner)) = lock_pair(owner, partner)
        && !kept_owner.has_partner(Arc::as_ptr(partner))
    {
        kept_partner.remove_owner(Arc::as_ptr(owner));
    }
}

fn push_entry(
    kept: &mut Meetings,
    owner: &Arc<FaceMemo>,
    incoming: &Arc<FaceMemo>,
    entry: Meeting,
) -> (Vec<Meeting>, Option<Arc<FaceMemo>>) {
    let mut dropped = kept.take_dead();
    let mut evicted = None;
    if kept.entries.len() >= MOST {
        let old = kept.entries.remove(0);
        evicted = evicted_partner(kept, owner, incoming, &old);
        dropped.push(old);
    }
    kept.entries.push(entry);
    (dropped, evicted)
}

fn store(faces: Faces, a: &Surface, b: &Surface, key: Vec<u8>, answer: &Traced) {
    let entry = Meeting {
        other: Arc::downgrade(faces.b),
        a: a.clone(),
        b: b.clone(),
        rest: key,
        answer: answer.clone(),
    };
    let (dropped, evicted) = if Arc::ptr_eq(faces.a, faces.b) {
        faces
            .a
            .meetings
            .lock()
            .map(|mut kept| push_entry(&mut kept, faces.a, faces.b, entry))
            .unwrap_or_default()
    } else if let Some((mut kept_a, mut kept_b)) = lock_pair(faces.a, faces.b) {
        let out = push_entry(&mut kept_a, faces.a, faces.b, entry);
        kept_b.add_owner(faces.a);
        out
    } else {
        (Vec::new(), None)
    };
    drop(dropped);
    if let Some(partner) = evicted {
        detach_owner(faces.a, &partner);
        drop(partner);
    }
}

/// Whether `a` and `b` are one surface to the last bit, for every surface the trace keeps: a
/// spline by [`crate::geom::NurbsSurface::same_bits`], which holds the sweep it was made by to the
/// same one, and the others by the bits of every field. An intersection curve can carry a
/// spline surface whose sweep those bits omit.
fn same(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Nurbs(x), Surface::Nurbs(y)) => x.same_bits(y),
        _ => keeps(a) && keeps(b) && bytes(a) == bytes(b),
    }
}

/// Whether a trace on `s` is kept: a spline, a surface whose fields are all numbers, or one turned
/// or extruded from a curve that its bits tell whole. A rational curve and a ruled surface are not.
fn keeps(s: &Surface) -> bool {
    let curve = match s {
        Surface::Revolution(r) => &r.curve,
        Surface::Extrusion(e) => &e.curve,
        Surface::Ruled(_) => return false,
        Surface::Nurbs(_)
        | Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::Cone(_)
        | Surface::Sphere(_)
        | Surface::Torus(_) => return true,
    };
    matches!(
        curve,
        Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) | Curve::BSpline(_)
    )
}

fn bytes<T: Codec>(x: &T) -> Vec<u8> {
    let mut w = Writer::default();
    x.put(&mut w);
    w.0
}

/// The bits of the region and the seeds, in order.
fn rest(region: &Aabb, seeds: &[Point3]) -> Vec<u8> {
    let mut w = Writer::default();
    region.put(&mut w);
    seeds.len().put(&mut w);
    for s in seeds {
        s.put(&mut w);
    }
    w.0
}

/// `trace(a, b, region, seeds)`, given again where `faces`, the faces whose surfaces `a` and `b`
/// are, were traced from the same inputs before in the same order, and kept when traced now.
///
/// An answer is kept for the faces in the order given, so a boolean with its operands swapped,
/// which traces its faces' surfaces the other way round, keeps its own. An answer is never kept
/// where the trace was canceled: that comes of the run and not of the inputs. Every other error a
/// trace returns comes of its inputs alone, as above, and is kept as an answer is.
pub(super) fn traced(
    faces: Option<Faces>,
    a: &Surface,
    b: &Surface,
    region: &Aabb,
    seeds: &[Point3],
    trace: impl FnOnce() -> Traced,
) -> Traced {
    let Some(faces) = faces.filter(|_| keeps(a) && keeps(b)) else {
        return trace();
    };
    let other = Arc::as_ptr(faces.b);
    let key = rest(region, seeds);
    let (found, dead) = match faces.a.meetings.lock() {
        Ok(mut kept) => {
            let dead = kept.take_dead();
            let found = kept
                .entries
                .iter()
                .find(|m| {
                    // The weak hold keeps the memo's allocation, so no other memo lies at its
                    // address.
                    std::ptr::eq(m.other.as_ptr(), other)
                        && m.rest == key
                        && same(&m.a, a)
                        && same(&m.b, b)
                })
                .map(|m| m.answer.clone());
            (found, dead)
        }
        Err(_) => (None, Vec::new()),
    };
    drop(dead);
    if let Some(answer) = found {
        // In tests every kept answer is held to the one traced again.
        #[cfg(test)]
        HITS.with(|h| h.set(h.get() + 1));
        #[cfg(test)]
        {
            let again = trace();
            assert!(
                matches!(again, Err(crate::Error::Canceled)) || alike(&answer, &again),
                "a kept trace differs from the trace made again"
            );
        }
        return answer;
    }
    let answer = trace();
    // A trace that was canceled found nothing, and is traced again when next asked.
    if matches!(answer, Err(crate::Error::Canceled)) {
        return answer;
    }
    store(faces, a, b, key, &answer);
    answer
}

/// Whether two traces' answers are the same to the last bit.
#[cfg(test)]
fn alike(x: &Traced, y: &Traced) -> bool {
    let bits = |r: &Found| {
        let mut w = Writer::default();
        for c in &r.curves {
            c.curve.put(&mut w);
            c.range.put(&mut w);
            c.closed.put(&mut w);
            c.tangent.put(&mut w);
        }
        r.points.put(&mut w);
        w.0
    };
    match (x, y) {
        (Ok(x), Ok(y)) => {
            x.curves.len() == y.curves.len() && bits(x) == bits(y) && x.lost == y.lost
        }
        (Err(x), Err(y)) => x == y,
        _ => false,
    }
}

#[cfg(test)]
thread_local! {
    /// How many traces this thread has given again.
    static HITS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Forgets every trace the faces of `b` keep, for a test that counts traces made or must trace
/// afresh.
#[cfg(test)]
pub(crate) fn forget(b: &crate::topo::Brep) {
    for f in b.face_ids() {
        let owner = b.held_memo(f);
        let entries = {
            let mut kept = owner
                .meetings
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            std::mem::take(&mut kept.entries)
        };
        let mut seen = Vec::new();
        for entry in &entries {
            let ptr = entry.other.as_ptr();
            if !std::ptr::eq(ptr, Arc::as_ptr(owner)) && !seen.iter().any(|&p| std::ptr::eq(p, ptr))
            {
                seen.push(ptr);
                if let Some(partner) = entry.other.upgrade() {
                    detach_owner(owner, &partner);
                    drop(partner);
                }
            }
        }
        drop(entries);
    }
}

/// How many traces the faces of `b` keep, each memo counted once.
#[cfg(test)]
pub(crate) fn kept(b: &crate::topo::Brep) -> usize {
    let mut seen = std::collections::BTreeSet::new();
    b.face_ids()
        .filter(|&f| seen.insert(b.memo(f).id))
        .map(|f| b.memo(f).meetings.lock().unwrap().entries.len())
        .sum()
}

/// How many traces this thread has given again.
#[cfg(test)]
pub(crate) fn hits() -> usize {
    HITS.with(|h| h.get())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        boolean,
        geom::BSpline,
        math::{Frame, Vec2, Vec3},
        measure, primitive,
        profile::Profile,
        sweep,
    };

    fn tube(seed: u64) -> (crate::topo::Brep, crate::topo::Brep) {
        // A hand-written LCG, so every run draws the same paths and boxes.
        let mut s = seed;
        let mut next = move || {
            s = s
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut ctrl = vec![Vec3::ZERO, Vec3::new(0.0, 0.0, 1.5 + next())];
        while ctrl.len() < 5 {
            let l = ctrl[ctrl.len() - 1];
            ctrl.push(l + Vec3::new(next() - 0.5, next() - 0.5, 1.5 + next()));
        }
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
        let path = Curve::BSpline(BSpline::new(3, knots, ctrl).unwrap());
        let disc = Profile::circle(Vec2::ZERO, 0.3 + 0.2 * next());
        let twist = 2.0 * next() - 1.0;
        let a = sweep::along_curve(&disc, &Frame::WORLD, &path, (0.0, 1.0), twist, "sw").unwrap();
        // Tilted a little, so its lower and upper faces cut the tube across.
        let d = Vec3::new(0.3 * (next() - 0.5), 0.3 * (next() - 0.5), 1.0)
            .unit()
            .unwrap();
        let x = Vec3::Y.cross(d).unit().unwrap();
        let frame = Frame::new(Vec3::new(-3.0, -3.0, 1.5 + next()), d, x).unwrap();
        let b = primitive::block(&frame, Vec3::new(6.0, 6.0, 6.0), "b").unwrap();
        (a, b)
    }

    /// The bits of every entity's geometry and its links, in order: what a solid is, without
    /// what its faces' memos have worked out about it so far.
    fn geometry(b: &crate::topo::Brep) -> Vec<u8> {
        let mut w = Writer::default();
        for v in b.vertex_ids() {
            b.vertex(v).point.put(&mut w);
        }
        for e in b.edge_ids() {
            let e = b.edge(e);
            e.curve.put(&mut w);
            e.range.put(&mut w);
            (e.start.index(), e.end.index()).put(&mut w);
        }
        for f in b.face_ids() {
            let f = b.face(f);
            f.surface.put(&mut w);
            f.reversed.put(&mut w);
            for &lp in &f.loops {
                for &c in &b.lp(lp).coedges {
                    let c = b.coedge(c);
                    (c.edge.index(), c.reversed).put(&mut w);
                    c.pcurve.put(&mut w);
                }
            }
        }
        w.0
    }

    #[test]
    fn a_boolean_repeated_on_the_same_solids_gives_the_same_solid_to_the_last_bit() {
        // Each operation once with nothing kept, then all three again in turn, each taking the
        // traces the others made: `traced` holds every kept trace to the trace made again, and
        // each result must be the first to the bit.
        let ops = [
            boolean::Op::Intersection,
            boolean::Op::Union,
            boolean::Op::Difference,
        ];
        for seed in 1..=3 {
            let (a, b) = tube(seed);
            let first: Vec<Vec<u8>> = ops
                .iter()
                .map(|&op| {
                    forget(&a);
                    forget(&b);
                    let r = boolean::boolean(&a, &b, op).unwrap();
                    assert!(measure::volume(&r) > 0.0, "seed {seed}, {op:?}");
                    geometry(&r)
                })
                .collect();
            let was = hits();
            for (op, want) in ops.iter().zip(&first) {
                let again = boolean::boolean(&a, &b, *op).unwrap();
                assert!(geometry(&again) == *want, "seed {seed}, {op:?}");
            }
            assert!(hits() >= was + ops.len(), "seed {seed} kept no trace");
            // The traces are kept on the first operand's faces, for the second's: the operands
            // swapped trace the other way round, and take none of them.
            assert!(kept(&a) > 0 && kept(&b) == 0, "seed {seed}");
            let was = hits();
            boolean::boolean(&b, &a, boolean::Op::Union).unwrap();
            assert_eq!(hits(), was, "seed {seed}");
            assert!(kept(&b) > 0, "seed {seed}");
        }
    }

    #[test]
    fn a_face_keeps_few_traces_and_none_against_a_face_that_is_gone() {
        let (a, b) = tube(1);
        forget(&a);
        let first = boolean::intersection(&a, &b).unwrap();
        let want = geometry(&first);
        let want_faces = first.face_count();
        let want_vol = measure::volume(&first);
        let one = kept(&a);
        assert!(one > 0);
        // The same box again, with faces of its own: as many traces again.
        let (_, again) = tube(1);
        let r = boolean::intersection(&a, &again).unwrap();
        assert_eq!(kept(&a), 2 * one);
        // Once that box and the result, which shares its faces' memos, are gone, their traces are
        // reclaimed right away without waiting for another boolean.
        drop((again, r));
        assert_eq!(kept(&a), one);
        // Traces against the surviving `b` still hit and give the bit-identical solid.
        let was = hits();
        let repeated = boolean::intersection(&a, &b).unwrap();
        assert!(hits() > was);
        assert_eq!(repeated.face_count(), want_faces);
        assert_eq!(measure::volume(&repeated).to_bits(), want_vol.to_bits());
        assert!(geometry(&repeated) == want);
        assert_eq!(kept(&a), one);
        // Dropping `b` and both results leaves nothing kept on `a`.
        drop((b, first, repeated));
        assert_eq!(kept(&a), 0);
        // However many solids a face is traced against, it keeps at most `MOST` traces.
        let others: Vec<_> = (0..MOST + 2)
            .map(|_| {
                let (_, other) = tube(1);
                boolean::intersection(&a, &other).unwrap();
                other
            })
            .collect();
        for f in a.face_ids() {
            assert!(entries_len(a.memo(f)) <= MOST);
        }
        assert!(kept(&a) > one);
        drop(others);
        assert_eq!(kept(&a), 0);
    }

    #[test]
    fn a_revolution_and_an_extrusion_keep_their_trace() {
        use crate::geom::{Extrusion, Revolution};

        let curve = Curve::BSpline(BSpline::interpolate(&[Vec3::X, Vec3::Y, Vec3::Z]).unwrap());
        let a = Surface::Revolution(Box::new(Revolution {
            curve: curve.clone(),
            origin: Vec3::ZERO,
            axis: Vec3::Y,
        }));
        let b = Surface::Extrusion(Box::new(Extrusion {
            curve,
            dir: Vec3::Z,
        }));
        let faces = Faces {
            a: &Arc::new(FaceMemo::default()),
            b: &Arc::new(FaceMemo::default()),
        };
        let was = hits();
        for _ in 0..2 {
            traced(Some(faces), &a, &b, &Aabb::EMPTY, &[], || {
                Ok(Found::default())
            })
            .unwrap();
        }
        assert_eq!(hits(), was + 1);
    }

    #[test]
    fn a_trace_is_given_again_only_for_the_same_faces_surfaces_region_and_seeds() {
        use crate::{
            boolean::{csi::signed_distance, ssi},
            ctx::Ctx,
            math::Transform,
            topo::FaceId,
        };
        // A torus off a cylinder's axis passes through its wall twice: two loops, each traced
        // only from a seed on it.
        let at = |x: f64, y: f64, z: f64| Frame::new(Vec3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let can = primitive::cylinder(&at(0.0, 0.0, -5.0), 3.0, 10.0, "c").unwrap();
        let ring = primitive::torus(&at(1.0, 0.5, 0.0), 3.0, 1.0, "r").unwrap();
        let face = |b: &crate::topo::Brep, cyl: bool| -> FaceId {
            b.face_ids()
                .find(|&f| matches!(b.face(f).surface, Surface::Cylinder(_)) == cyl)
                .unwrap()
        };
        let (side, tube) = (face(&can, true), face(&ring, false));
        let (sa, sb) = (&can.face(side).surface, &ring.face(tube).surface);
        // Points of both surfaces: where the union's edges run along both.
        let union = boolean::union(&can, &ring).unwrap();
        let on: Vec<Point3> = union
            .edge_ids()
            .filter_map(|e| {
                let e = union.edge(e);
                let p = e.curve.as_ref()?.eval(0.5 * (e.range.0 + e.range.1));
                (signed_distance(sa, p).abs() <= 1e-9 && signed_distance(sb, p).abs() <= 1e-9)
                    .then_some(p)
            })
            .collect();
        let first = on[0];
        let far = on
            .iter()
            .copied()
            .max_by(|p, q| p.dist(first).total_cmp(&q.dist(first)))
            .unwrap();
        assert!(far.dist(first) > 1.0);
        let region = Aabb {
            min: Vec3::new(-6.0, -6.0, -6.0),
            max: Vec3::new(6.0, 6.0, 6.0),
        };
        let faces = Faces {
            a: can.held_memo(side),
            b: ring.held_memo(tube),
        };
        let swapped = Faces {
            a: ring.held_memo(tube),
            b: can.held_memo(side),
        };
        let bits = |r: Result<ssi::Ssi>| match r.unwrap() {
            ssi::Ssi::Curves { curves, points } => {
                let mut w = Writer::default();
                for c in &curves {
                    c.curve.put(&mut w);
                    c.range.put(&mut w);
                }
                points.put(&mut w);
                w.0
            }
            ssi::Ssi::Coincident => Vec::new(),
        };
        let traced = |faces: Faces, a: &Surface, b: &Surface, region: &Aabb, seed: Point3| {
            bits(ssi::intersect_in(
                &Ctx::NONE,
                Some(faces),
                a,
                b,
                region,
                &mut || vec![seed],
            ))
        };
        forget(&can);
        forget(&ring);
        let once = traced(faces, sa, sb, &region, first);
        assert_eq!(kept(&can), 1);
        // The same inputs are given again; each other input is traced and kept anew.
        let was = hits();
        assert!(traced(faces, sa, sb, &region, first) == once);
        assert_eq!(hits(), was + 1);
        let other = traced(faces, sa, sb, &region, far);
        assert!(other != once, "the seeds choose the loops");
        let wider = Aabb {
            min: Vec3::new(-7.0, -6.0, -6.0),
            ..region
        };
        traced(faces, sa, sb, &wider, first);
        // A surface a hair away, as a face that took the memo of one a hair from it has.
        let mut moved = can.clone();
        moved.transform(&Transform::translation(Vec3::new(1e-12, 0.0, 0.0)));
        traced(faces, &moved.face(side).surface, sb, &region, first);
        assert_eq!(hits(), was + 1);
        assert_eq!(kept(&can), 4);
        // Swapped, the faces keep their own on the torus's face.
        traced(swapped, sb, sa, &region, first);
        assert_eq!(hits(), was + 1);
        assert_eq!(kept(&ring), 1);
    }

    fn entries_len(m: &FaceMemo) -> usize {
        m.meetings.lock().unwrap().entries.len()
    }

    fn owners_len(m: &FaceMemo) -> usize {
        m.meetings.lock().unwrap().owners.len()
    }

    fn mock_trace(owner: &Arc<FaceMemo>, partner: &Arc<FaceMemo>, tag: f64) {
        let s = Surface::Plane(crate::geom::Plane {
            frame: Frame::WORLD,
        });
        let region = Aabb {
            min: Vec3::new(tag, 0.0, 0.0),
            max: Vec3::new(tag + 1.0, 1.0, 1.0),
        };
        let faces = Faces {
            a: owner,
            b: partner,
        };
        let _ = traced(Some(faces), &s, &s, &region, &[], || Ok(Found::default()));
    }

    #[test]
    fn helical_cut_reclaims_traces_on_drop_and_preserves_geometry() {
        use crate::profile::NamedSegment as S;
        use std::f64::consts::TAU;

        let make_blank = || {
            let plate = primitive::block(
                &Frame::new(Vec3::new(-4.0, -4.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
                Vec3::new(8.0, 8.0, 6.0),
                "pl",
            )
            .unwrap();
            let bore = primitive::cylinder(
                &Frame::new(Vec3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap(),
                1.85,
                8.0,
                "b",
            )
            .unwrap();
            boolean::difference(&plate, &bore).unwrap()
        };
        let make_clipped_helix = || {
            let prof = Profile::outline(vec![
                S::line(Vec2::new(1.80, -0.22), Vec2::new(2.00, -0.10), "a"),
                S::line(Vec2::new(2.00, -0.10), Vec2::new(2.00, 0.10), "b"),
                S::line(Vec2::new(2.00, 0.10), Vec2::new(1.80, 0.22), "c"),
                S::line(Vec2::new(1.80, 0.22), Vec2::new(1.80, -0.22), "d"),
            ]);
            let fr = Frame::new(Vec3::new(0.0, 0.0, -0.4), -Vec3::Y, Vec3::X).unwrap();
            let hx = sweep::Helix {
                origin: Vec3::ZERO,
                axis: Vec3::Z,
                rise: 0.7 / TAU,
                sign: 1.0,
            };
            let swept = sweep::helix(&prof, &fr, &hx, 10.0 * TAU, "hx").unwrap();
            let lim = primitive::cylinder(&Frame::WORLD, 4.0, 6.0, "lim").unwrap();
            boolean::intersection(&swept, &lim).unwrap()
        };

        let blank = make_blank();
        let clipped = make_clipped_helix();
        let out = boolean::difference(&blank, &clipped).unwrap();
        let want_geom = geometry(&out);
        let want_faces = out.face_count();
        let want_vol = measure::volume(&out);
        assert!(kept(&blank) > 0);

        // Repeating while both live reuses kept traces and gives the bit-identical solid.
        let was = hits();
        let again = boolean::difference(&blank, &clipped).unwrap();
        assert!(hits() > was);
        assert_eq!(again.face_count(), want_faces);
        assert_eq!(measure::volume(&again).to_bits(), want_vol.to_bits());
        assert!(geometry(&again) == want_geom);

        // Once the tool and results are gone, every trace kept on `blank` is reclaimed.
        drop((clipped, out, again));
        assert_eq!(kept(&blank), 0);
    }

    #[test]
    fn self_meeting_and_multi_entry_partner_drop_reclaim_cleanly() {
        let owner = Arc::new(FaceMemo::default());
        let partner = Arc::new(FaceMemo::default());
        let survivor = Arc::new(FaceMemo::default());

        // Self-meeting plus multiple distinct entries for the same partner and one for a survivor.
        mock_trace(&owner, &owner, 0.0);
        mock_trace(&owner, &partner, 1.0);
        mock_trace(&owner, &partner, 2.0);
        mock_trace(&owner, &survivor, 3.0);
        assert_eq!(entries_len(&owner), 4);

        drop(partner);
        // Both entries for `partner` go; the self-meeting and `survivor`'s entry stay.
        assert_eq!(entries_len(&owner), 2);

        drop(survivor);
        assert_eq!(entries_len(&owner), 1);
    }

    #[test]
    fn fifo_eviction_and_owner_drop_leave_no_dead_entries_or_stale_links() {
        let partner = Arc::new(FaceMemo::default());
        let owners: Vec<_> = (0..256).map(|_| Arc::new(FaceMemo::default())).collect();
        for o in &owners {
            mock_trace(o, &partner, 0.0);
            assert_eq!(entries_len(o), 1);
        }

        // Fill each owner past `MOST` with distinct live fillers so `partner` is evicted from every
        // owner, then drop the fillers.
        let fillers: Vec<_> = (0..MOST).map(|_| Arc::new(FaceMemo::default())).collect();
        for o in &owners {
            for (k, f) in fillers.iter().enumerate() {
                mock_trace(o, f, (k + 1) as f64);
            }
            assert_eq!(entries_len(o), MOST);
        }
        drop(fillers);

        for o in &owners {
            assert_eq!(entries_len(o), 0);
            assert_eq!(owners_len(o), 0);
            assert_eq!(Arc::weak_count(o), 0);
        }
        assert_eq!(owners_len(&partner), 0);
        assert_eq!(Arc::weak_count(&partner), 0);

        // Dropping owners that hold traces against a long-lived partner leaves no weak hold on
        // `partner` and no dead reverse-link slots on `partner`.
        for _ in 0..256 {
            let temp = Arc::new(FaceMemo::default());
            mock_trace(&temp, &partner, 0.0);
        }
        assert_eq!(owners_len(&partner), 0);
        assert_eq!(Arc::weak_count(&partner), 0);
    }

    #[cfg(not(target_family = "wasm"))]
    #[test]
    fn concurrent_insert_evict_and_drop_leave_no_dead_entries_or_stale_links() {
        let owner = Arc::new(FaceMemo::default());
        let partners: Vec<_> = (0..33).map(|_| Arc::new(FaceMemo::default())).collect();
        let workers = 6usize;

        std::thread::scope(|s| {
            for t in 0..workers {
                let owner = Arc::clone(&owner);
                let partners = &partners;
                s.spawn(move || {
                    for round in 0..100usize {
                        let base = (t * 7 + round * 5) % partners.len();
                        for step in 0..20usize {
                            let p = &partners[(base + step) % partners.len()];
                            let tag = ((t * 1000 + round) * 32 + step) as f64;
                            // Cycle `owner` past `MOST` live partners so concurrent inserts race
                            // with FIFO evictions of live partners' last entries.
                            mock_trace(&owner, p, tag);
                            if step % 5 == 0 {
                                mock_trace(p, &owner, tag);
                            }
                        }
                        let temp = Arc::new(FaceMemo::default());
                        let tag = (1_000_000 + t * 1000 + round) as f64;
                        mock_trace(&owner, &temp, tag);
                        mock_trace(&temp, &owner, tag);
                        let p = &partners[(t + round) % partners.len()];
                        mock_trace(&temp, p, tag);
                        mock_trace(p, &temp, tag);
                        if round % 3 == 0 {
                            let peer = Arc::new(FaceMemo::default());
                            mock_trace(&temp, &peer, tag);
                            mock_trace(&peer, &temp, tag);
                            drop(peer);
                        }
                        drop(temp);
                    }
                });
            }
        });

        // Before any serial cleanup, check exact forward/reverse link consistency on `owner` and
        // every live partner.
        assert!(entries_len(&owner) <= MOST);
        let owner_targets: Vec<*const FaceMemo> = {
            let kept = owner.meetings.lock().unwrap();
            kept.entries.iter().map(|m| m.other.as_ptr()).collect()
        };
        let mut expected_owner_weaks = 0usize;
        let mut evicted_live = 0usize;
        for p in &partners {
            let p_ptr = Arc::as_ptr(p);
            let owner_entries_for_p = owner_targets
                .iter()
                .filter(|&&ptr| std::ptr::eq(ptr, p_ptr))
                .count();
            if owner_entries_for_p == 0 {
                evicted_live += 1;
            }
            let p_kept = p.meetings.lock().unwrap();
            let p_entries_for_owner = p_kept
                .entries
                .iter()
                .filter(|m| std::ptr::eq(m.other.as_ptr(), Arc::as_ptr(&owner)))
                .count();
            let owner_in_p_links = p_kept
                .owners
                .iter()
                .filter(|w| std::ptr::eq(w.as_ptr(), Arc::as_ptr(&owner)))
                .count();
            assert_eq!(owner_in_p_links, usize::from(owner_entries_for_p > 0));
            assert_eq!(p_kept.owners.len(), owner_in_p_links);
            assert!(p_kept.entries.len() <= MOST);
            assert_eq!(p_kept.entries.len(), p_entries_for_owner);
            drop(p_kept);

            let p_in_owner_links = owner
                .meetings
                .lock()
                .unwrap()
                .owners
                .iter()
                .filter(|w| std::ptr::eq(w.as_ptr(), p_ptr))
                .count();
            assert_eq!(p_in_owner_links, usize::from(p_entries_for_owner > 0));
            assert_eq!(Arc::weak_count(p), owner_entries_for_p + p_in_owner_links);

            expected_owner_weaks += p_entries_for_owner + owner_in_p_links;
        }
        assert!(evicted_live >= partners.len() - MOST);
        assert_eq!(Arc::weak_count(&owner), expected_owner_weaks);

        drop(partners);
        assert_eq!(entries_len(&owner), 0);
        assert_eq!(owners_len(&owner), 0);
        assert_eq!(Arc::weak_count(&owner), 0);
    }
}
