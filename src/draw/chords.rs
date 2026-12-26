//! The chords of the drawing's strokes in trees of boxes, so that two strokes' crossings are looked
//! for only where chords of theirs come near each other.

use super::Box2;
use crate::math::Vec2;

/// How much farther than its chords a box reaches, as a part of the whole stroke's size. Two chords
/// taken to cross as far as rounding tells may stand that little apart.
const PAD: f64 = 1e-6;

/// A box round every run of a stroke's chords that halving all of them comes to, down to single
/// chords. Chords that follow each other lie beside each other, so the runs need no sorting.
pub(super) struct ChordTree {
    /// Each run's box, then those of its first half's runs, then those of its second half's.
    boxes: Vec<Box2>,
    chords: usize,
}

/// The chords from `from` on, `len` of them, whose box is at `at` in their tree.
#[derive(Clone, Copy)]
struct Run {
    at: usize,
    from: usize,
    len: usize,
}

impl Run {
    fn halves(self) -> [Run; 2] {
        let len = self.len / 2;
        [
            Run {
                at: self.at + 1,
                from: self.from,
                len,
            },
            // A run of `len` chords has `2·len − 1` boxes.
            Run {
                at: self.at + 2 * len,
                from: self.from + len,
                len: self.len - len,
            },
        ]
    }
}

impl ChordTree {
    /// The tree of the chords between the points `qs`.
    pub(super) fn new(qs: &[Vec2]) -> Self {
        let chords = qs.len().saturating_sub(1);
        let mut tree = Self {
            boxes: Vec::with_capacity(2 * chords),
            chords,
        };
        if let Some(all) = tree.all() {
            let whole = tree.bound(qs, all);
            let pad = PAD * whole.min.dist(whole.max);
            for bb in &mut tree.boxes {
                *bb = bb.padded(pad);
            }
        }
        tree
    }

    fn all(&self) -> Option<Run> {
        (self.chords > 0).then_some(Run {
            at: 0,
            from: 0,
            len: self.chords,
        })
    }

    /// Adds the boxes of `run` and the runs it halves into, and returns its own.
    fn bound(&mut self, qs: &[Vec2], run: Run) -> Box2 {
        let mut bb = Box2::EMPTY;
        self.boxes.push(bb);
        if run.len == 1 {
            bb.add(qs[run.from]);
            bb.add(qs[run.from + 1]);
        } else {
            for half in run.halves() {
                let half = self.bound(qs, half);
                bb.add(half.min);
                bb.add(half.max);
            }
        }
        self.boxes[run.at] = bb;
        bb
    }

    /// Puts in `out` the pairs of a chord of `self` and one of `other` whose boxes meet, in order.
    pub(super) fn meeting(&self, other: &Self, out: &mut Vec<(usize, usize)>) {
        out.clear();
        if let Some((a, b)) = self.all().zip(other.all()) {
            self.meeting_in(a, other, b, out);
        }
        out.sort_unstable();
    }

    /// Adds those pairs of a chord in `a` of `self` and one in `b` of `other`.
    fn meeting_in(&self, a: Run, other: &Self, b: Run, out: &mut Vec<(usize, usize)>) {
        if !self.boxes[a.at].meets(other.boxes[b.at]) {
            return;
        }
        if a.len == 1 && b.len == 1 {
            out.push((a.from, b.from));
        } else if a.len >= b.len {
            for a in a.halves() {
                self.meeting_in(a, other, b, out);
            }
        } else {
            for b in b.halves() {
                self.meeting_in(a, other, b, out);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::draw::chords_cross;

    fn meeting(a: &[Vec2], b: &[Vec2]) -> Vec<(usize, usize)> {
        let mut out = vec![(9, 9)];
        ChordTree::new(a).meeting(&ChordTree::new(b), &mut out);
        out
    }

    /// The pairs of chords that cross, in order, by trying all.
    fn crossing(a: &[Vec2], b: &[Vec2]) -> Vec<(usize, usize)> {
        let pairs = (1..a.len()).flat_map(|k| (1..b.len()).map(move |l| (k - 1, l - 1)));
        pairs.filter(|&p| cross(a, b, p)).collect()
    }

    fn cross(a: &[Vec2], b: &[Vec2], (k, l): (usize, usize)) -> bool {
        chords_cross(a[k], a[k + 1], b[l], b[l + 1]).is_some()
    }

    fn wave(chords: usize, height: f64, turns: f64) -> Vec<Vec2> {
        let at = |i: usize| 10.0 * i as f64 / chords.max(1) as f64;
        (0..=chords)
            .map(|i| Vec2::new(at(i), height * (turns * at(i)).sin()))
            .collect()
    }

    #[test]
    fn chords_whose_boxes_meet_are_few_and_hold_every_pair_that_crosses() {
        for (n, m) in [(1, 1), (1, 7), (16, 1), (37, 64), (500, 301)] {
            let (a, b) = (wave(n, 3.0, 1.7), wave(m, 2.0, -1.1));
            let near = meeting(&a, &b);
            assert!(near.is_sorted(), "{n} by {m} chords");
            assert!(near.len() <= 4 * (n + m), "{n} by {m} chords");
            let met: Vec<_> = near.into_iter().filter(|&p| cross(&a, &b, p)).collect();
            assert_eq!(met, crossing(&a, &b), "{n} by {m} chords");
            assert!(!met.is_empty());
        }
    }

    #[test]
    fn chords_that_only_touch_are_among_those_whose_boxes_meet() {
        // A zigzag's tips on a straight run of chords, at its corners and between them, turned so
        // that rounding puts some a little off it.
        let turn = Vec2::new(0.3_f64.cos(), 0.3_f64.sin());
        let at = |x: f64, y: f64| turn * x + turn.perp() * y;
        let zigzag: Vec<Vec2> = (0..=90)
            .map(|i| at(0.1 * f64::from(i), f64::from(i % 2)))
            .collect();
        let straight: Vec<Vec2> = (0..=30).map(|i| at(0.3 * f64::from(i), 1.0)).collect();
        let near = meeting(&zigzag, &straight);
        let touching = crossing(&zigzag, &straight);
        assert!(touching.len() >= 30, "{} touch", touching.len());
        assert!(touching.iter().all(|p| near.contains(p)));
    }

    #[test]
    fn a_stroke_of_no_chord_meets_none() {
        let some = wave(20, 1.0, 1.0);
        for none in [&[][..], &[Vec2::new(5.0, 0.0)]] {
            assert!(meeting(none, &some).is_empty());
            assert!(meeting(&some, none).is_empty());
        }
    }
}
