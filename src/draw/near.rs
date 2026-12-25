//! Which strokes of a drawing come near each other.

use super::Box2;
use crate::{
    math::{Aabb, Point3},
    mesh::bvh::Bvh,
};

/// The strokes of a drawing by their boxes.
pub(super) struct NearStrokes<'a> {
    boxes: &'a [Option<Box2>],
    /// Over the boxes of the strokes `boxed`, flat in the plane of the drawing.
    tree: Bvh,
    boxed: Vec<usize>,
    /// The strokes without a box, which may be anywhere.
    unbounded: Vec<usize>,
}

impl<'a> NearStrokes<'a> {
    pub(super) fn new(boxes: &'a [Option<Box2>]) -> Self {
        let (boxed, unbounded) = (0..boxes.len()).partition(|&i| boxes[i].is_some());
        Self {
            boxes,
            tree: Bvh::of_boxes(boxes.iter().flatten().map(flat_box).collect()),
            boxed,
            unbounded,
        }
    }

    /// Sets `out` to the strokes other than `i` whose boxes meet its box, or that have none, in
    /// order: all others if it has none.
    pub(super) fn of(&self, i: usize, out: &mut Vec<usize>) {
        match &self.boxes[i] {
            Some(own) => {
                self.tree.query(&flat_box(own), out);
                for k in &mut *out {
                    *k = self.boxed[*k];
                }
                out.extend(&self.unbounded);
                out.sort_unstable();
            }
            None => {
                out.clear();
                out.extend(0..self.boxes.len());
            }
        }
        out.retain(|&j| j != i);
    }
}

fn flat_box(b: &Box2) -> Aabb {
    let [min, max] = [b.min, b.max].map(|q| Point3::new(q.x, q.y, 0.0));
    Aabb { min, max }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::Vec2;

    fn found(boxes: &[Option<Box2>]) -> Vec<Vec<usize>> {
        let near = NearStrokes::new(boxes);
        let mut out = Vec::new();
        let of = |i| {
            near.of(i, &mut out);
            out.clone()
        };
        (0..boxes.len()).map(of).collect()
    }

    #[test]
    fn the_strokes_found_are_those_that_trying_every_pair_finds() {
        // Squares of side 1.5 at the points of a grid, so that each meets its eight neighbors,
        // among bars across all of it and strokes that may be anywhere.
        let square = |k: usize| {
            let min = Vec2::new((k % 20) as f64, (k / 20) as f64);
            let side = Vec2::new(1.5, 1.5);
            Some(Box2 {
                min,
                max: min + side,
            })
        };
        let mut boxes: Vec<_> = (0..400).map(square).collect();
        boxes[57] = None;
        boxes[211] = Some(Box2 {
            min: Vec2::new(-5.0, 7.75),
            max: Vec2::new(30.0, 7.75),
        });
        boxes[399] = None;
        let meet = |a: Box2, b: Box2| {
            let apart = |a: Box2, b: Box2| a.max.x < b.min.x || a.max.y < b.min.y;
            !apart(a, b) && !apart(b, a)
        };
        let every = |i: usize| -> Vec<usize> {
            let near = |j: &usize| boxes[i].zip(boxes[*j]).is_none_or(|(a, b)| meet(a, b));
            (0..400).filter(|j| *j != i).filter(near).collect()
        };
        for (i, near) in found(&boxes).into_iter().enumerate() {
            assert_eq!(near, every(i), "stroke {i}");
        }
    }

    #[test]
    fn a_drawing_of_no_stroke_or_only_unbounded_ones_is_searched_too() {
        assert!(found(&[]).is_empty());
        assert_eq!(found(&[None, None, None]), [[1, 2], [0, 2], [0, 1]]);
    }
}
