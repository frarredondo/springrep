//! A solid with a slight crease down one of its faces, for tests of what runs along it or across it.

use springrep::{
    check::check,
    geom::NurbsSurface,
    math::{Frame, Point3},
    sew::{Piece, sew},
    tol,
    topo::Brep,
};

/// The solid between three arcs, each given by the frame it lies in, its radius about the frame's
/// origin, and its sweep in degrees, half on either side of the frame's x axis. A wall across their
/// ends closes it.
///
/// The arcs' side is one spline face, cut in two by a double knot along its middle. Its control
/// points times their weights, and its weights, run through the arcs' as parabolas, which reach the
/// second arc at v = `middle`. The weights differ from sweep to sweep, so the face is smooth across
/// the knot at the arcs and has a slight crease along it between them.
pub fn creased_tube(arcs: [(Frame, f64, f64); 3], middle: f64, name: &str) -> Brep {
    // An arc's weights are 1 at its ends and its middle, and the cosine of a quarter of its sweep at
    // the corners between them, which lie as much farther from its centre.
    let arcs = arcs.map(|(frame, radius, sweep)| {
        let quarter = 0.25 * sweep.to_radians();
        [-2.0, -1.0, 0.0, 1.0, 2.0].map(|k: f64| {
            let w = if k.abs() == 1.0 { quarter.cos() } else { 1.0 };
            let (sin, cos) = (k * quarter).sin_cos();
            let p = frame.origin * w + (frame.x * cos + frame.y * sin) * radius;
            [p.x, p.y, p.z, w]
        })
    });
    let (before, after) = (1.0 - middle, middle);
    let side = |degree: usize, knots: Vec<f64>, columns: &[usize], name: &str| {
        let net = columns.iter().flat_map(|&i| {
            let [a, b, c] = [0, 1, 2].map(|row| arcs[row][i]);
            let between = [0, 1, 2, 3].map(|k| {
                (b[k] - before * before * a[k] - after * after * c[k]) / (2.0 * before * after)
            });
            [a, between, c]
        });
        let (ctrl, weights) = net
            .map(|[x, y, z, w]| (Point3::new(x, y, z) / w, w))
            .unzip();
        let knots = (knots, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
        let counts = (columns.len(), 3);
        let side = NurbsSurface::new((degree, 2), knots, counts, ctrl, Some(weights)).unwrap();
        Piece::whole(side, name).unwrap()
    };
    let halves = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let round = side(2, halves, &[0, 1, 2, 3, 4], "round");
    let flat = side(1, vec![0.0, 0.0, 1.0, 1.0], &[4, 0], "flat");
    // Each side's loop runs along the first arcs' plane, up, back along the last arcs' and down.
    let end = |k: usize, name: &str| {
        let ring = [&round, &flat].map(|side| side.loops()[0][k].clone());
        Piece::planar(vec![ring.to_vec()], name).unwrap()
    };
    let ends = [end(0, "start"), end(2, "end")];
    let body = sew(&[&[round, flat][..], &ends].concat(), tol::LINEAR, name).unwrap();
    assert!(check(&body).is_empty());
    body
}
