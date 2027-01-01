//! Three chamfers meeting at a corner beside a round wall where the parent's tool does not close
//! it: beside a hole's wall, between two round ones, at a concave corner, or where a bevel run on
//! past the corner would run past the end of another's edge, as in the thin wedge between a disc's
//! rim and a wall that cuts a slice off it, or would take the point where the other two's contacts
//! cross.
//!
//! The corner is defined as between planes, with a circle for the contact line and a cone for the
//! bevel of a rim. To a point the bevels run on until they meet. Closed flat, each stops short of
//! the corner ([`stop`]), and what the plane takes or fills is read off the body they leave
//! ([`past_plane`]).

use std::f64::consts::{PI, TAU};

use super::{Finish, Flat};
use crate::{
    Error, Result,
    blend::{
        End, Outline, Path, Picked, SIDE_MARK, Section, end_index, faces_at, leaving, run, shaped,
        strip::circles_crossing,
    },
    boolean::{
        self,
        csi::{curve_surface, signed_distance},
        domain::Where,
    },
    geom::{Circle, Cone, Curve, Cylinder, Line, Plane, Surface},
    math::{Frame, Point3, Vec2, Vec3},
    tol,
    topo::{Brep, FaceId, VertexId},
};

/// The surface a bevel lies on: the plane, or the cone or cylinder about its edge's axis, that its
/// line in the section sweeps.
fn bevel(s: &Section, o: &Outline) -> Result<Surface> {
    let [p, q] = o.reach.map(|(dir, w)| s.p + dir * w);
    let along = q - p;
    let plane = |origin, normal| {
        let frame = Frame::from_axis(origin, normal)?;
        Ok(Surface::Plane(Plane { frame }))
    };
    match s.path {
        Path::Prism { frame, .. } => {
            let across = frame.x * along.x + frame.y * along.y;
            plane(s.path.place(p, false), across.cross(frame.z))
        }
        Path::Ring { circle, .. } if along.y.abs() <= tol::ANGULAR * along.norm() => {
            plane(circle.origin + circle.z * p.y, circle.z)
        }
        Path::Ring { circle, .. } => {
            let frame = circle.translated(circle.z * p.y);
            Ok(if along.x.abs() <= tol::ANGULAR * along.norm() {
                Surface::Cylinder(Cylinder { frame, radius: p.x })
            } else {
                Surface::Cone(Cone {
                    frame,
                    radius: p.x,
                    half_angle: (along.x / along.y).atan(),
                })
            })
        }
    }
}

/// The line or circle that the point `q` of `s` runs along, from the edge's end `k` for a line, and
/// a range of it that holds all of it near a body `size` across.
fn track(s: &Section, q: Vec2, k: usize, size: f64) -> (Curve, (f64, f64)) {
    match s.path {
        Path::Prism { frame, .. } => {
            let line = Line {
                origin: s.path.place(q, k == 1),
                dir: frame.z,
            };
            (Curve::Line(line), (-size, size))
        }
        Path::Ring { circle, t0, .. } => {
            let circle = Circle {
                frame: circle.translated(circle.z * q.y),
                radius: q.x,
            };
            (Curve::Circle(circle), (t0, t0 + TAU))
        }
    }
}

/// Where line `l` and circle `c`, in one plane, cross on the side of the circle's center along the
/// line that `side` lies on, as [`circles_crossing`] of a line for one of the circles.
fn line_crossing(l: &Line, c: &Circle, side: Point3) -> Option<Point3> {
    let z = c.frame.z;
    let from = c.frame.origin - l.origin;
    if l.dir.dot(z).abs() > tol::ANGULAR || from.dot(z).abs() > tol::LINEAR {
        return None;
    }
    let foot = l.origin + l.dir * from.dot(l.dir);
    let away = foot.dist(c.frame.origin);
    let off2 = (c.radius - away) * (c.radius + away);
    if off2 < 0.0 {
        return None;
    }
    let sign = if (side - foot).dot(l.dir) >= 0.0 {
        1.0
    } else {
        -1.0
    };
    Some(foot + l.dir * (sign * off2.sqrt()))
}

/// The bevels of the chamfers `at` a corner.
fn bevels_at(sections: &[Section], outlines: &[Outline], at: &[usize]) -> Result<Vec<Surface>> {
    at.iter()
        .map(|&i| bevel(&sections[i], &outlines[i]))
        .collect()
}

/// Whether each bevel meets the others' edges at `v` before those end: run on past the end of one,
/// it would take what lies past that end. At the corner `clear`, if given, it may run on past an end
/// at which every edge is convex, as nothing does.
fn each_meets(
    body: &Brep,
    picked: &[Picked],
    at: &[usize],
    bevels: &[Surface],
    clear: Option<VertexId>,
) -> bool {
    let convex = |w: VertexId| {
        let mut out = body.coedge_ids().filter(|&c| body.coedge_start(c) == w);
        out.all(|c| run::convex(body, c) == Some(true))
    };
    at.iter().enumerate().all(|(k, &i)| {
        let run = shaped::run_of(body, picked[i].edge, picked[i].faces);
        if clear.is_some_and(|v| run.stops.iter().all(|&w| w == v || convex(w))) {
            return true;
        }
        let meets = |bevel: &Surface| {
            run.edges.iter().map(|&e| body.edge(e)).any(|edge| {
                let curve = edge.curve.as_ref().expect("a picked edge has a curve");
                !curve_surface(curve, edge.range, bevel).ts.is_empty()
            })
        };
        let mut others = bevels.iter().enumerate().filter(|&(j, _)| j != k);
        others.all(|(_, bevel)| meets(bevel))
    })
}

/// Whether the bevels at corner `v` can run on past it until they meet; to a `point`, also where
/// another's edge ends before and nothing lies past its end.
pub(super) fn run_on(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    outlines: &[Outline],
    at: &[usize],
    v: VertexId,
    point: bool,
) -> Result<bool> {
    let bevels = bevels_at(sections, outlines, at)?;
    Ok(each_meets(body, picked, at, &bevels, point.then_some(v)))
}

/// [`super::find`] at a corner of three edges where a face is no plane. Each two's contact lines
/// cross on the face between them. They can cross twice, a line and a circle: at the corner is the
/// crossing nearest it. To a point the bevels run on past the corner, so each must meet the other
/// two's edges before those end; closed flat each stops short of it ([`stop`]).
pub(super) fn find(
    body: &Brep,
    picked: &[Picked],
    sections: &[Section],
    outlines: &[Outline],
    at: &[usize],
    v: VertexId,
    point: bool,
) -> Result<Option<Flat>> {
    let unsupported = |why: &str| Err(Error::Unsupported(format!("chamfers meeting at {why}")));
    let corner = body.vertex(v).point;
    let faces = faces_at(body, v);
    if at.len() != 3 || faces.len() != 3 {
        return unsupported("a corner of more than three edges beside a curved face");
    }
    let bevels = bevels_at(sections, outlines, at)?;
    let runs_past = !each_meets(body, picked, at, &bevels, None);
    let past_the_end = || unsupported("a corner where a bevel runs past the end of another's edge");
    if point && runs_past {
        return past_the_end();
    }
    // Each chamfer's contact line on a face.
    let size = crate::measure::loose_bbox(body).diagonal();
    let contact = |i: usize, k: usize| {
        let (s, o) = (&sections[i], &outlines[i]);
        let (dir, w) = o.reach[k];
        track(s, s.p + dir * w, end_index(body, picked[i].edge, v), size)
    };
    let mut crossings = Vec::new();
    for &f in &faces {
        let on: Vec<(usize, usize)> = (0..3)
            .filter_map(|j| Some((j, picked[at[j]].faces.iter().position(|&g| g == f)?)))
            .collect();
        let [(i, k), (j, l)] = on[..] else {
            return unsupported("a corner whose faces are not each between two chamfers");
        };
        let (curve, range) = contact(at[i], k);
        let (other, across) = contact(at[j], l);
        // Two rims' lines all but touch at a slight kink, so there they are crossed outright.
        let flat = |l: &Line, c: &Circle| l.dir.dot(c.frame.z).abs() <= tol::ANGULAR;
        let crossing = match (&curve, &other) {
            (Curve::Line(l), Curve::Circle(c)) | (Curve::Circle(c), Curve::Line(l))
                if flat(l, c) =>
            {
                line_crossing(l, c, corner)
            }
            (Curve::Circle(a), Curve::Circle(b)) => circles_crossing(a, b, corner),
            _ => curve_surface(&curve, range, &bevels[j])
                .ts
                .into_iter()
                .map(|t| curve.eval(t))
                .filter(|&p| {
                    other.eval(other.project(p, across.0, across.1)).dist(p) <= tol::LINEAR
                })
                .min_by(|a, b| a.dist(corner).total_cmp(&b.dist(corner))),
        };
        let Some(p) = crossing else {
            return unsupported("a corner whose contact lines do not cross on a face");
        };
        if matches!(boolean::face_domain(body, f).locate(p), Where::Outside) {
            if runs_past {
                return past_the_end();
            }
            return unsupported("a corner whose contact lines cross past the end of a face");
        }
        crossings.push((p, 3 - i - j, f));
    }
    if point {
        return Ok(None);
    }
    // A crossing the third bevel takes is no corner of what is left. Between planes the plane
    // through it would not meet the third one's edge. A cone is judged by the plane it touches at
    // the edge's end: run on past the corner it may take the crossing there, where it stops short.
    let kept = |&(p, k, _): &(Point3, usize, FaceId)| {
        let (i, o) = (at[k], &outlines[at[k]]);
        let end = end_index(body, picked[i].edge, v) == 1;
        let [a, b] = o
            .reach
            .map(|(dir, w)| sections[i].path.place(sections[i].p + dir * w, end));
        let normal = leaving(body, picked[i].edge, v).and_then(|d| (b - a).cross(d).unit());
        normal.is_some_and(|n| n.dot(p - a) * n.dot(corner - a).signum() < -tol::LINEAR)
    };
    if !crossings.iter().all(kept) {
        return unsupported("a corner where a bevel takes the crossing of two contact lines");
    }
    // The crossing across the corner's face from each bevel, and the face it lies on.
    crossings.sort_by_key(|&(_, k, _)| k);
    let on = [0, 1, 2].map(|k| crossings[k].2);
    let crossings = [0, 1, 2].map(|k| crossings[k].0);
    let centre = crossings.iter().fold(Point3::ZERO, |acc, &p| acc + p) * (1.0 / 3.0);
    let across = (crossings[1] - crossings[0]).cross(crossings[2] - crossings[0]);
    let normal = across
        .unit()
        .ok_or_else(|| Error::Numerical("a corner whose contact points fall on a line".into()))?;
    let normal = if normal.dot(corner - centre) < 0.0 {
        -normal
    } else {
        normal
    };
    let height = normal.dot(corner - centre);
    if height <= tol::LINEAR {
        return unsupported("a corner the plane of its contact points does not stand clear of");
    }
    let mut stops = Vec::new();
    let mut around = crossings.to_vec();
    around.push(corner);
    for (k, &i) in at.iter().enumerate() {
        let end = end_index(body, picked[i].edge, v);
        let (s, o) = (&sections[i], &outlines[i]);
        // The two crossings its face ends at, each with the section's point that runs through it,
        // and whether a point further along there is still on the face, and the other bevel's.
        let ends = [1, 2].map(|m| {
            let (m, other) = ((k + m) % 3, &bevels[(k + 3 - m) % 3]);
            let side = usize::from(picked[i].faces[0] != on[m]);
            let (dir, w) = o.reach[side];
            let taken = signed_distance(other, corner).signum();
            let shared = move |x: Point3, least: f64| {
                signed_distance(other, x) * taken >= least
                    && !matches!(boolean::face_domain(body, on[m]).locate(x), Where::Outside)
            };
            (crossings[m], s.p + dir * w, shared)
        });
        // By one share, two of a symmetric corner's bevels and their ends would all but meet in a
        // point.
        let share = 1.0 / (8 + 2 * k) as f64;
        let (stop, reached) = stop(s, end, &bevels[k], ends, (crossings[k], share), size)?;
        stops.push(stop);
        around.extend(reached);
    }
    let across = |p: &Point3| (*p - centre - normal * (*p - centre).dot(normal)).norm();
    Ok(Some(Flat {
        centre,
        normal,
        reach: around.iter().map(across).fold(0.0, f64::max),
        height,
        finish: Finish::Left {
            convex: sections[at[0]].convex,
            crossings: crossings.to_vec(),
        },
        past_end: false,
        bounds: Vec::new(),
        miters: vec![Vec::new(); 3],
        stops,
    }))
}

/// Where a bevel of [`find`] stops, at its edge's end `k`: on a plane along the line between
/// the two crossings its face ends at, `ends`, that leans from the corner's own plane toward the
/// vertex. What lies past the corner's plane goes with it, so the bevel may run on past that line,
/// and does by `share` of the way to the crossing it does not come to, `third`, for the corner's
/// plane to cut it clear of its end. But it stops short of the vertex, and on the line itself where
/// further on its contact lines leave what the other two bevels take, as at a slight kink they soon
/// do: however soon the other edges end, it takes nothing that is not theirs. With the stop, how far
/// out the corner's plane leaves the bevel, and where the stop meets the section's corners.
fn stop(
    s: &Section,
    k: usize,
    bevel: &Surface,
    ends: [(Point3, Vec2, impl Fn(Point3, f64) -> bool); 2],
    (third, share): (Point3, f64),
    size: f64,
) -> Result<(End, Vec<Point3>)> {
    let not_closed = || {
        let why = "chamfers meeting at a corner whose plane they do not close";
        Error::Unsupported(why.into())
    };
    let none = || Error::Numerical("a corner whose contact points fall on a line".into());
    let corner = s.path.place(s.p, k == 1);
    let (p, q) = (ends[0].0, ends[1].0);
    let along = (q - p).unit().ok_or_else(none)?;
    let square = |d: Vec3| d - along * d.dot(along);
    let width = square(third - p).norm();
    let inward = square(third - p).unit().ok_or_else(none)?;
    let up = square(corner - p).unit().ok_or_else(none)?;
    // Nearer the vertex than outward: half way between, a square corner's stops would stand all but
    // square to its edges, and cut a large cylinder all but along a circle.
    let keep = along.cross((up - inward * 0.5).unit().ok_or_else(none)?);
    let keep = if keep.dot(inward) > 0.0 { -keep } else { keep };
    // The corner's plane leaves a flat bevel on the straight line between the crossings, and a cone
    // on a curve to one side of it: back along the edge, or in among the three crossings, where it
    // must keep clear of the lines the other two leave on.
    let (mut within, mut out) = (0.0f64, (0.0f64, p));
    if !matches!(bevel, Surface::Plane(_)) {
        let foot = (third - p).dot(along) / p.dist(q);
        let taken = signed_distance(bevel, corner).signum();
        // How high a side of the triangle stands `f` along it, where it leans over the chord.
        let below = |f: f64, foot: f64| if foot > 0.0 { f / foot } else { f64::INFINITY };
        const SAMPLES: usize = 16;
        for f in (1..SAMPLES).map(|i| i as f64 / SAMPLES as f64) {
            let origin = p + (q - p) * f;
            let line = Curve::Line(Line {
                origin,
                dir: inward,
            });
            let ts = curve_surface(&line, (-size, size), bevel).ts;
            if ts.iter().any(|t| t.abs() <= tol::LINEAR) {
                continue;
            }
            if signed_distance(bevel, origin) * taken > 0.0 {
                let room = width * below(f, foot).min(below(1.0 - f, 1.0 - foot));
                let t = ts.into_iter().filter(|&t| t > 0.0).reduce(f64::min);
                within = within.max(t.filter(|&t| t < room).ok_or_else(not_closed)?);
            } else {
                let t = ts.into_iter().filter(|&t| t < 0.0).reduce(f64::max);
                let t = t.ok_or_else(not_closed)?;
                if t < out.0 {
                    out = (t, origin + inward * t);
                }
            }
        }
    }
    // How far ahead of the edge's end the point `q` of the section meets the plane, and where.
    let meets = |plane: &Surface, q: Vec2| {
        let (curve, range) = track(s, q, k, size);
        let ahead = |t: f64| match s.path {
            Path::Prism { .. } if k == 1 => -t,
            Path::Prism { .. } => t,
            Path::Ring { t0, span, .. } => {
                let turn = if k == 1 { t0 + span - t } else { t - t0 };
                ((turn + PI).rem_euclid(TAU) - PI) * s.p.x
            }
        };
        let hits = curve_surface(&curve, range, plane).ts.into_iter();
        hits.map(|t| (ahead(t), curve.eval(t)))
            .min_by(|a, b| a.0.abs().total_cmp(&b.0.abs()))
    };
    let least = 1.05 * within;
    let set_in = share * (width - least);
    let well_in = (0.05 * set_in).min(1e3 * tol::LINEAR);
    for (spare, clear) in [(set_in, well_in), (0.0, -tol::LINEAR)] {
        let origin = p + inward * (least + spare);
        let plane = Surface::Plane(Plane {
            frame: Frame::from_axis(origin, keep)?,
        });
        let at = [
            meets(&plane, s.p),
            meets(&plane, ends[0].1),
            meets(&plane, ends[1].1),
        ];
        let [Some(edge), Some(a), Some(b)] = at else {
            continue;
        };
        if edge.0 < 0.0 || !ends[0].2(a.1, clear) || !ends[1].2(b.1, clear) {
            continue;
        }
        let end = End::Corner {
            origin,
            keep,
            run: -1.25 * edge.0.min(a.0).min(b.0).min(0.0),
            back: edge.0.max(a.0).max(b.0),
        };
        return Ok((end, vec![out.1, edge.1, a.1, b.1]));
    }
    Err(not_closed())
}

/// Take off `out` what the bevels leave of it past the corner's plane, or fill what they leave open
/// there: `tool` is the box on the plane's far side.
pub(super) fn finish(out: &Brep, tool: &Brep, convex: bool, crossings: &[Point3]) -> Result<Brep> {
    if convex {
        let left = boolean::intersection(out, tool)?;
        boolean::difference(out, &past_plane(&left, crossings)?)
    } else {
        let left = boolean::difference(tool, out)?;
        boolean::union(out, &past_plane(&left, crossings)?)
    }
}

/// The solid of `left`, what the bevels leave in the box on the plane's far side, that has the
/// three `crossings` for corners. Where a wall bulges into the corner the plane can leave a bevel
/// between two of them, and none has all three; and one that reaches the box's other sides is not
/// closed by the bevels.
fn past_plane(left: &Brep, crossings: &[Point3]) -> Result<Brep> {
    let found = left.solid_ids().find_map(|s| {
        let part = boolean::solids_of(left, &[s]);
        let corner = |&p: &Point3| {
            part.vertex_ids()
                .any(|v| part.vertex(v).point.dist(p) <= tol::LINEAR)
        };
        crossings.iter().all(corner).then_some(part)
    });
    let bounded = |part: &Brep| {
        let mut names = part.face_ids().flat_map(|f| &part.face(f).names);
        !names.any(|n| n.feature == SIDE_MARK)
    };
    found.filter(bounded).ok_or_else(|| {
        Error::Unsupported("chamfers meeting at a corner whose plane they do not close".into())
    })
}
