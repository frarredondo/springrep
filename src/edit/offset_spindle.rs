//! Parallel patches of a convex body bounded by spheres and lemon-shaped
//! surfaces of revolution. A pole on a lemon opens out into a circular arc
//! on the ball at the vertex, rather than staying a single moved vertex.
use super::*;
use crate::{
    geom::{Circle, Sphere, Torus},
    math::Transform,
    sew::{Piece, Span},
    topo::VertexId,
};

fn unsupported() -> Error {
    Error::Unsupported("not a convex body of spherical and spindle patches".into())
}

fn arc(frame: Frame, radius: f64, a: f64, b: f64) -> Span {
    Span::new(Curve::Circle(Circle { frame, radius }), a, b)
}

fn sphere(o: Point3, r: f64, ring: &[Span]) -> Result<Surface> {
    let x = ring
        .iter()
        .fold(Vec3::ZERO, |s, e| {
            s + (e.curve.eval((e.t0 + e.t1) * 0.5) - o)
        })
        .unit()
        .ok_or_else(unsupported)?;
    Ok(Surface::Sphere(Sphere {
        frame: Frame::new(o, x.any_perpendicular(), x)?,
        radius: r,
    }))
}

pub(super) fn grow(ctx: &Ctx, s: &Brep, d: f64, feature: &str) -> Result<Brep> {
    if s.solid_ids().count() != 1
        || s.shell_ids().count() != 1
        || s.has_tolerances()
        || !s.face_ids().any(|f|matches!(&s.face(f).surface,Surface::Revolution(r) if matches!(r.curve,Curve::Circle(_))))
        || !s.face_ids().any(|f|matches!(s.face(f).surface,Surface::Sphere(_)))
        || !concave_edges_in(ctx, s)?.is_empty()
    {
        return Err(unsupported());
    }
    let mut pieces = Vec::new();
    let mut names = Vec::new();
    let mut add = |surface, ring, label| {
        pieces.push(Piece::bounded(surface, vec![ring], "patch"));
        names.push(label);
    };
    let mut caps: HashMap<VertexId, Vec<Span>> = HashMap::default();
    let mut sides = HashMap::default();
    for f in s.face_ids() {
        ctx.poll()?;
        let face = s.face(f);
        if face.reversed || face.loops.len() != 1 {
            return Err(unsupported());
        }
        let mut ring = Vec::new();
        let uses = &s.lp(face.loops[0]).coedges;
        let surface = match &face.surface {
            Surface::Sphere(b) => {
                let o = b.frame.origin;
                let k = d / b.radius;
                for &c in uses {
                    let co = s.coedge(c);
                    if edge_faces(s, co.edge).is_none_or(|(a, b)| a == b) {
                        continue;
                    }
                    let e = s.edge(co.edge);
                    let Some(Curve::Circle(circle)) = &e.curve else {
                        return Err(unsupported());
                    };
                    let (a, z) = e.range;
                    let frame = circle.frame.translated((circle.frame.origin - o) * k);
                    let span = arc(frame, circle.radius * (1. + k), a, z);
                    sides.insert((co.edge, f), span.clone());
                    ring.push(if co.reversed { reverse(span) } else { span });
                }
                sphere(o, b.radius + d, &ring)?
            }
            Surface::Revolution(rev) => {
                let mut rev = rev.clone();
                let Curve::Circle(circle) = &mut rev.curve else {
                    return Err(unsupported());
                };
                let offset = circle.frame.origin - rev.origin;
                let radial = offset - rev.axis * offset.dot(rev.axis);
                if uses.len() != 4
                    || circle.frame.z.dot(rev.axis).abs() > tol::ANGULAR
                    || circle.frame.z.dot(offset).abs() > tol::LINEAR
                    || radial.norm() >= circle.radius
                    || radial.norm() <= tol::LINEAR
                {
                    return Err(unsupported());
                }
                circle.radius += d;
                let mut poles = 0;
                for &c in uses {
                    let co = s.coedge(c);
                    let e = s.edge(co.edge);
                    let (a, b) = e.range;
                    let uv = s.coedge_uvs(c, &[a, b]);
                    let (p, q) = if co.reversed {
                        (uv[1], uv[0])
                    } else {
                        (uv[0], uv[1])
                    };
                    let span = if e.curve.is_none() {
                        poles += 1;
                        let x = circle.frame.origin + circle.frame.radial(p.y) * circle.radius;
                        let o = rev.origin + rev.axis * (x - rev.origin).dot(rev.axis);
                        let span = arc(Frame::new(o, rev.axis, x - o)?, x.dist(o), p.x, q.x);
                        caps.entry(e.start).or_default().push(span.clone());
                        span
                    } else {
                        // Only the short arc across the axis from its center
                        // generates a convex lemon. Its outward normal is
                        // the radial of the generating circle.
                        let mid = (p.y + q.y) * 0.5;
                        let n = circle.frame.radial(mid);
                        let rot = Transform::rotation(rev.origin, rev.axis, p.x);
                        if (p.x - q.x).abs() > tol::ANGULAR
                            || (p.y - q.y).abs() >= PI
                            || n.dot(radial) >= 0.
                            || face.surface.normal(p.x, mid).dot(rot.vector(n)) < 1. - tol::ANGULAR
                        {
                            return Err(unsupported());
                        }
                        arc(circle.frame.transformed(&rot), circle.radius, p.y, q.y)
                    };
                    ring.push(span);
                }
                if poles != 2 {
                    return Err(unsupported());
                }
                Surface::Revolution(rev)
            }
            _ => return Err(unsupported()),
        };
        add(surface, ring, face.names.clone());
    }
    // The two normals along a sharp circle turn together about its axis.
    // The strip between them is a torus; its end arcs complete the caps.
    for (i, id) in convex_edges_in(ctx, s)?.into_iter().enumerate() {
        let (f, g) = edge_faces(s, id).ok_or_else(unsupported)?;
        let e = s.edge(id);
        let Some(Curve::Circle(c)) = &e.curve else {
            return Err(unsupported());
        };
        let a = sides.get(&(id, f)).ok_or_else(unsupported)?;
        let b = sides.get(&(id, g)).ok_or_else(unsupported)?;
        let end = |t: f64| -> Result<Span> {
            let o = c.frame.origin + c.frame.radial(t) * c.radius;
            let x = a.curve.eval(t) - o;
            let y = b.curve.eval(t) - o;
            let z = x.cross(y);
            Ok(arc(Frame::new(o, z, x)?, d, 0., z.norm().atan2(x.dot(y))))
        };
        let left = end(e.range.0)?;
        let right = end(e.range.1)?;
        caps.entry(e.start).or_default().push(left.clone());
        caps.entry(e.end).or_default().push(right.clone());
        let strip = Surface::Torus(Torus {
            frame: c.frame,
            major: c.radius,
            minor: d,
        });
        add(
            strip,
            vec![a.clone(), right, reverse(b.clone()), reverse(left)],
            [FaceName::new(feature, format!("round_{i}"))]
                .into_iter()
                .collect(),
        );
    }
    for v in s.vertex_ids() {
        let Some(mut spans) = caps.remove(&v) else {
            continue;
        };
        // A seam can split a sharp edge in two, with coincident end arcs.
        if spans.len() == 2
            && spans[0]
                .curve
                .eval((spans[0].t0 + spans[0].t1) * 0.5)
                .dist(spans[1].curve.eval((spans[1].t0 + spans[1].t1) * 0.5))
                < tol::LINEAR
        {
            continue;
        }
        let mut ring = vec![spans.pop().unwrap()];
        while !spans.is_empty() {
            let p = ring.last().unwrap().end();
            let i = spans
                .iter()
                .position(|x| p.dist(x.start()).min(p.dist(x.end())) < tol::LINEAR)
                .ok_or_else(unsupported)?;
            let x = spans.remove(i);
            ring.push(if p.dist(x.start()) < tol::LINEAR {
                x
            } else {
                reverse(x)
            });
        }
        add(
            sphere(s.vertex(v).point, d, &ring)?,
            ring,
            [FaceName::new(feature, "corner")].into_iter().collect(),
        );
    }
    crate::sew::sew_in(ctx, &pieces, tol::LINEAR, |i| names[i].clone())
}

fn reverse(s: Span) -> Span {
    Span::new(s.curve, s.t1, s.t0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::primitive;

    #[test]
    fn growing_a_meissner_body_opens_its_spindle_poles() {
        // Three vectors of length w meeting at 60 degrees.
        let w = 10.;
        let corners = [
            Vec3::X * w,
            Vec3::new(5., 75_f64.sqrt(), 0.),
            Vec3::new(5., (25_f64 / 3.).sqrt(), (200_f64 / 3.).sqrt()),
        ];
        let ball = |o| primitive::sphere(&Frame::WORLD.translated(o), w, "ball").unwrap();
        let mut body = ball(Vec3::ZERO);
        for p in corners {
            body = boolean::intersection(&body, &ball(p)).unwrap();
        }
        // Round the three edges from the origin. In the wedge opposite
        // the other two vertices, keep the circular arc through both ends.
        let angle = (1_f64 / 3.).acos();
        for i in 0..3 {
            let axis = corners[i] / w;
            let o = corners[i] * 0.5;
            let a = o - corners[(i + 1) % 3];
            let b = o - corners[(i + 2) % 3];
            let x = if a.cross(b).dot(axis) > 0. { a } else { b };
            let plane = Frame::new(o, x.cross(axis), x).unwrap();
            let p = Vec2::new(0., -5.);
            let q = Vec2::new(15., -5.);
            let r = Vec2::new(15., 5.);
            let profile = Profile::outline(vec![
                NamedSegment::line(p, q, "base"),
                NamedSegment::line(q, r, "side"),
                NamedSegment::line(r, Vec2::new(0., 5.), "top"),
                NamedSegment::arc(Vec2::new(-75_f64.sqrt(), 0.), w, PI / 6., -PI / 3., "arc"),
            ]);
            let tool = revolve(&profile, &plane, o, axis, angle, "cut").unwrap();
            body = boolean::difference(&body, &tool).unwrap();
        }
        // Steiner's formula: integrated mean curvature is 2π times
        // mean width, here the same width in every direction.
        let area = measure::area(&body);
        let volume = measure::volume(&body);
        for d in [0.5, 1.] {
            let out = offset(&body, d, "grow").unwrap();
            assert!((measure::area(&out) - area - 4. * PI * d * (w + d)).abs() < 1e-6);
            assert!(
                (measure::volume(&out)
                    - volume
                    - area * d
                    - TAU * w * d * d
                    - 4. * PI * d.powi(3) / 3.)
                    .abs()
                    < 1e-6
            );
        }
    }
}
