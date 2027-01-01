//! Fillets of two parallel edges of a plane whose strips on it overlap: a ball too large to touch
//! the plane between them rolls on what is past them instead.
use super::*;

/// Such a fillet: the `picked` edges, two of which `o` names, and what the blend was called with.
pub(super) struct Narrow<'a> {
    pub ctx: &'a Ctx,
    pub body: &'a Brep,
    pub pairs: Pairs<'a>,
    pub skip: &'a Skip<'a>,
    pub picked: &'a [Picked],
    pub sections: &'a [Section],
    pub outlines: &'a [Outline],
    pub o: &'a Overlap,
    pub radius: f64,
    pub feature: &'a str,
    pub spines: &'a [Spine],
}

/// The two walls past the edges, for edges of one convexity.
struct Walls {
    /// The face between the edges.
    strip: FaceId,
    faces: [FaceId; 2],
    convex: bool,
    /// Midway along each edge, the way its wall leaves the strip and the wall's normal toward the
    /// ball.
    sides: [(Point3, Vec3, Vec3); 2],
    /// How far along each wall from its edge a ball that touches both walls touches it.
    reach: [f64; 2],
    /// The faces past the strip's ends.
    tips: Vec<Tip>,
}

struct Tip {
    face: FaceId,
    /// A point where it meets the strip, and its normal there.
    at: Point3,
    normal: Vec3,
    /// Whether it falls away from the strip or stands on it.
    falls: Option<bool>,
}

impl Narrow<'_> {
    /// Where one of the two edges is concave and the other convex the concave one is made first,
    /// and the convex one's ball rolls on over its round, as where such edges meet at a corner. Two
    /// of one convexity are one round.
    pub(super) fn fillet(&self) -> Result<Brep> {
        let [first, second] = self.o.edges.map(|i| self.sections[i].convex);
        if first == second {
            self.one_round()
        } else {
            self.concave_first()
        }
    }

    fn kind(&self) -> Kind {
        Kind::Fillet {
            radius: self.radius,
        }
    }

    fn pick(&self, body: &Brep) -> Result<Vec<Picked>> {
        pick_for(body, self.pairs, self.skip, false, self.kind())
    }

    fn make(&self, body: &Brep, picked: Vec<Picked>) -> Result<Brep> {
        if picked.is_empty() {
            return Ok(body.clone());
        }
        let (ctx, pairs, skip) = (self.ctx, self.pairs, self.skip);
        blend_picked(
            ctx,
            body,
            pairs,
            skip,
            picked,
            self.kind(),
            self.feature,
            self.spines,
        )
    }

    fn label(&self, f: FaceId) -> String {
        face_label(self.body, f)
    }

    fn says(&self, pk: &Picked, why: &str) -> String {
        let [a, b] = pk.faces.map(|f| self.label(f));
        format!("a fillet of the edge between faces {a} and {b}{why}")
    }

    fn unbuilt(&self, pk: &Picked, why: &str) -> Error {
        Error::Unsupported(self.says(pk, why))
    }

    fn concave_first(&self) -> Result<Brep> {
        if let Some([a, b]) = self.passing() {
            let [c, d] = self.picked[b].faces.map(|f| self.label(f));
            let why = format!(
                " whose ball passes that of the edge between faces {c} and {d} on a concave round \
                 between them"
            );
            return Err(self.unbuilt(&self.picked[a], &why));
        }
        let (outer, inner): (Vec<_>, Vec<_>) =
            (self.picked.iter().zip(self.sections)).partition(|(_, s)| s.convex);
        let out = self.make(self.body, inner.iter().map(|&(pk, _)| pk.clone()).collect())?;
        // Making them can make the others as well, whose edges are then gone too.
        let kind = Kind::Fillet {
            radius: self.radius,
        };
        let has = |body: &Brep, pk: &Picked| {
            let names: Vec<FaceName> = (pk.pairs.iter())
                .map(|&i| kind.face_name(self.feature, i))
                .collect();
            (body.face_ids()).any(|f| body.face(f).names.iter().any(|n| names.contains(n)))
        };
        let covered = outer.iter().find(|(pk, _)| {
            let made = has(&out, pk) && !has(self.body, pk);
            !made && carried(self.body, pk.edge, &out).is_none()
        });
        if let Some((pk, _)) = covered {
            return Err(self.unbuilt(pk, " that a concave round made with it covers or shortens"));
        }
        let rest = self.pick(&out)?;
        let n = usize::from(!self.sections[self.o.edges[0]].convex);
        let over = &self.picked[self.o.edges[n]];
        let others: Vec<Picked> = (rest.iter())
            .filter(|pk| pk.pairs != over.pairs)
            .cloned()
            .collect();
        let with = if others.is_empty() {
            ""
        } else {
            ", made with the other convex edges picked,"
        };
        let failed = |why: &str| {
            let why = format!("{with} run on over a concave round: {why}");
            self.says(over, &why)
        };
        self.make(&out, rest).map_err(|e| match e {
            Error::Canceled => e,
            // The input is at fault where the ball has no room on the wall, or where another edge
            // fails without this one. Otherwise the round is there and was not built.
            Error::InvalidInput(why) if self.passes_wall(n) => Error::InvalidInput(failed(&why)),
            Error::InvalidInput(why) => match self.make(&out, others) {
                Err(e @ (Error::InvalidInput(_) | Error::Canceled)) => e,
                _ => self.unbuilt(over, &format!("{with} run on over a concave round: {why}")),
            },
            e => Error::Unsupported(failed(&e.to_string())),
        })
    }

    /// Whether the ball of the convex edge `n` of the two, rolling on over the concave one's round,
    /// touches the wall past its end.
    fn passes_wall(&self, n: usize) -> bool {
        let (o, k) = (self.o, 1 - self.o.sides[n]);
        let (inner, over) = (o.edges[1 - n], o.edges[n]);
        let (p, along) = self.leaves(over, k);
        let wall = self.picked[over].faces[k];
        let past = span_along(self.body, wall, p, along).1 + tol::LINEAR;
        self.over_round(inner, o.sides[1 - n], over, k)
            .is_some_and(|(touch, _)| touch > past)
    }

    /// The point midway along picked edge `i`, and the way its face `k` leaves it there.
    fn leaves(&self, i: usize, k: usize) -> (Point3, Vec3) {
        let s = &self.sections[i];
        let (frame, m) = (s.path.frame(), s.m[k]);
        (s.path.place_along(s.p, 0.5), frame.x * m.x + frame.y * m.y)
    }

    /// How the ball of the convex edge `over` rolls on over the round of the concave edge `inner`,
    /// which leaves it on its face `side`: how far along the convex edge's face `k` the ball
    /// touches that, and the way from the round's axis to the ball's centre. The two balls touch
    /// each other, so their centres are two radii apart.
    fn over_round(&self, inner: usize, side: usize, over: usize, k: usize) -> Option<(f64, Vec3)> {
        let r = self.radius;
        let (q, inward) = self.leaves(inner, side);
        let (p, along) = self.leaves(over, k);
        let up = outward(self.body, self.picked[inner].faces[side], q);
        let out = outward(self.body, self.picked[over].faces[k], p);
        let from = p - out * r - (q + inward * self.outlines[inner].reach[side].1 + up * r);
        let axis = self.sections[inner].path.frame().z;
        let from = from - axis * from.dot(axis);
        let off = from.dot(along);
        let square = off * off - from.dot(from) + 4.0 * r * r;
        (square >= 0.0).then(|| {
            let touch = square.sqrt() - off;
            (touch, from + along * touch)
        })
    }

    /// Two convex edges on either side of a concave one whose balls both roll on over its round and
    /// pass each other there. Each would cut away what the other rolls on.
    fn passing(&self) -> Option<[usize; 2]> {
        let straight = |i: usize| matches!(self.sections[i].path, Path::Prism { .. });
        let flat = |f: FaceId| matches!(self.body.face(f).surface, Surface::Plane(_));
        // The convex edge past face `side` of the concave edge `inner` whose strip meets its own.
        let beside = |inner: usize, side: usize| {
            let strip = self.picked[inner].faces[side];
            let runs = self.sections[inner].path.frame().z;
            let (q, inward) = self.leaves(inner, side);
            (0..self.picked.len()).find_map(|over| {
                let l = self.picked[over].faces.iter().position(|&f| f == strip)?;
                let s = &self.sections[over];
                let near = straight(over)
                    && s.convex
                    && flat(self.picked[over].faces[1 - l])
                    && parallel(s.path.frame().z, runs);
                let apart = (self.leaves(over, l).0 - q).dot(inward);
                let strips = self.outlines[inner].reach[side].1 + self.outlines[over].reach[l].1;
                let (_, way) = (near && apart < strips - tol::LINEAR)
                    .then(|| self.over_round(inner, side, over, 1 - l))??;
                Some((over, way))
            })
        };
        (0..self.picked.len()).find_map(|inner| {
            let faces = self.picked[inner].faces;
            if self.sections[inner].convex || !straight(inner) || !faces.into_iter().all(flat) {
                return None;
            }
            let ((a, to_a), (b, to_b)) = (beside(inner, 0)?, beside(inner, 1)?);
            let q = self.leaves(inner, 0).0;
            let [up, on] = faces.map(|f| outward(self.body, f, q));
            (to_a.cross(to_b).dot(up.cross(on)) <= 0.0).then_some([a, b])
        })
    }

    /// A ball too large for the strip rolls on the walls past the edges and the strip goes, as if
    /// it had never been cut.
    fn one_round(&self) -> Result<Brep> {
        let w = self.walls()?;
        let crowded = [0, 1].map(|n| self.crowded(&w, n));
        for (n, crowded) in crowded.into_iter().enumerate() {
            self.check_wall(&w, n, crowded)?;
        }
        let crowded = crowded.contains(&true);
        let asked = self.pick(self.body)?;
        self.check_ends(&w, &asked)?;
        let finish = |out: Brep| {
            let rest = self.pick(&out)?;
            self.make(&out, rest)
        };
        // A concave edge the ball does not reach can be rounded after, its own ball against this
        // round. Where that does not come out it is made first instead, as beside one edge.
        if w.convex && [0, 1].into_iter().all(|n| self.short(&w, n)) && self.clear(&w) {
            let [a, b] = w.faces;
            let cut = shaped::fillet_faces(self.body, a, b, self.radius, self.feature);
            match cut.map(finish) {
                Ok(Err(e)) if !crowded || e == Error::Canceled => return Err(e),
                Ok(Ok(out)) => return Ok(out),
                _ => {}
            }
        }
        let beside = asked
            .iter()
            .filter(|pk| crowded && !pk.faces.contains(&w.strip));
        let out = self.without_strip(&w, &beside.collect::<Vec<_>>())?;
        if crowded { Ok(out) } else { finish(out) }
    }

    /// The walls, unless they close in on the side the ball is on, where no such ball fits between
    /// them.
    fn walls(&self) -> Result<Walls> {
        let (body, o, radius) = (self.body, self.o, self.radius);
        let [first, second] = o.edges.map(|i| &self.picked[i]);
        let strip = first.faces[o.sides[0]];
        let faces = [first.faces[1 - o.sides[0]], second.faces[1 - o.sides[1]]];
        let sides = [0, 1].map(|n| {
            let (s, k) = (&self.sections[o.edges[n]], 1 - o.sides[n]);
            let frame = s.path.frame();
            let world = |v: Vec2| frame.x * v.x + frame.y * v.y;
            let toward = if s.convex { -1.0 } else { 1.0 };
            (
                s.path.place_along(s.p, 0.5),
                world(s.m[k]),
                world(s.n[k]) * toward,
            )
        });
        if sides[0].1.dot(sides[1].2) <= tol::TANGENT {
            let ([a, b], under) = (faces.map(|f| self.label(f)), self.label(strip));
            return invalid(format!(
                "a fillet of radius {radius} whose ball does not fit between faces {a} and {b}, \
                 which close in away from face {under} between them"
            ));
        }
        let reach = [0, 1].map(|n| {
            let ((p, along, own), (q, _, other)) = (sides[n], sides[1 - n]);
            (radius * (1.0 - own.dot(other)) + other.dot(q - p)) / along.dot(other)
        });
        let mut tips = Vec::new();
        for &c in &body.lp(body.face(strip).loops[0]).coedges {
            let edge = body.coedge(c).edge;
            if edge != first.edge && edge != second.edge {
                let at = body.vertex(body.edge(edge).start).point;
                let uses = body.edge_uses(edge).iter().map(|&c| body.coedge_face(c));
                let falls = run::convex(body, c);
                let past = uses.filter(|&f| f != strip);
                tips.extend(past.map(|face| Tip {
                    face,
                    at,
                    normal: outward(body, face, at),
                    falls,
                }));
            }
        }
        Ok(Walls {
            strip,
            faces,
            convex: self.sections[o.edges[0]].convex,
            sides,
            reach,
            tips,
        })
    }

    /// The picked edges that run beside the two on wall `n`: whether each is convex, how far along
    /// the wall it is and how wide its own strip there.
    fn beside<'b>(&'b self, w: &'b Walls, n: usize) -> impl Iterator<Item = (bool, f64, f64)> + 'b {
        let (p, along, _) = w.sides[n];
        let runs = self.sections[self.o.edges[n]].path.frame().z;
        (0..self.picked.len()).filter_map(move |i| {
            let s = &self.sections[i];
            let off = (s.path.place_along(s.p, 0.5) - p).dot(along);
            let mut strips = self.picked[i].faces.iter().zip(&self.outlines[i].reach);
            let beside = !self.o.edges.contains(&i)
                && matches!(s.path, Path::Prism { .. })
                && parallel(s.path.frame().z, runs);
            let (_, &(_, width)) = strips.find(|&(&f, _)| beside && f == w.faces[n])?;
            Some((s.convex, off, width))
        })
    }

    /// Whether the round is to be made with another picked edge, beside it on wall `n`: a convex
    /// one where it runs on into that edge's strip, and a concave one always, since that edge may
    /// be one of two that make a wider round.
    fn crowded(&self, w: &Walls, n: usize) -> bool {
        self.beside(w, n)
            .any(|(_, off, width)| !w.convex || off - width < w.reach[n] - tol::LINEAR)
    }

    /// Whether the ball touches wall `n` short of every edge beside the two, and of the strip of
    /// every convex one.
    fn short(&self, w: &Walls, n: usize) -> bool {
        self.beside(w, n).all(|(convex, off, width)| {
            let end = if convex { off - width } else { off };
            w.reach[n] <= end + tol::LINEAR
        })
    }

    /// Refuses a round whose ball touches wall `n` past its end, or that runs over an edge of it.
    fn check_wall(&self, w: &Walls, n: usize, crowded: bool) -> Result<()> {
        let (body, wall, under) = (self.body, w.faces[n], self.label(w.strip));
        let ((p, along, _), reach) = (w.sides[n], w.reach[n]);
        if !crowded && reach > span_along(body, wall, p, along).1 + tol::LINEAR {
            return invalid(format!(
                "a fillet of radius {} whose ball rolls over face {under} and past the end of \
                 face {}",
                self.radius,
                self.label(wall)
            ));
        }
        let i = self.o.edges[n];
        let (pk, s) = (&self.picked[i], &self.sections[i]);
        // The round runs on to the faces past the strip's ends where they lean out.
        let between = |q: Point3| {
            let short = |tip: &Tip| {
                let off = (q - tip.at).dot(tip.normal);
                tip.falls
                    .is_some_and(|falls| if falls { off } else { -off } < -tol::LINEAR)
            };
            in_section(s, q).1 || w.tips.iter().all(short)
        };
        // Where the wall ends on the strip and on the faces past its ends, at the picked edge. One
        // edge's own convex round is made on over a notch from there too.
        let picks = body.edge(pk.edge);
        let ends = |c: CoedgeId| {
            let edge = body.coedge(c).edge;
            let on = |f: FaceId| f == w.strip || w.tips.iter().any(|t| t.face == f);
            let at = |v: VertexId| v == picks.start || v == picks.end;
            (at(body.edge(edge).start) || at(body.edge(edge).end))
                && (body
                    .edge_uses(edge)
                    .iter()
                    .any(|&u| on(body.coedge_face(u)))
                    || w.convex && run::convex(body, c) == Some(true))
        };
        let crossed = |&c: &CoedgeId| {
            let id = body.coedge(c).edge;
            let edge = body.edge(id);
            let Some(curve) = &edge.curve else {
                return false;
            };
            let (t0, t1) = edge.range;
            let samples = (0..=16).map(|i| t0 + (t1 - t0) * f64::from(i) / 16.0);
            !ends(c)
                && !self.picked.iter().any(|pk| pk.edge == id)
                && samples.chain(curve.extremes(along, t0, t1)).any(|t| {
                    let q = curve.eval(t);
                    between(q) && (q - p).dot(along) < reach - tol::LINEAR
                })
        };
        // As for one edge's own strip ([`check_width`]), a convex round is made on over an opening
        // inside the wall.
        let broken = body.face(wall).loops.iter().enumerate().any(|(i, &l)| {
            let coedges = &body.lp(l).coedges;
            let bends = |&c: &CoedgeId| run::convex(body, c) == Some(true);
            let opening = w.convex && i > 0 && coedges.iter().all(bends);
            !opening && coedges.iter().any(crossed)
        });
        if broken {
            let wall = self.label(wall);
            let why =
                format!(" in one round over face {under} that runs over an edge of face {wall}");
            return Err(self.unbuilt(pk, &why));
        }
        Ok(())
    }

    /// Refuses an edge picked along an end of the strip, which goes with it. The round has an edge
    /// there instead, which is rounded only as one that runs on from a picked edge between that end
    /// and a wall.
    fn check_ends(&self, w: &Walls, asked: &[Picked]) -> Result<()> {
        let left = asked.iter().find(|pk| {
            let end = pk.faces[usize::from(pk.faces[0] == w.strip)];
            let beside =
                |q: &Picked| q.faces.contains(&end) && w.faces.iter().any(|f| q.faces.contains(f));
            pk.faces.contains(&w.strip) && !w.faces.contains(&end) && !asked.iter().any(beside)
        });
        left.map_or(Ok(()), |pk| {
            let under = self.label(w.strip);
            Err(self.unbuilt(pk, &format!(" where one round takes face {under} away")))
        })
    }

    /// Whether the round can be cut straight through the body. The tool of
    /// [`shaped::fillet_faces`] runs through all of it, from where the ball touches the walls to the
    /// ball's radius out from them and past the corner they meet in. Nothing of the body may be
    /// there but what the round takes: what is between the walls, under the strip and its ends.
    fn clear(&self, w: &Walls) -> bool {
        let (body, r) = (self.body, self.radius);
        let [(p, along, own), (q, _, other)] = w.sides;
        let [a, b] = [0, 1].map(|n| w.sides[n].0 + w.sides[n].1 * w.reach[n]);
        let corner = p + along * (other.dot(q - p) / along.dot(other));
        let tool = [a, a - own * r, corner - (own + other) * r, b - other * r, b];
        let axis = self.sections[self.o.edges[0]].path.frame().z;
        // Each side of the tool, and the way out of the tool from it.
        let middle = (a + b + corner) / 3.0;
        let out = [0, 1, 2, 3, 4].map(|i| {
            let n = (tool[(i + 1) % 5] - tool[i]).cross(axis);
            let n = n / n.norm();
            (tool[i], if n.dot(middle - tool[i]) > 0.0 { -n } else { n })
        });
        // A plane along the round that keeps all of the tool on one side.
        let misses = |f: FaceId| {
            let Surface::Plane(plane) = &body.face(f).surface else {
                return false;
            };
            let (at, normal) = (plane.frame.origin, plane.frame.z);
            let off = tool.map(|v| (v - at).dot(normal));
            normal.dot(axis).abs() <= tol::ANGULAR
                && (off.iter().all(|&d| d <= tol::LINEAR) || off.iter().all(|&d| d >= -tol::LINEAR))
        };
        // A flat end is the bound itself of what lies past it.
        let bounds = |f: FaceId| {
            let flat = matches!(body.face(f).surface, Surface::Plane(_));
            flat && w.tips.iter().any(|t| t.face == f && t.falls == Some(true))
        };
        let within: Vec<(Point3, Vec3)> = (w.tips.iter().map(|t| (t.at, t.normal)))
            .chain([(p, outward(body, w.strip, p)), (p, -own), (q, -other)])
            .collect();
        let clear = |f: FaceId| {
            let span = |&(at, d): &(Point3, Vec3)| span_along(body, f, at, d);
            within.iter().all(|p| span(p).1 <= tol::LINEAR)
                || out.iter().any(|p| span(p).0 >= -tol::LINEAR)
                || misses(f)
                || bounds(f)
        };
        body.face_ids().all(|f| f == w.strip || clear(f))
    }

    /// The strip taken out, and the edge the walls then meet in filleted, together with the picked
    /// edges `beside` it.
    fn without_strip(&self, w: &Walls, beside: &[&Picked]) -> Result<Brep> {
        let (ctx, body, feature) = (self.ctx, self.body, self.feature);
        let under = self.label(w.strip);
        let first = &self.picked[self.o.edges[0]];
        let failed =
            |why: &str| self.unbuilt(first, &format!(" in one round over face {under}: {why}"));
        let bare =
            crate::edit::twins::delete_faces(ctx, body, &[w.strip]).map_err(|e| match e {
                Error::Canceled => e,
                e => failed(&e.to_string()),
            })?;
        let between = |&e: &EdgeId| {
            let on = |c: CoedgeId, wall: FaceId| {
                let surface = &bare.face(bare.coedge_face(c)).surface;
                boolean::same_domain(surface, &body.face(wall).surface)
            };
            let [a, b] = w.faces;
            matches!(*bare.edge_uses(e), [c, d]
                if on(c, a) && on(d, b) || on(c, b) && on(d, a))
        };
        let mut edges: Vec<EdgeId> = bare.edge_ids().filter(between).collect();
        if edges.len() != 1 || bare.face_count() + 1 != body.face_count() {
            return Err(failed("the faces beside it do not meet over it alone"));
        }
        for pk in beside {
            let left = remains(body, pk.edge, &bare)
                .and_then(|at| crate::measure::edge_at(&bare, at))
                .ok_or_else(|| self.unbuilt(pk, &format!(" beside one round over face {under}")))?;
            edges.push(left.0);
        }
        let kind = Kind::Fillet {
            radius: self.radius,
        };
        let own = format!("{feature}.over");
        let how = (self.pairs.2, self.pairs.3);
        let mut out = blend_edges(ctx, &bare, &edges, self.pairs.1, how, kind, &own)?;
        out.rename_faces(|n| {
            if n.feature != own {
                return vec![n.clone()];
            }
            match (0..edges.len()).find(|&i| *n == kind.face_name(&own, i)) {
                None => vec![FaceName::new(feature, n.face.clone())],
                Some(0) => vec![FaceName::new(feature, "round")],
                Some(i) => {
                    let names = beside[i - 1].pairs.iter();
                    names.map(|&i| kind.face_name(feature, i)).collect()
                }
            }
        });
        Ok(out)
    }
}
