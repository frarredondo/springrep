//! A block 18 × 38 × 11 with a notch 3.5 wide, 6 long and 3 deep out of its top at the x = 18 side,
//! chamfered `d` along the notch's floor edge at y = 11.5, the upright above that edge's end and
//! the top rim on from the upright, all picked together.
//!
//! The floor's bevel fills first and covers the upright up to 8 + d, and the rim's and the
//! upright's bevels take off what is left. Up to d = 1 the upright's bevel ends on the plane of
//! the floor's, and the rim's and the upright's meet at their own ends. The volume then changes by
//! the floor's fill, 3.5 · d²/2, less the rim's bevel, 26.5 · d²/2, less the upright's above the
//! floor's plane, (3 − d) · d²/2 − d³/6, plus the corner the rim's and the upright's share, d³/3:
//! d³ − 13d² in all.
//!
//! At 2 the upright left is shorter than the rim's bevel is wide. The rim's bevel, stopped on the
//! old wall's plane, bares the side of the floor's fill there, and a sharp edge is left on the
//! picked upright.

use springrep::{
    Error,
    blend::chamfer_edges,
    boolean::difference,
    check::check,
    math::{Frame, Vec3},
    measure::{edge_at, volume},
    primitive::block,
    rays::Rays,
    topo::Brep,
};

const FLOOR: Vec3 = Vec3::new(16., 11.5, 8.);
const RIM: Vec3 = Vec3::new(18., 25., 11.);
const UPRIGHT: Vec3 = Vec3::new(18., 11.5, 9.5);

fn notched() -> Brep {
    let base = block(&Frame::WORLD, Vec3::new(18., 38., 11.), "b").unwrap();
    let cut = Frame::WORLD.translated(Vec3::new(14.5, 5.5, 8.));
    difference(&base, &block(&cut, Vec3::new(4., 6., 5.), "n").unwrap()).unwrap()
}

fn chamfered(b: &Brep, d: f64) -> springrep::Result<Brep> {
    let edges = [FLOOR, RIM, UPRIGHT].map(|p| edge_at(b, p).unwrap().0);
    chamfer_edges(b, &edges, d, "c")
}

#[test]
fn the_three_bevels_take_their_closed_form_where_the_upright_outlasts_the_rim_bevel() {
    let b = notched();
    for d in [0.5, 1.] {
        let out = chamfered(&b, d).unwrap();
        assert!(check(&out).is_empty(), "{d}: {:?}", check(&out));
        let (got, want) = (volume(&out) - volume(&b), d * d * d - 13. * d * d);
        assert!((got - want).abs() < 1e-9, "{d}: {got} against {want}");
        assert!(edge_at(&out, UPRIGHT).unwrap().1 > 1e-3, "{d}");
        let rays = Rays::new(&out).unwrap();
        let sides = [11.55, 11.45].map(|y| rays.holds(Vec3::new(17.95, y, 9.5)));
        assert_eq!(sides, [Some(false); 2], "{d}");
    }
}

#[test]
fn a_rim_bevel_wider_than_the_upright_left_above_the_floor_fill_is_refused() {
    let b = notched();
    for d in [1.75, 2., 2.5] {
        match chamfered(&b, d) {
            Err(Error::Unsupported(_)) => {}
            Ok(out) => {
                let sharp = edge_at(&out, UPRIGHT).unwrap().1;
                panic!("{d}: built, {sharp} from the picked upright")
            }
            Err(e) => panic!("{d}: {e}"),
        }
    }
}
