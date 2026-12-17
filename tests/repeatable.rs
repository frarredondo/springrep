//! The same input gives the same output, to the byte, in every process and every time within one.
//!
//! Each case below grows, thickens or shells a solid and writes the result as STEP. The kernel's
//! maps are hashed with the same keys in every process, so the order it builds a result's
//! vertices, edges and loops in, which candidate wins a tie, and the order a sum is added in are
//! the same in every run; a map seeded afresh in each process, or each map, would let them change
//! from one run to the next. One process cannot show that, so the test runs itself again in child
//! processes and compares what each wrote.

use springrep::{
    Result, boolean, edit,
    edit::Wall,
    math::{Frame, Vec3},
    primitive, step,
    topo::{Brep, FaceId, FaceName},
};

/// The frame of the world's axes moved to `(x, y, z)`.
fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Vec3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

/// The faces of `b` named `feature.face` for each of `faces`.
fn faces(b: &Brep, feature: &str, faces: &[&str]) -> Vec<FaceId> {
    faces
        .iter()
        .map(|&face| {
            let name = FaceName::new(feature, face);
            b.face_ids()
                .find(|&f| b.face(f).names.contains(&name))
                .unwrap()
        })
        .collect()
}

/// The block from the origin to `(x, y, z)`, its faces `feature.start` (z = 0), `feature.end`, and
/// `feature.u_min`, `u_max`, `v_min`, `v_max` round its sides.
fn block(x: f64, y: f64, z: f64, feature: &str) -> Brep {
    primitive::block(&at(0.0, 0.0, 0.0), Vec3::new(x, y, z), feature).unwrap()
}

/// The points outside the block from the origin to `(x, y, z)` within 1 of it and below the plane
/// of its top: the block grown by 1, cut off at its top's plane, less the block.
fn rounded_tray(x: f64, y: f64, z: f64) -> Result<Brep> {
    let b = block(x, y, z, "b");
    let grown = edit::offset(&b, 1.0, "grown")?;
    let above = boolean::half_space(&grown, Vec3::new(0.0, 0.0, z), Vec3::Z)?;
    boolean::difference(&boolean::difference(&grown, &above)?, &b)
}

/// The plate from (−10, −10, 0) to (10, 10, 4) with a hole of radius 3 through it along z.
fn drilled() -> Result<Brep> {
    let plate = primitive::block(&at(-10.0, -10.0, 0.0), Vec3::new(20.0, 20.0, 4.0), "plate")?;
    let drill = primitive::cylinder(&at(0.0, 0.0, -1.0), 3.0, 6.0, "hole")?;
    boolean::difference(&plate, &drill)
}

/// How a case builds its solid.
type Build = Box<dyn Fn() -> Result<Brep>>;

const TRAY: [&str; 5] = ["start", "u_min", "u_max", "v_min", "v_max"];

/// Each case's name and what it built, written as STEP, or the error it gave.
fn cases() -> Vec<(&'static str, String)> {
    let cases: Vec<(&str, Build)> = vec![
        (
            "tray grown and rounded",
            Box::new(|| rounded_tray(10.0, 10.0, 10.0)),
        ),
        (
            "box shelled out, rounded",
            Box::new(|| rounded_tray(10.0, 8.0, 6.0)),
        ),
        (
            "cube grown",
            Box::new(|| edit::offset(&block(10.0, 10.0, 10.0, "b"), 1.0, "grown")),
        ),
        (
            "cylinder grown",
            Box::new(|| {
                let c = primitive::cylinder(&at(0.0, 0.0, 0.0), 3.0, 6.0, "c")?;
                edit::offset(&c, 1.0, "grown")
            }),
        ),
        (
            "drilled plate grown",
            Box::new(|| edit::offset(&drilled()?, 1.0, "grown")),
        ),
        (
            "drilled plate shrunk",
            Box::new(|| edit::offset(&drilled()?, -0.5, "shrunk")),
        ),
        (
            "open box thickened out",
            Box::new(|| {
                let b = block(10.0, 10.0, 10.0, "b");
                edit::thicken(&b, &faces(&b, "b", &TRAY), 1.0)
            }),
        ),
        (
            "open box thickened in",
            Box::new(|| {
                let b = block(10.0, 10.0, 10.0, "b");
                edit::thicken(&b, &faces(&b, "b", &TRAY), -1.0)
            }),
        ),
        (
            "box shelled in, open at its top",
            Box::new(|| {
                let b = block(10.0, 8.0, 6.0, "b");
                edit::shell(&b, &faces(&b, "b", &["end"]), 1.0, Wall::Inward, "shell")
            }),
        ),
        (
            "box shelled out, open at its top",
            Box::new(|| {
                let b = block(10.0, 8.0, 6.0, "b");
                edit::shell(&b, &faces(&b, "b", &["end"]), 1.0, Wall::Outward, "shell")
            }),
        ),
        (
            "drilled plate shelled in, open at its top",
            Box::new(|| {
                let b = drilled()?;
                edit::shell(
                    &b,
                    &faces(&b, "plate", &["end"]),
                    0.5,
                    Wall::Inward,
                    "shell",
                )
            }),
        ),
    ];
    cases
        .into_iter()
        .map(|(name, build)| {
            let out = build().and_then(|b| step::write(&b, name));
            (name, out.unwrap_or_else(|e| format!("error: {e}")))
        })
        .collect()
}

#[test]
fn each_case_writes_the_same_file_twice_in_one_process() {
    let (first, second) = (cases(), cases());
    for ((name, a), (_, b)) in first.iter().zip(&second) {
        assert!(!a.starts_with("error"), "{name}: {a}");
        assert!(a == b, "{name} wrote another file the second time");
    }
}

// A WebAssembly host runs no other process.
#[cfg(not(target_family = "wasm"))]
#[test]
fn each_case_writes_the_same_file_in_every_process() {
    const TEST: &str = "each_case_writes_the_same_file_in_every_process";
    // The child prints its output between these markers.
    const BEGIN: &str = "<<< springrep repeatable: begin >>>";
    const END: &str = "<<< springrep repeatable: end >>>";
    const CHILD: &str = "SPRINGREP_REPEATABLE_CHILD";

    let written = |cases: &[(&str, String)]| {
        cases
            .iter()
            .map(|(name, step)| format!("{name}\n{step}\n"))
            .collect::<String>()
    };
    if std::env::var_os(CHILD).is_some() {
        println!("{BEGIN}\n{}{END}", written(&cases()));
        return;
    }
    let here = cases();
    for (name, step) in &here {
        assert!(!step.starts_with("error"), "{name}: {step}");
    }
    let want = written(&here);
    let exe = std::env::current_exe().unwrap();
    for run in 0..5 {
        let out = std::process::Command::new(&exe)
            .args(["--exact", TEST, "--nocapture", "--test-threads=1"])
            .env(CHILD, "1")
            .output()
            .unwrap();
        assert!(out.status.success(), "run {run}: {out:?}");
        let stdout = String::from_utf8(out.stdout).unwrap();
        let got = stdout
            .split_once(&format!("{BEGIN}\n"))
            .and_then(|(_, rest)| rest.split_once(END))
            .map(|(got, _)| got)
            .unwrap_or_else(|| panic!("run {run} printed no result: {stdout}"));
        if got != want {
            let differ: Vec<&str> = here
                .iter()
                .filter(|(name, step)| !got.contains(&format!("{name}\n{step}\n")))
                .map(|(name, _)| *name)
                .collect();
            panic!("run {run} wrote other files for {differ:?}");
        }
    }
}
