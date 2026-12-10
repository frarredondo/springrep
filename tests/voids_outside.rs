//! A solid written with voids that are not voids: bodies outside its outer shell, as some files
//! write a compound of bodies. Its shells bound no solid, so the read refuses it.

use springrep::{Error, step};

/// Two cubes of 10 mm side by side, sharing the face x = 10, written as one `BREP_WITH_VOIDS` whose
/// outer shell is the first and whose one void is the second. A void lies inside its outer shell
/// (ISO 10303-42), so these shells bound no solid. The read refuses the solid, naming the void,
/// rather than read the void as a body of its own and add the material the file takes away; read
/// as one part, the file is an error.
#[test]
fn a_void_touching_the_outside_of_its_outer_shell_is_refused() {
    let text = include_bytes!("fixtures/void-outside-touching.step");
    let import = step::read(text, "imp").unwrap();
    assert_eq!(import.brep.solid_ids().count(), 0);
    assert_eq!(import.rejected.len(), 1, "{:?}", import.rejected);
    let why = &import.rejected[0];
    assert!(why.starts_with("#300: "), "{why}");
    assert!(
        why.contains("void shell #299 lies outside the outer shell"),
        "{why}"
    );
    assert!(matches!(
        step::read_part(text, "imp"),
        Err(Error::InvalidResult(_))
    ));
}
