//! Named fillets for tests whose figures include the swept patch at an upright.
use springrep::{
    Result,
    blend::{CornerOther, EdgeName, Edges, FilletOptions, Radius, fillet_with},
    topo::Brep,
};

pub fn swept(body: &Brep, pairs: &[(&str, &str)], r: f64, feature: &str) -> Result<Brep> {
    let names: Vec<_> = pairs
        .iter()
        .map(|&(a, b)| EdgeName { a, b, exact: false })
        .collect();
    let options = FilletOptions::default().corner_other(CornerOther::Sweep);
    fillet_with(
        body,
        Edges::Names(&names),
        Radius::Constant(r),
        &options,
        feature,
    )
}
