//! A sheet lofted between runs of spans.

use super::swept::finish;
use crate::{Error, Result, error::invalid, loft::run_sides, sew::Span, tol, topo::Brep};

/// Lofts a sheet through `runs`, ruled or smooth as [`crate::loft::loft`] builds its sides; through
/// two runs smooth is ruled. Each run is spans end to end, closed where the last ends at the
/// first's start, and all are open or all closed. Runs pair span to span from their first span,
/// and span `i` gives face `i`, named `feature.side`; runs of different counts are
/// [`Error::Unsupported`].
///
/// Each span is followed as given, from `t0` to `t1`, and nothing is turned or rotated: the caller
/// orders the runs alike and picks each closed run's start. Each face fronts along its run's
/// direction crossed with the direction across the runs, so a closed run counter-clockwise about
/// the loft direction fronts outward. Runs that pair up so the sides cross themselves fail
/// [`crate::check::check_sheet`] and are [`Error::InvalidResult`].
pub fn loft(runs: &[&[Span]], ruled: bool, feature: &str) -> Result<Brep> {
    if runs.len() < 2 {
        return invalid("a loft needs at least two runs");
    }
    let mut closed = None;
    for (r, run) in runs.iter().enumerate() {
        let (Some(first), Some(last)) = (run.first(), run.last()) else {
            return invalid(format!("a loft's run {r} has no spans"));
        };
        if let Some(i) = run.iter().position(|s| !followable(s)) {
            return invalid(format!(
                "a loft's run {r} has span {i} off its curve, not finite or within the tolerance"
            ));
        }
        for (i, pair) in run.windows(2).enumerate() {
            let gap = pair[0].end().dist(pair[1].start());
            if !gap.is_finite() || gap > tol::LINEAR {
                return invalid(format!(
                    "a loft's run {r} is open by {gap:.1e} mm after its span {i}"
                ));
            }
        }
        let shut = last.end().dist(first.start()) <= tol::LINEAR;
        if closed.is_some_and(|c| c != shut) {
            return invalid("a loft's runs must be all open or all closed");
        }
        closed = Some(shut);
    }
    if runs.iter().any(|run| run.len() != runs[0].len()) {
        return Err(Error::Unsupported(
            "a loft between runs of different span counts".into(),
        ));
    }
    let mut b = Brep::new();
    let faces = run_sides(&mut b, runs, closed == Some(true), ruled, feature)?;
    finish(b, &faces)
}

/// Whether `s` is a finite stretch of its curve longer than the tolerance: at most once round a
/// periodic curve, and within the domain of any other.
fn followable(s: &Span) -> bool {
    let (lo, hi) = (s.t0.min(s.t1), s.t0.max(s.t1));
    if !(lo.is_finite() && hi.is_finite()) {
        return false;
    }
    let on_curve = match s.curve.period() {
        Some(period) => hi - lo <= period * (1.0 + tol::ANGULAR),
        None => {
            let (a, z) = s.curve.domain();
            a <= lo && hi <= z
        }
    };
    on_curve
        && s.samples(8)
            .windows(2)
            .map(|w| w[0].dist(w[1]))
            .sum::<f64>()
            > tol::LINEAR
}
