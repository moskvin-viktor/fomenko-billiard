//! The rotation axis (`src/rotation.rs`): its half-periods agree with the torus
//! map's quadrature, and every periodic level it finds really is periodic —
//! orbits traced by the billiard itself close after the predicted number of
//! bounces (Poncelet), and not on the neighbouring regular levels.

use billiards::confocal::ConfocalStructure;
use billiards::presets::all_presets;
use billiards::rotation::{self, PeriodicLevel};
use billiards::torus::{ConfocalParams, Libration, Oval};

/// Presets whose levels are tori, with their structure.
fn torus_presets() -> Vec<(&'static str, billiards::domain::Domain, ConfocalStructure)> {
    all_presets()
        .into_iter()
        .filter(|p| p.is_confocal)
        .filter_map(|p| {
            let s = ConfocalStructure::of_domain(&p.domain)?;
            rotation::supported(&s).then_some((p.label, p.domain, s))
        })
        .collect()
}

/// Distance between the first wall hit and the hit `n` bounces later, for
/// orbits started all along the caustic, sorted. Orbits that run into a corner
/// of the table (singular, a measure-zero set) are left out.
fn closure_gaps(domain: &billiards::domain::Domain, lam: f32, n: usize) -> Vec<f32> {
    let mut gaps: Vec<f32> = billiards::dense_caustic_starts(domain, lam, 9)
        .iter()
        .filter_map(|&(p, v)| {
            let segs = domain.trace(p, v, n + 1);
            (segs.len() == n + 1).then(|| (segs[n].1 - segs[0].1).length())
        })
        .collect();
    gaps.sort_by(f32::total_cmp);
    gaps
}

/// The gap most orbits of the level stay within (the 80th percentile), so a
/// stray orbit grazing a corner does not decide the test.
fn typical_gap(domain: &billiards::domain::Domain, lam: f32, n: usize) -> Option<f32> {
    let g = closure_gaps(domain, lam, n);
    (g.len() >= 4).then(|| g[(g.len() * 4) / 5 - 1])
}

#[test]
fn half_periods_match_the_torus_quadrature() {
    let cf = ConfocalParams::standard();
    let (a, b) = (cf.a as f64, cf.b as f64);
    for lc in [0.3f32, 0.7, 0.95, 1.2, 2.0, 2.9, 3.6] {
        for (beta, wall) in [(Some(2.5f32), 0.0f32), (None, 0.0)] {
            let ovals = [Oval::lambda1(&cf, lc, wall), Oval::lambda2(&cf, lc, beta)];
            for o in ovals.into_iter().flatten() {
                let at = |e: billiards::torus::End| match e {
                    billiards::torus::End::Turn(_) => lc as f64,
                    e => e.lambda() as f64,
                };
                let ours = rotation::half_period(at(o.lo()), at(o.hi()), o.lo().is_root(), [a, b, lc as f64]);
                let theirs = Libration::new(&o, 4096).w_full as f64;
                assert!(
                    (ours - theirs).abs() < 2e-4 * theirs,
                    "Λ = {lc}, {o:?}: {ours} vs {theirs}"
                );
            }
        }
    }
}

#[test]
fn every_torus_preset_has_periodic_levels() {
    for (label, _, s) in torus_presets() {
        let levels = rotation::periodic_levels(&s, 12);
        assert!(levels.len() >= 5, "{label}: only {} periodic levels", levels.len());
        for l in &levels {
            let r = rotation::rotation(&s, l.lam as f64).unwrap();
            assert!(
                (r.rho() - l.p as f64 / l.q as f64).abs() < 1e-4 * r.rho().max(1.0),
                "{label}: {l:?} has ρ = {}",
                r.rho()
            );
        }
    }
}

/// The billiard itself closes after the predicted number of bounces.
#[test]
fn periodic_levels_close() {
    let mut checked = 0;
    for (label, domain, s) in torus_presets() {
        let levels: Vec<PeriodicLevel> = rotation::periodic_levels(&s, 12);
        for l in levels.iter().filter(|l| l.bounces >= 2 && l.bounces <= 16) {
            let Some(gap) = typical_gap(&domain, l.lam, l.bounces as usize) else {
                continue; // too close to the separatrix to sample
            };
            assert!(gap < 1e-3, "{label}: {l:?} misses closing by {gap}");
            checked += 1;
        }
    }
    assert!(checked >= 60, "only {checked} periodic levels checked");
}

/// …and just off the level the same orbits miss by far more, so the closure
/// above is not an accident of the geometry.
#[test]
fn neighbouring_levels_do_not_close() {
    for (label, domain, s) in torus_presets() {
        for l in rotation::periodic_levels(&s, 8).iter().filter(|l| l.bounces >= 2 && l.bounces <= 16) {
            let n = l.bounces as usize;
            let Some(on) = typical_gap(&domain, l.lam, n) else { continue };
            let near = [l.lam - 0.02, l.lam + 0.02]
                .into_iter()
                .filter(|&x| rotation::rotation(&s, x as f64).is_some())
                .filter_map(|x| typical_gap(&domain, x, n))
                .fold(0.0, f32::max);
            assert!(
                near > 100.0 * on.max(1e-6),
                "{label}: {l:?} closes about as well 0.02 away ({near} vs {on})"
            );
        }
    }
}

/// Ellipse: the Poncelet triangle, square and pentagon on the elliptic side
/// (`p` bounces, one turn around). The square's caustic is known in closed
/// form: `x²/(a−Λ) + y²/(b−Λ) = 1` with `Λ = ab/(a + b)`.
#[test]
fn ellipse_has_poncelet_triangle_and_square() {
    let (_, _, s) = torus_presets()
        .into_iter()
        .find(|(_, _, s)| s.is_full_ellipse)
        .expect("ellipse preset");
    let levels = rotation::periodic_levels(&s, 12);
    let b = s.cf.b;
    for (p, q) in [(3, 1), (4, 1), (5, 1)] {
        let l = levels
            .iter()
            .find(|l| (l.p, l.q) == (p, q) && l.lam < b)
            .unwrap_or_else(|| panic!("no {p}:{q} level: {levels:?}"));
        assert_eq!(l.bounces, p, "{l:?}");
    }
    let (a, b) = (s.cf.a, s.cf.b);
    let square = levels.iter().find(|l| (l.p, l.q) == (4, 1)).unwrap();
    assert!((square.lam - a * b / (a + b)).abs() < 1e-4, "{square:?}");
}
