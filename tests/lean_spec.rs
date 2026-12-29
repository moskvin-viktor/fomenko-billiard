//! The real implementation vs the Lean specification in `lean/BilliardSpec`.
//!
//! Each test names the Lean theorem it checks. The theorems are proved over ℝ;
//! these tests check that the `f32` code obeys the same statements on many
//! pseudo-random inputs (and, for the genus, on vectors the Lean executable
//! computed — `lean/vectors/genus.txt`).
//!
//! See `lean/README.md` for the full theorem ↔ code ↔ test table.

mod common;

use billiards::domain::{self, Segment};
use billiards::generated::spec;
use billiards::quadratic::{confocal, ConfocalQuadric};
use billiards::torus::{self, ConfocalParams, PhaseSample};
use macroquad::prelude::*;

/// Small deterministic PRNG (xorshift64*), so failures are reproducible.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed.max(1))
    }
    fn next_u64(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    /// Uniform in `[lo, hi)`.
    fn range(&mut self, lo: f32, hi: f32) -> f32 {
        let u = (self.next_u64() >> 40) as f32 / (1u64 << 24) as f32;
        lo + (hi - lo) * u
    }
}

const N: usize = 2000;

fn cf() -> ConfocalParams {
    ConfocalParams::standard()
}

/// `F = b·vx² + a·vy² − L²` — generated from `BilliardSpec.F`.
fn spec_f(cf: ConfocalParams, p: Vec2, v: Vec2) -> f64 {
    spec::f(
        cf.a as f64,
        cf.b as f64,
        p.x as f64,
        p.y as f64,
        v.x as f64,
        v.y as f64,
    )
}

/// `Λ = F / |v|²` — `BilliardSpec.caustic`.
fn spec_caustic(cf: ConfocalParams, p: Vec2, v: Vec2) -> f64 {
    spec_f(cf, p, v) / spec::energy(v.x as f64, v.y as f64)
}

// ---------------------------------------------------------------------------
// BilliardSpec/Confocal.lean
// ---------------------------------------------------------------------------
mod confocal_spec {
    use super::*;

    /// `Q_along_ray`: the coefficients `intersect_roots` solves are those of
    /// `t ↦ Q(p + t·d)`, so every root it returns lies on the quadric.
    #[test]
    fn q_along_ray_roots_lie_on_quadric() {
        let mut rng = Rng::new(1);
        let mut hits = 0;
        for _ in 0..N {
            let q = confocal(cf(), rng.range(-2.0, 3.9));
            let p = vec2(rng.range(-1.5, 1.5), rng.range(-0.8, 0.8));
            let ang = rng.range(0.0, std::f32::consts::TAU);
            let d = vec2(ang.cos(), ang.sin());
            let (r1, r2) = q.intersect_roots(p, d);
            for t in [r1, r2].into_iter().flatten() {
                let hit = p + d * t;
                // Relative to the size of Q's terms: far roots of a nearly
                // asymptotic ray are only f32-accurate relative to |hit|².
                let scale = (q.b_param - q.lambda).abs() * hit.x * hit.x
                    + (q.a_param - q.lambda).abs() * hit.y * hit.y
                    + (q.a_param - q.lambda).abs() * (q.b_param - q.lambda).abs()
                    + 1.0;
                assert!(
                    q.eval(hit).abs() / scale < 1e-4,
                    "λ={} p={p:?} d={d:?} t={t}: Q(hit)={}",
                    q.lambda,
                    q.eval(hit)
                );
                hits += 1;
            }
        }
        assert!(hits > N / 2, "too few intersections exercised ({hits})");
    }

    /// `corner_exists` + `corner_on_both`: an ellipse and a hyperbola of the
    /// family always meet, at points on both quadrics.
    #[test]
    fn corners_lie_on_both_quadrics() {
        let mut rng = Rng::new(2);
        let c = cf();
        for _ in 0..N {
            let l1 = rng.range(-3.0, c.b - 0.01);
            let l2 = rng.range(c.b + 0.01, c.a - 0.01);
            let (e, h) = (confocal(c, l1), confocal(c, l2));
            let pts = ConfocalQuadric::intersections(&e, &h)
                .unwrap_or_else(|| panic!("corner_exists: λ₁={l1}, λ₂={l2} must intersect"));
            for p in pts {
                assert!(e.eval(p).abs() < 1e-4, "ellipse λ={l1}: Q={}", e.eval(p));
                assert!(h.eval(p).abs() < 1e-4, "hyperbola λ={l2}: Q={}", h.eval(p));
            }
        }
    }

    /// `caustic_tangent_orth`: `velocity_from_caustic` is ⟂ ∇Q_Λ.
    #[test]
    fn caustic_velocity_is_tangent() {
        let mut rng = Rng::new(3);
        let c = cf();
        for _ in 0..N {
            let lam = rng.range(-1.0, 3.9);
            let p = vec2(rng.range(-2.0, 2.0), rng.range(-1.0, 1.0));
            if p.length() < 1e-3 {
                continue;
            }
            let v = ConfocalQuadric::velocity_from_caustic(c, p, lam, vec2(0.0, 1.0));
            let g = confocal(c, lam).grad(p);
            assert!(
                v.dot(g).abs() <= 1e-5 * g.length().max(1.0),
                "λ={lam} p={p:?}"
            );
        }
    }

    /// `Q_eq_neg_charPoly`, `charPoly_factor`, `interlacing`: `torus::confocal`
    /// returns the two roots, each a quadric through the point, with
    /// `λ₁ ≤ b ≤ λ₂ ≤ a`.
    #[test]
    fn confocal_coordinates_are_interlaced_roots() {
        let mut rng = Rng::new(4);
        let c = cf();
        for _ in 0..N {
            let (x, y) = (rng.range(-2.5, 2.5), rng.range(-1.5, 1.5));
            let (l1, l2) = torus::confocal(x, y, &c);
            let tol = 1e-4;
            assert!(l1 <= l2, "({x},{y}): λ₁={l1} > λ₂={l2}");
            assert!(
                l1 <= c.b + tol && c.b <= l2 + tol && l2 <= c.a + tol,
                "({x},{y}): {l1}, {l2}"
            );
            // Vieta
            let s = (c.a + c.b - x * x - y * y) as f64;
            let pr = (c.a * c.b - c.b * x * x - c.a * y * y) as f64;
            assert!(((l1 + l2) as f64 - s).abs() < 1e-4, "sum");
            assert!(((l1 * l2) as f64 - pr).abs() < 1e-3, "product");
            let scale = 1.0 + x * x + y * y;
            assert!(
                confocal(c, l1).eval(vec2(x, y)).abs() / scale < 1e-4,
                "Q_λ₁"
            );
            assert!(
                confocal(c, l2).eval(vec2(x, y)).abs() / scale < 1e-4,
                "Q_λ₂"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// BilliardSpec/Integral.lean
// ---------------------------------------------------------------------------
mod integral_spec {
    use super::*;

    /// `caustic_rust_form`, `caustic_scale`: `torus::caustic` is `F/|v|²`.
    #[test]
    fn rust_caustic_is_spec_caustic() {
        let mut rng = Rng::new(10);
        let c = cf();
        for _ in 0..N {
            let p = vec2(rng.range(-2.0, 2.0), rng.range(-1.0, 1.0));
            let v = vec2(rng.range(-3.0, 3.0), rng.range(-3.0, 3.0));
            if v.length() < 1e-2 {
                continue;
            }
            let got = torus::caustic(&PhaseSample::new(p.x, p.y, v.x, v.y), &c) as f64;
            let want = spec_caustic(c, p, v);
            assert!(
                (got - want).abs() < 1e-4 * (1.0 + want.abs()),
                "p={p:?} v={v:?}: {got} vs {want}"
            );
        }
    }

    /// `doc_formula_eq`: the docs' `vx²/a + vy²/b − L²/(ab)` is `F/(ab)`, not Λ.
    #[test]
    fn doc_formula_is_f_over_ab() {
        let mut rng = Rng::new(11);
        let c = cf();
        let (a, b) = (c.a as f64, c.b as f64);
        for _ in 0..200 {
            let p = vec2(rng.range(-2.0, 2.0), rng.range(-1.0, 1.0));
            let ang = rng.range(0.0, std::f32::consts::TAU);
            let v = vec2(ang.cos(), ang.sin());
            let (x, y, u, w) = (p.x as f64, p.y as f64, v.x as f64, v.y as f64);
            let l = x * w - y * u;
            let doc = u * u / a + w * w / b - l * l / (a * b);
            assert!((doc - spec_f(c, p, v) / (a * b)).abs() < 1e-5);
        }
    }

    /// `energy_reflect`, `caustic_reflect`: `ConfocalQuadric::reflect` at any
    /// point of any quadric of the family preserves |v| and Λ.
    #[test]
    fn reflection_preserves_integrals() {
        let mut rng = Rng::new(12);
        let c = cf();
        let mut checked = 0;
        for _ in 0..N {
            // A wall from the family, and a point on it.
            let wall = rng.range(-2.0, 3.9);
            let other = if wall < c.b {
                rng.range(c.b + 0.05, c.a - 0.05)
            } else {
                rng.range(-2.0, c.b - 0.05)
            };
            let Some(pts) = ConfocalQuadric::intersections(&confocal(c, wall), &confocal(c, other))
            else {
                continue;
            };
            let p = pts[(rng.next_u64() % 4) as usize];
            let q = confocal(c, wall);
            if q.grad(p).length() < 1e-3 {
                continue;
            }
            let ang = rng.range(0.0, std::f32::consts::TAU);
            let v = vec2(ang.cos(), ang.sin());
            let v2 = q.reflect(p, v);
            assert!(
                (v2.length() - 1.0).abs() < 1e-5,
                "energy: |v'|={}",
                v2.length()
            );
            let (l0, l1) = (spec_caustic(c, p, v), spec_caustic(c, p, v2));
            assert!(
                (l0 - l1).abs() < 2e-4 * (1.0 + l0.abs()),
                "wall λ={wall} p={p:?}: Λ {l0} → {l1}"
            );
            checked += 1;
        }
        assert!(checked > N / 2);
    }

    /// `ray_discriminant`, `tangent_iff`: the line through `(p, v)` touches the
    /// quadric `Q_μ` (double root in `intersect_roots`' quadratic) exactly at
    /// `μ = Λ(p, v)`.
    #[test]
    fn segments_are_tangent_to_caustic() {
        let mut rng = Rng::new(13);
        let c = cf();
        for _ in 0..N {
            let p = vec2(rng.range(-1.5, 1.5), rng.range(-0.8, 0.8));
            let ang = rng.range(0.0, std::f32::consts::TAU);
            let v = vec2(ang.cos(), ang.sin());
            let lam = spec_caustic(c, p, v);
            let (a, b) = (c.a as f64, c.b as f64);
            if (lam - a).abs() < 1e-2 || (lam - b).abs() < 1e-2 {
                continue;
            }
            let disc = |mu: f64| {
                let (x, y, u, w) = (p.x as f64, p.y as f64, v.x as f64, v.y as f64);
                let qa = (b - mu) * u * u + (a - mu) * w * w;
                let qb = 2.0 * ((b - mu) * x * u + (a - mu) * y * w);
                let qc = (b - mu) * x * x + (a - mu) * y * y - (a - mu) * (b - mu);
                qb * qb - 4.0 * qa * qc
            };
            assert!(disc(lam).abs() < 1e-6, "Λ={lam}: disc={}", disc(lam));
            assert!(disc(lam + 0.1).abs() > 1e-4 || disc(lam - 0.1).abs() > 1e-4);
        }
    }

    /// `integrals_conserved`, `caustic_conserved`: along a real
    /// `Domain::trace`, every segment carries the same Λ and is tangent to the
    /// same caustic.
    #[test]
    fn trace_conserves_caustic_on_every_confocal_preset() {
        let c = cf();
        let mut rng = Rng::new(14);
        for preset in billiards::presets::all_presets()
            .into_iter()
            .filter(|p| p.is_confocal)
        {
            let dom = &preset.domain;
            // Rejection-sample starts from the bounding box (`start_center` is
            // unused for confocal presets and lies outside the confocal L).
            let (mut lo, mut hi) = (vec2(f32::MAX, f32::MAX), vec2(f32::MIN, f32::MIN));
            for q in dom.sample_boundary(32) {
                lo = lo.min(q);
                hi = hi.max(q);
            }
            let mut traced = 0;
            for _ in 0..200 {
                let p0 = vec2(rng.range(lo.x, hi.x), rng.range(lo.y, hi.y));
                if traced >= 20 || !dom.contains(p0) {
                    continue;
                }
                let ang = rng.range(0.0, std::f32::consts::TAU);
                let v0 = vec2(ang.cos(), ang.sin());
                let lam0 = spec_caustic(c, p0, v0);
                let segs = dom.trace(p0, v0, 200);
                for (k, (p, hit)) in segs.iter().enumerate() {
                    let d = *hit - *p;
                    if d.length() < 1e-3 {
                        continue; // too short to read a direction from in f32
                    }
                    let lam = spec_caustic(c, *p, d);
                    // f32 error accumulates per bounce; Λ drifts, it must not jump.
                    let tol = 1e-3 + 2e-5 * k as f64;
                    assert!(
                        (lam - lam0).abs() < tol,
                        "{}: bounce {k}: Λ {lam0} → {lam}",
                        preset.label
                    );
                }
                // Every hit is on its wall (Admissible): Q_wall(hit) ≈ 0.
                for (_, hit) in &segs {
                    let on_wall = dom.segments.iter().any(|s| match s {
                        Segment::Quad { curve, .. } => curve.eval(*hit).abs() < 1e-3,
                        Segment::Line { .. } => false,
                    });
                    assert!(on_wall, "{}: hit {hit:?} on no wall", preset.label);
                }
                traced += 1;
            }
            assert!(traced > 0, "{}: no start point inside", preset.label);
        }
    }

    /// Same, on a confocal ellipse with a fixed start, for a long trace.
    #[test]
    fn long_ellipse_trace_conserves_energy_and_caustic() {
        let c = cf();
        let dom = domain::confocal_ellipse(c, 0.0);
        let p0 = vec2(0.3, 0.2);
        let v0 = vec2(0.6, 0.8);
        let lam0 = spec_caustic(c, p0, v0);
        let segs = dom.trace(p0, v0, 2000);
        assert_eq!(segs.len(), 2000);
        let worst = segs
            .iter()
            .filter(|(p, h)| (*h - *p).length() > 1e-3)
            .map(|(p, h)| (spec_caustic(c, *p, *h - *p) - lam0).abs())
            .fold(0.0, f64::max);
        assert!(worst < 2e-2, "max |ΔΛ| over 2000 bounces = {worst}");
    }
}

// ---------------------------------------------------------------------------
// BilliardSpec/Slider.lean
// ---------------------------------------------------------------------------
mod slider_spec {
    use super::*;
    use billiards::second_integral::{LambdaRange, SecondIntegralRange};

    fn sides(r: &SecondIntegralRange) -> (f32, f32, f32, f32) {
        match r {
            SecondIntegralRange::Confocal {
                ell_min,
                ell_max,
                hyp_min,
                hyp_max,
                ..
            } => (*ell_min, *ell_max, *hyp_min, *hyp_max),
            SecondIntegralRange::Angle | SecondIntegralRange::Hooke { .. } => {
                panic!("confocal preset expected")
            }
        }
    }

    fn valid(x: f32, (e0, e1, h0, h1): (f32, f32, f32, f32), tol: f32) -> bool {
        (e0 - tol <= x && x <= e1 + tol) || (h0 - tol <= x && x <= h1 + tol)
    }

    /// `valueAt_valid`, `fracOf_mem`, `valueAt_fracOf`, `seam_reads_e₁`,
    /// `fracOf_mono`.
    #[test]
    fn slider_round_trip() {
        let mut rng = Rng::new(20);
        for preset in billiards::presets::all_presets()
            .into_iter()
            .filter(|p| p.is_confocal)
        {
            let r = SecondIntegralRange::for_domain(&preset.domain, true);
            let s @ (e0, e1, h0, h1) = sides(&r);
            assert!(
                e0 <= e1 && e1 < h0 && h0 <= h1,
                "{}: {s:?} is not a Sides",
                preset.label
            );
            for _ in 0..N {
                let t = rng.range(0.0, 1.0);
                assert!(
                    valid(r.value_at_fraction(t), s, 1e-5),
                    "{}: t={t}",
                    preset.label
                );
                let x = if rng.next_u64().is_multiple_of(2) {
                    rng.range(e0, e1)
                } else {
                    rng.range(h0, h1)
                };
                let f = r.fraction_of_value(x);
                assert!(
                    (-1e-6..=1.0 + 1e-6).contains(&f),
                    "{}: frac({x})={f}",
                    preset.label
                );
                if x > h0 || x <= e1 {
                    let back = r.value_at_fraction(f);
                    assert!(
                        (back - x).abs() < 1e-4,
                        "{}: {x} → {f} → {back}",
                        preset.label
                    );
                }
                let y = rng.range(e0 - 0.5, h1 + 0.5);
                let (lo, hi) = if x <= y { (x, y) } else { (y, x) };
                assert!(
                    r.fraction_of_value(lo) <= r.fraction_of_value(hi) + 1e-6,
                    "monotone"
                );
            }
            let seam = r.value_at_fraction(r.fraction_of_value(h0));
            assert!(
                (seam - e1).abs() < 1e-4,
                "{}: seam reads {seam}, want e₁={e1}",
                preset.label
            );
        }
    }

    /// `clampΛ_valid`, `clampΛ_of_valid`.
    #[test]
    fn clamp_never_lands_in_gap() {
        let c = cf();
        let mut rng = Rng::new(21);
        for preset in billiards::presets::all_presets()
            .into_iter()
            .filter(|p| p.is_confocal)
        {
            let lr = LambdaRange::of_domain(&preset.domain);
            let s = lr.animation_bounds();
            assert!(s.1 < s.2, "{}: gap must be non-empty", preset.label);
            for _ in 0..N {
                let x = rng.range(-3.0, c.a + 1.0);
                let prev = rng.range(-3.0, c.a + 1.0);
                let got = lr.clamp(x, prev);
                assert!(
                    valid(got, s, 1e-6),
                    "{}: clamp({x}, {prev}) = {got} in gap",
                    preset.label
                );
                if valid(x, s, 0.0) {
                    assert_eq!(got, x, "{}: clamp moved valid {x}", preset.label);
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// BilliardSpec/Genus.lean — differential test against Lean-computed vectors
// ---------------------------------------------------------------------------
mod genus_spec {
    use billiards::molecule::{topology, Grid};

    const VECTORS: &str = include_str!("../lean/vectors/genus.txt");

    struct Vector {
        nx: usize,
        ny: usize,
        cells: Vec<bool>,
        genera: Vec<u32>,
        convex: usize,
        reflex: usize,
        pinch: usize,
    }

    fn parse(line: &str) -> Vector {
        let parts: Vec<&str> = line.split('|').map(str::trim).collect();
        assert_eq!(parts.len(), 3, "bad vector line: {line}");
        let head: Vec<&str> = parts[0].split_whitespace().collect();
        let nx: usize = head[0].parse().unwrap();
        let ny: usize = head[1].parse().unwrap();
        let cells = head[2].chars().map(|c| c == '1').collect::<Vec<_>>();
        assert_eq!(cells.len(), nx * ny);
        let genera = if parts[1].is_empty() {
            vec![]
        } else {
            parts[1].split(',').map(|g| g.parse().unwrap()).collect()
        };
        let counts: Vec<usize> = parts[2]
            .split_whitespace()
            .map(|n| n.parse().unwrap())
            .collect();
        Vector {
            nx,
            ny,
            cells,
            genera,
            convex: counts[0],
            reflex: counts[1],
            pinch: counts[2],
        }
    }

    fn grid(v: &Vector) -> Grid {
        Grid {
            xs: (0..=v.nx).map(|i| i as f32).collect(),
            ys: (0..=v.ny).map(|j| j as f32).collect(),
            inside: (0..v.nx)
                .map(|i| (0..v.ny).map(|j| v.cells[i * v.ny + j]).collect())
                .collect(),
        }
    }

    /// `surfaceGenera` (global `V − E + F` of the four-sheet gluing) and
    /// `local_gauss_bonnet`: `molecule::grid::topology`'s per-component genus
    /// `1 + n_reflex` and its corner counts match the Lean computation.
    #[test]
    fn topology_matches_lean_vectors() {
        let mut n = 0;
        for line in VECTORS.lines().filter(|l| !l.trim().is_empty()) {
            let v = parse(line);
            let t = topology(&grid(&v));
            assert_eq!(t.n_components, v.genera.len(), "components: {line}");
            assert_eq!(t.genus, v.genera, "genus per component: {line}");
            assert_eq!(
                (t.convex, t.reflex, t.pinch),
                (v.convex, v.reflex, v.pinch),
                "corners: {line}"
            );
            assert_eq!(t.empty, v.genera.is_empty(), "empty: {line}");
            n += 1;
        }
        assert!(
            n >= 400,
            "only {n} vectors — regenerate with `lake exe genvectors`"
        );
    }
}

// ---------------------------------------------------------------------------
// BilliardSpec/Chart.lean
// ---------------------------------------------------------------------------
mod chart_spec {
    use super::*;
    use billiards::molecule::accessible_grid;
    use billiards::table::Table;

    /// `G = x(b−λ)vx + y(a−λ)vy` — half of `∇Q_λ · v`.
    fn g(cf: ConfocalParams, lam: f64, p: Vec2, v: Vec2) -> f64 {
        spec::g(
            cf.a as f64,
            cf.b as f64,
            lam,
            p.x as f64,
            p.y as f64,
            v.x as f64,
            v.y as f64,
        )
    }

    fn pc(cf: ConfocalParams, big: f64, lam: f64) -> f64 {
        spec::p_cubic(cf.a as f64, cf.b as f64, big, lam)
    }

    /// A random point off the axes and away from the foci, with its chart.
    fn chart_point(rng: &mut Rng) -> Option<(Vec2, f32, f32)> {
        let p = vec2(rng.range(-2.0, 2.0), rng.range(-1.2, 1.2));
        if p.x.abs() < 0.05 || p.y.abs() < 0.05 {
            return None;
        }
        let (l1, l2) = torus::confocal(p.x, p.y, &cf());
        ((l2 - l1) > 0.05).then_some((p, l1, l2))
    }

    /// `confocal_orthogonal`.
    #[test]
    fn confocal_quadrics_cross_at_right_angles() {
        let mut rng = Rng::new(30);
        for _ in 0..N {
            let Some((p, l1, l2)) = chart_point(&mut rng) else {
                continue;
            };
            let (g1, g2) = (confocal(cf(), l1).grad(p), confocal(cf(), l2).grad(p));
            let cos = g1.dot(g2) / (g1.length() * g2.length());
            assert!(cos.abs() < 1e-3, "p={p:?}: cos∠(∇Q_λ₁, ∇Q_λ₂) = {cos}");
        }
    }

    /// `reflect_chart`: a wall of constant `λᵢ` flips `λ̇ᵢ` (via `lam_dots`)
    /// and keeps the other — the sheet gluing of the grid model.
    #[test]
    fn wall_reflection_flips_one_chart_velocity() {
        let mut rng = Rng::new(31);
        let c = cf();
        for _ in 0..N {
            let Some((p, l1, l2)) = chart_point(&mut rng) else {
                continue;
            };
            let ang = rng.range(0.0, std::f32::consts::TAU);
            let v = vec2(ang.cos(), ang.sin());
            let s = |v: Vec2| PhaseSample::new(p.x, p.y, v.x, v.y);
            let (d1, d2) = torus::lam_dots(&s(v), l1, l2, &c);
            let scale = d1.abs().max(d2.abs()).max(1.0);
            let tol = 2e-3 * scale;
            let w1 = confocal(c, l1).reflect(p, v);
            let (e1, e2) = torus::lam_dots(&s(w1), l1, l2, &c);
            assert!(
                (e1 + d1).abs() < tol && (e2 - d2).abs() < tol,
                "wall λ₁ at {p:?}: ({d1},{d2}) → ({e1},{e2})"
            );
            let w2 = confocal(c, l2).reflect(p, v);
            let (f1, f2) = torus::lam_dots(&s(w2), l1, l2, &c);
            assert!(
                (f1 - d1).abs() < tol && (f2 + d2).abs() < tol,
                "wall λ₂ at {p:?}: ({d1},{d2}) → ({f1},{f2})"
            );
        }
    }

    /// `lamDot` + `chart_speed_sq`: `lam_dots` obeys `λ̇ᵢ² (λ₁−λ₂)² = 4 P(λᵢ)|v|²`.
    #[test]
    fn lam_dots_obey_chart_speed_law() {
        let mut rng = Rng::new(32);
        let c = cf();
        for _ in 0..N {
            let Some((p, l1, l2)) = chart_point(&mut rng) else {
                continue;
            };
            let ang = rng.range(0.0, std::f32::consts::TAU);
            let v = vec2(ang.cos(), ang.sin());
            let big = spec_caustic(c, p, v);
            let (d1, d2) = torus::lam_dots(&PhaseSample::new(p.x, p.y, v.x, v.y), l1, l2, &c);
            let dl = (l1 - l2) as f64;
            for (d, l) in [(d1 as f64, l1 as f64), (d2 as f64, l2 as f64)] {
                let lhs = (d * dl).powi(2);
                let rhs = 4.0 * pc(c, big, l);
                assert!(
                    (lhs - rhs).abs() < 2e-3 * (1.0 + rhs.abs()),
                    "p={p:?} λ={l}: {lhs} vs {rhs}"
                );
            }
        }
    }

    /// `accessible_elliptic` / `accessible_hyperbolic`: every point of a real
    /// trace satisfies `λ₁ ≤ Λ` (elliptic) or `λ₂ ≥ Λ` (hyperbolic), and on the
    /// confocal L it lies in an accessible cell of `accessible_grid`.
    #[test]
    fn trace_stays_in_accessible_region() {
        let c = cf();
        let tol = 2e-3;
        let mut checked = 0;
        for preset in billiards::presets::all_presets()
            .into_iter()
            .filter(|p| p.is_confocal)
        {
            let dom = &preset.domain;
            let table = Table::from_domain(dom, &c);
            let range = billiards::second_integral::SecondIntegralRange::for_domain(dom, true);
            for k in 1..10 {
                let lam = range.value_at_fraction(k as f32 / 10.0);
                for (p0, v0) in billiards::start_points_on_caustic(lam, dom) {
                    let big = spec_caustic(c, p0, v0) as f32;
                    let grid = table.as_ref().map(|t| accessible_grid(t, &c, big));
                    for (p, hit) in dom.trace(p0, v0, 60) {
                        for j in 1..8 {
                            let q = p.lerp(hit, j as f32 / 8.0);
                            let (l1, l2) = torus::confocal(q.x, q.y, &c);
                            if big < c.b {
                                assert!(l1 <= big + tol, "{}: λ₁={l1} > Λ={big}", preset.label);
                            } else {
                                assert!(l2 >= big - tol, "{}: λ₂={l2} < Λ={big}", preset.label);
                            }
                            if let Some(g) = &grid {
                                let near_line = g.xs.iter().any(|&x| (x - l1).abs() < 5e-3)
                                    || g.ys.iter().any(|&y| (y - l2).abs() < 5e-3);
                                if near_line {
                                    continue;
                                }
                                let i = g.xs.iter().rposition(|&x| x < l1);
                                let jj = g.ys.iter().rposition(|&y| y < l2);
                                let (Some(i), Some(jj)) = (i, jj) else {
                                    panic!("{}: chart ({l1},{l2}) outside grid", preset.label)
                                };
                                assert!(
                                    i < g.inside.len() && jj < g.inside[i].len() && g.inside[i][jj],
                                    "{}: Λ={big}: trace point chart ({l1},{l2}) in inaccessible cell",
                                    preset.label
                                );
                                checked += 1;
                            }
                        }
                    }
                }
            }
        }
        assert!(
            checked > 100,
            "grid membership checked only {checked} times"
        );
    }

    /// `fiber_signs` + `velocity_determined`: at an accessible point off the
    /// axes, the level `Λ` has exactly **four** unit velocities, one per sign
    /// pair `(sign G₁, sign G₂)`. `level::fibre` must find all four, labelled.
    #[test]
    fn four_velocities_per_point() {
        let mut rng = Rng::new(33);
        let c = cf();
        let mut checked = 0;
        for _ in 0..400 {
            let Some((p, l1, l2)) = chart_point(&mut rng) else {
                continue;
            };
            let ang = rng.range(0.0, std::f32::consts::TAU);
            let v = vec2(ang.cos(), ang.sin());
            let big = spec_caustic(c, p, v);
            // Stay clear of turning points (G = 0) and the separatrix.
            if (big - l1 as f64).abs() < 0.05
                || (big - l2 as f64).abs() < 0.05
                || (big - 1.0).abs() < 0.05
            {
                continue;
            }
            let fib = billiards::level::fibre(p, big as f32, &c);
            let billiards::level::Fibre::Four(vs) = fib else {
                panic!("p={p:?} Λ={big}: expected four velocities, got {fib:?}")
            };
            let mut signs: Vec<(bool, bool)> = vs
                .iter()
                .map(|lp| {
                    let w = lp.vel();
                    assert!((spec_caustic(c, p, w) - big).abs() < 1e-3, "Λ off");
                    let spec = (g(c, l1 as f64, p, w) > 0.0, g(c, l2 as f64, p, w) > 0.0);
                    // Rust's sheet label agrees with the spec signs.
                    let sh = lp.sheet(&c).expect("off caustic and axes: a sheet");
                    use billiards::level::Sign::Plus;
                    assert_eq!((sh.g1 == Plus, sh.g2 == Plus), spec, "sheet label");
                    spec
                })
                .collect();
            signs.sort();
            signs.dedup();
            assert_eq!(signs.len(), 4, "p={p:?}: sign pairs {signs:?}");
            checked += 1;
        }
        assert!(checked > 100);
    }
}

// ---------------------------------------------------------------------------
// BilliardSpec/Phase.lean
// ---------------------------------------------------------------------------
mod phase_spec {
    use super::*;
    use billiards::torus::{Libration, Oval};

    fn density(cf: ConfocalParams, big: f64, lam: f64) -> f64 {
        let p = (cf.a as f64 - lam) * (cf.b as f64 - lam) * (big - lam);
        1.0 / p.sqrt()
    }

    /// Composite Simpson on a sub-interval where `P > 0` (no singularity).
    fn simpson(f: impl Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
        let n = 2000;
        let h = (hi - lo) / n as f64;
        let mut s = f(lo) + f(hi);
        for i in 1..n {
            s += f(lo + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
        }
        s * h / 3.0
    }

    /// `hasDerivAt_phase`: `Libration::w` is an antiderivative of `1/√P`,
    /// on both quadrature branches (root–root and wall–root ovals).
    #[test]
    fn libration_is_antiderivative_of_density() {
        let c = cf();
        // (Λ, oval) on both quadrature branches.
        let cases = [
            (2.5f32, Oval::lambda2(&c, 2.5, None)), // turn Λ → fold a: both roots
            (2.5, Oval::lambda1(&c, 2.5, 0.0)),     // wall → fold b
            (0.6, Oval::lambda1(&c, 0.6, 0.0)),     // wall → turn Λ
            (0.6, Oval::lambda2(&c, 0.6, Some(2.5))), // wall β → fold a
        ];
        for (big, oval) in cases {
            let oval = oval.expect("non-degenerate oval");
            let (lo, hi) = (oval.lo().lambda(), oval.hi().lambda());
            let lib = Libration::new(&oval, 512);
            let span = hi - lo;
            for (fa, fb) in [(0.1, 0.4), (0.3, 0.7), (0.55, 0.9)] {
                let (la, lb) = (lo + fa * span, lo + fb * span);
                let got = (lib.w(lb) - lib.w(la)) as f64;
                let want = simpson(|l| density(c, big as f64, l), la as f64, lb as f64);
                assert!(
                    (got - want).abs() < 2e-3 * want.abs().max(1e-3),
                    "Λ={big} oval [{lo},{hi}] on [{la},{lb}]: w diff {got} vs ∫ {want}"
                );
            }
        }
    }

    /// `phase_rates`: along a real trace, wherever both chart coordinates move
    /// monotonically, the two phases advance by the same amount,
    /// `|Δw(λ₁)| = |Δw(λ₂)|`.
    #[test]
    fn phases_advance_equally_along_trace() {
        let c = cf();
        let dom = domain::confocal_quad(c, 0.0, 2.5);
        let mut checked = 0;
        for &big in &[0.5f32, 0.8, 1.6, 2.2, 3.0] {
            let w1 = Libration::new(&Oval::lambda1(&c, big, 0.0).unwrap(), 512);
            let w2 = Libration::new(&Oval::lambda2(&c, big, Some(2.5)).unwrap(), 512);
            for (p0, v0) in billiards::start_points_on_caustic(big, &dom) {
                for (p, hit) in dom.trace(p0, v0, 30) {
                    let n = 400;
                    let pts: Vec<(f32, f32)> = (0..=n)
                        .map(|k| {
                            let q = p.lerp(hit, k as f32 / n as f32);
                            torus::confocal(q.x, q.y, &c)
                        })
                        .collect();
                    // Split into runs where both λ's are strictly monotone.
                    let mut start = 0;
                    for k in 1..=n {
                        let breaks = k == n || {
                            let s1 = (pts[k].0 - pts[k - 1].0).signum()
                                * (pts[k + 1].0 - pts[k].0).signum();
                            let s2 = (pts[k].1 - pts[k - 1].1).signum()
                                * (pts[k + 1].1 - pts[k].1).signum();
                            s1 <= 0.0 || s2 <= 0.0
                        };
                        if !breaks {
                            continue;
                        }
                        // Trim the run's ends (turning points / folds are singular).
                        let (i0, i1) = (start + 3, k.saturating_sub(3));
                        start = k;
                        if i1 < i0 + 20 {
                            continue;
                        }
                        let dw1 = (w1.w(pts[i1].0) - w1.w(pts[i0].0)).abs();
                        let dw2 = (w2.w(pts[i1].1) - w2.w(pts[i0].1)).abs();
                        if dw1.max(dw2) < 0.05 {
                            continue; // too small to compare against quadrature error
                        }
                        assert!(
                            (dw1 - dw2).abs() < 0.03 * dw1.max(dw2),
                            "Λ={big}: |Δw₁|={dw1} vs |Δw₂|={dw2}"
                        );
                        checked += 1;
                    }
                }
            }
        }
        assert!(checked > 50, "only {checked} runs compared");
    }
}

// ---------------------------------------------------------------------------
// BilliardSpec/Perturbation.lean — floating-point error budget
// ---------------------------------------------------------------------------
mod float_spec {
    use super::*;

    const U: f64 = f32::EPSILON as f64 / 2.0; // unit roundoff of f32

    fn f64v(v: Vec2) -> (f64, f64) {
        (v.x as f64, v.y as f64)
    }
    fn unit(v: Vec2) -> (f64, f64) {
        let (x, y) = f64v(v);
        let n = (x * x + y * y).sqrt();
        (x / n, y / n)
    }
    fn fv(cf: ConfocalParams, p: (f64, f64), v: (f64, f64)) -> f64 {
        spec::f(cf.a as f64, cf.b as f64, p.0, p.1, v.0, v.1)
    }
    /// `(|ΔL|, shiftBudget)` for moving from `p` to `q` with direction `v`.
    fn shift_budget(p: (f64, f64), q: (f64, f64), v: (f64, f64)) -> (f64, f64) {
        let dl = (q.0 - p.0) * v.1 - (q.1 - p.1) * v.0;
        (dl.abs(), spec::shift_budget(p.0, p.1, q.0, q.1, v.0, v.1))
    }

    struct Residuals {
        off_line: f64,
        off_wall: f64,
        dir: f64,
    }

    /// Run the real `Domain::intersect` / `Domain::reflect` loop (as
    /// `Domain::trace` does) and check every bounce against the exact
    /// decomposition `ΔΛ = flight + off-wall reflection + rounded reflection + nudge`.
    fn run(dom: &domain::Domain, mut p: Vec2, mut v: Vec2, n: usize) -> (f64, f64, Residuals) {
        let c = cf();
        let (a, b) = (c.a as f64, c.b as f64);
        let lam0 = fv(c, f64v(p), unit(v));
        let mut budget_total = 0.0;
        let mut worst = Residuals {
            off_line: 0.0,
            off_wall: 0.0,
            dir: 0.0,
        };
        let mut lam_k = lam0;
        for _ in 0..n {
            let dir = v / v.length();
            let Some((_t, idx, hit)) = dom.intersect(p, dir) else {
                break;
            };
            let v2 = dom.reflect(hit, v, idx);
            let p2 = hit + 1e-4 * v2.normalize();
            let Segment::Quad { curve, .. } = &dom.segments[idx] else {
                panic!("confocal only")
            };

            let (pf, hf, p2f) = (f64v(p), f64v(hit), f64v(p2));
            let vh = unit(v);
            let vh2 = unit(v2);
            // (1) flight to an off-line hit.
            let (dl1, b1) = shift_budget(pf, hf, vh);
            // (2) exact mirror at the (off-wall) hit, F_reflect_off_wall.
            let lam = curve.lambda as f64;
            let (x, y) = hf;
            let (nx, ny) = (spec::grad_x(b, lam, x), spec::grad_y(a, lam, y));
            let mirror = (
                spec::reflect_x(nx, ny, vh.0, vh.1),
                spec::reflect_y(nx, ny, vh.0, vh.1),
            );
            let q = spec::q(a, b, lam, x, y);
            let b2 = spec::off_wall_coef(a, b, lam, x, y, vh.0, vh.1).abs() * q.abs();
            // (3) rounded reflection vs the exact mirror (or a corner retro-reflection).
            let delta = |r: (f64, f64)| (vh2.0 - r.0).abs().max((vh2.1 - r.1).abs());
            let dmin = delta(mirror).min(delta((-vh.0, -vh.1)));
            let b3 = spec::dir_budget(a, b, x, y, dmin);
            // (4) nudge off the wall along v2.
            let (dl4, b4) = shift_budget(hf, p2f, vh2);

            let lam_next = fv(c, p2f, vh2);
            let budget = b1 + b2 + b3 + b4;
            assert!(
                (lam_next - lam_k).abs() <= budget * (1.0 + 1e-9) + 1e-12,
                "bounce at {hit:?}: |ΔΛ|={} > budget {budget} ({b1}, {b2}, {b3}, {b4})",
                (lam_next - lam_k).abs()
            );
            let scale = 1.0 + x.abs() + y.abs();
            worst.off_line = worst.off_line.max(dl1.max(dl4) / (U * scale * scale));
            worst.off_wall = worst
                .off_wall
                .max(q.abs() / (U * scale * scale * (a - lam).abs().max(1.0)));
            worst.dir = worst.dir.max(dmin / U);
            budget_total += budget;
            lam_k = lam_next;
            p = p2;
            v = v2;
        }
        ((lam_k - lam0).abs(), budget_total, worst)
    }

    /// `F_shift`, `F_reflect_off_wall`, `F_dir_bound`, `drift_le_budget`: the
    /// observed drift of Λ is fully explained by three local f32 residuals,
    /// each held to a fixed number of ulps.
    #[test]
    fn caustic_drift_within_float_budget() {
        let c = cf();
        let mut rng = Rng::new(40);
        let doms = [
            domain::confocal_quad(c, 0.0, 2.5),
            domain::confocal_quad(c, -1.0, 2.8),
            domain::confocal_quad(c, 0.5, 2.2),
            domain::confocal_ellipse(c, 0.0),
        ];
        let mut worst = Residuals {
            off_line: 0.0,
            off_wall: 0.0,
            dir: 0.0,
        };
        for dom in &doms {
            for _ in 0..20 {
                let p0 = vec2(rng.range(-0.5, 0.5), rng.range(-0.3, 0.3));
                if !dom.contains(p0) {
                    continue;
                }
                let a0 = rng.range(0.0, std::f32::consts::TAU);
                let (drift, budget, w) = run(dom, p0, vec2(a0.cos(), a0.sin()), 500);
                assert!(
                    drift <= budget * (1.0 + 1e-9) + 1e-12,
                    "drift {drift} > Σ budget {budget}"
                );
                worst.off_line = worst.off_line.max(w.off_line);
                worst.off_wall = worst.off_wall.max(w.off_wall);
                worst.dir = worst.dir.max(w.dir);
            }
        }
        eprintln!(
            "worst residuals in ulps: off-line {:.1}, off-wall {:.1}, direction {:.1}",
            worst.off_line, worst.off_wall, worst.dir
        );
        assert!(
            worst.off_line < 64.0,
            "intersect lands {:.1} ulps off the ray",
            worst.off_line
        );
        assert!(
            worst.off_wall < 32.0,
            "intersect lands {:.1} ulps off the wall",
            worst.off_wall
        );
        assert!(
            worst.dir < 16.0,
            "reflect is {:.1} ulps off the mirror image",
            worst.dir
        );
    }
}

// ---------------------------------------------------------------------------
// BilliardSpec/Sheets.lean
// ---------------------------------------------------------------------------
mod sheets_spec {
    use super::*;

    /// Spec sheet map Φ(λ₁, λ₂, σ): first-quadrant point and velocity (f64).
    fn sheet(
        cf: ConfocalParams,
        big: f64,
        l1: f64,
        l2: f64,
        s1: f64,
        s2: f64,
    ) -> ((f64, f64), (f64, f64)) {
        let (a, b) = (cf.a as f64, cf.b as f64);
        let x = ((a - l1) * (a - l2) / (a - b)).sqrt();
        let y = ((b - l1) * (b - l2) / (b - a)).sqrt();
        let p = |l: f64| ((a - l) * (b - l) * (big - l)).max(0.0).sqrt();
        let n1 = (a - l1) * (b - l1) * (l2 - l1);
        let n2 = (a - l2) * (b - l2) * (l1 - l2);
        let u = s1 * p(l1) * (b - l1) * x / n1 + s2 * p(l2) * (b - l2) * x / n2;
        let v = s1 * p(l1) * (a - l1) * y / n1 + s2 * p(l2) * (a - l2) * y / n2;
        ((x, y), (u, v))
    }

    fn v32((u, v): (f64, f64)) -> Vec2 {
        vec2(u as f32, v as f32)
    }

    /// `sheet_on_level`, `sheet_complete`, `sheet_injective`,
    /// `wall_glues_sheets`: the four spec sheets are unit, on the level, are
    /// exactly what `level::fibre` finds, and the real
    /// `ConfocalQuadric::reflect` swaps them as the gluing says.
    #[test]
    fn sheets_are_the_level_set() {
        let c = cf();
        let mut rng = Rng::new(50);
        let mut checked = 0;
        for _ in 0..600 {
            let l1 = rng.range(-1.5, c.b - 0.1) as f64;
            let l2 = rng.range(c.b + 0.1, c.a - 0.1) as f64;
            let big = rng.range(l1 as f32 + 0.05, l2 as f32 - 0.05) as f64;
            if (big - c.b as f64).abs() < 0.05 {
                continue;
            }
            let signs = [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)];
            let sheets: Vec<_> = signs
                .iter()
                .map(|&(s1, s2)| sheet(c, big, l1, l2, s1, s2))
                .collect();
            let (pt, _) = sheets[0];
            let p = vec2(pt.0 as f32, pt.1 as f32);
            for &(_, w) in &sheets {
                assert!(
                    (w.0 * w.0 + w.1 * w.1 - 1.0).abs() < 1e-9,
                    "sheet_on_level: |v|²"
                );
                assert!((fv_at(c, pt, w) - big).abs() < 1e-9, "sheet_on_level: Λ");
            }
            // sheet_complete + sheet_injective: Rust finds exactly these four.
            let fib = billiards::level::fibre(p, big as f32, &c);
            let billiards::level::Fibre::Four(found) = fib else {
                panic!("λ=({l1},{l2}) Λ={big}: expected four, got {fib:?}")
            };
            for w in found.iter().map(|lp| lp.vel()) {
                let near = sheets
                    .iter()
                    .filter(|(_, s)| {
                        (w.x as f64 - s.0).abs() < 2e-3 && (w.y as f64 - s.1).abs() < 2e-3
                    })
                    .count();
                assert_eq!(
                    near, 1,
                    "Rust velocity {w:?} matches {near} sheets at Λ={big}"
                );
            }
            // wall_glues_sheets / wall_glues_sheets₂ on the real reflect.
            for (k, &(s1, s2)) in signs.iter().enumerate() {
                let w = v32(sheets[k].1);
                let r1 = confocal(c, l1 as f32).reflect(p, w);
                let want1 = sheet(c, big, l1, l2, -s1, s2).1;
                assert!(
                    (r1.x as f64 - want1.0).abs() < 1e-4 && (r1.y as f64 - want1.1).abs() < 1e-4,
                    "wall λ₁"
                );
                let r2 = confocal(c, l2 as f32).reflect(p, w);
                let want2 = sheet(c, big, l1, l2, s1, -s2).1;
                assert!(
                    (r2.x as f64 - want2.0).abs() < 1e-4 && (r2.y as f64 - want2.1).abs() < 1e-4,
                    "wall λ₂"
                );
            }
            checked += 1;
        }
        assert!(checked > 300);
    }

    fn fv_at(cf: ConfocalParams, p: (f64, f64), v: (f64, f64)) -> f64 {
        let (a, b) = (cf.a as f64, cf.b as f64);
        let l = p.0 * v.1 - p.1 * v.0;
        (b * v.0 * v.0 + a * v.1 * v.1 - l * l) / (v.0 * v.0 + v.1 * v.1)
    }
}

// ---------------------------------------------------------------------------
// BilliardSpec/Unfold.lean
// ---------------------------------------------------------------------------
mod unfold_spec {
    use super::*;

    /// `point_of_chart`, `unfold_injective`: `torus::confocal` plus the
    /// quadrant signs reconstruct the point.
    #[test]
    fn chart_and_quadrant_determine_point() {
        let c = cf();
        let (a, b) = (c.a as f64, c.b as f64);
        let mut rng = Rng::new(60);
        for _ in 0..N {
            let (x, y) = (rng.range(-2.5, 2.5), rng.range(-1.5, 1.5));
            let (l1, l2) = torus::confocal(x, y, &c);
            let (l1, l2) = (l1 as f64, l2 as f64);
            let x2 = (a - l1) * (a - l2) / (a - b);
            let y2 = (b - l1) * (b - l2) / (b - a);
            let scale = 1.0 + (x * x + y * y) as f64;
            assert!((x2 - (x * x) as f64).abs() < 2e-5 * scale, "x²: ({x},{y})");
            assert!((y2 - (y * y) as f64).abs() < 2e-5 * scale, "y²: ({x},{y})");
        }
    }

    /// `unfold_b`, `unfold_sign`: crossing the focal segment (`y = 0`, `|x| < c`)
    /// `λ₁` folds (a maximum at `b`), but `ũ₁ = y√((a−b)/(λ₂−b))` moves smoothly
    /// through zero and squares to `b − λ₁`.
    #[test]
    fn focal_fold_unfolds_smoothly() {
        let c = cf();
        let (a, b) = (c.a as f64, c.b as f64);
        for &x in &[-1.2f32, -0.5, 0.3, 1.0] {
            let n = 400;
            let mut prev: Option<f64> = None;
            for k in 0..=n {
                let y = -0.3 + 0.6 * k as f32 / n as f32;
                let (l1, l2) = torus::confocal(x, y, &c);
                let (l1, l2) = (l1 as f64, l2 as f64);
                let u = y as f64 * ((a - b) / (l2 - b)).sqrt();
                assert!((u * u - (b - l1)).abs() < 1e-5, "ũ₁² ≠ b − λ₁ at ({x},{y})");
                assert_eq!(u > 0.0, y > 0.0, "sign");
                if let Some(pu) = prev {
                    let step = u - pu;
                    assert!(
                        step > 0.0 && step < 4e-3,
                        "ũ₁ not smooth/monotone at ({x},{y}): {step}"
                    );
                }
                prev = Some(u);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// BilliardSpec/Rotation.lean
// ---------------------------------------------------------------------------
mod rotation_spec {
    use super::*;
    use billiards::torus::{to_torus, Libration, Oval, TorusCache, TorusParams};

    const BETA: f32 = 2.5;

    fn wrap(d: f32) -> f32 {
        let t = std::f32::consts::TAU;
        let mut d = d % t;
        if d > t / 2.0 {
            d -= t
        }
        if d < -t / 2.0 {
            d += t
        }
        d
    }

    /// `k·W` of an oval.
    fn kw(oval: Option<Oval>) -> f64 {
        let o = oval.expect("non-degenerate oval");
        o.k() as f64 * Libration::new(&o, 512).w_full as f64
    }

    /// `W` of an oval.
    fn w(oval: Option<Oval>) -> f64 {
        Libration::new(&oval.expect("non-degenerate oval"), 512).w_full as f64
    }

    fn start(dom: &domain::Domain, big: f32) -> (Vec2, Vec2) {
        let c = cf();
        [
            vec2(0.2, 0.93),
            vec2(0.05, 0.3),
            vec2(0.1, 0.6),
            vec2(0.6, 0.7),
            vec2(0.02, 0.1),
        ]
        .iter()
        .filter(|p| dom.contains(**p))
        .find_map(|p| {
            billiards::level::fibre(*p, big, &c)
                .points()
                .first()
                .map(|lp| (*p, lp.vel()))
        })
        .expect("a start point on the level")
    }

    /// `orbit_is_straight`, `slope_of_equal_rates`: `to_torus` maps a real
    /// trace to a straight line of slope `k₂W₂/(k₁W₁)`.
    #[test]
    fn torus_orbit_is_a_straight_line() {
        let c = cf();
        let dom = domain::confocal_quad(c, 0.0, BETA);
        for &big in &[0.5f32, 0.8, 1.6, 2.2, 3.0] {
            // θ₁, θ₂ ovals per regime (`torus::map`); slope = k₂W₂/(k₁W₁).
            let (o1, o2) = (
                Oval::lambda1(&c, big, 0.0),
                Oval::lambda2(&c, big, Some(BETA)),
            );
            let pred = if big < c.b {
                kw(o2) / kw(o1)
            } else {
                kw(o1) / kw(o2)
            };
            let mut cache = TorusCache::default();
            let mut prm = TorusParams {
                confocal: &c,
                lam_wall: 0.0,
                beta: Some(BETA),
                sep_eps: 1e-3,
                cache: &mut cache,
            };
            let (p0, v0) = start(&dom, big);
            let mut prev: Option<(f32, f32)> = None;
            let (mut s1, mut s2) = (0.0f64, 0.0f64);
            let mut ratios = vec![];
            for (p, h) in dom.trace(p0, v0, 200) {
                let d = (h - p).normalize();
                for k in 0..50 {
                    let q = p.lerp(h, k as f32 / 50.0);
                    let (t1, t2, _) = to_torus(&PhaseSample::new(q.x, q.y, d.x, d.y), &mut prm);
                    if let Some((a1, a2)) = prev {
                        let (d1, d2) = (wrap(t1 - a1), wrap(t2 - a2));
                        s1 += d1 as f64;
                        s2 += d2 as f64;
                        if d2.abs() > 1e-3 {
                            ratios.push((d1 / d2) as f64);
                        }
                    }
                    prev = Some((t1, t2));
                }
            }
            ratios.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let n = ratios.len();
            let (lo, hi) = (ratios[n / 20], ratios[19 * n / 20]);
            assert!(
                (s1 / s2 - pred).abs() < 0.01 * pred,
                "Λ={big}: global slope {} vs {pred}",
                s1 / s2
            );
            assert!(
                (lo - pred).abs() < 0.01 * pred && (hi - pred).abs() < 0.01 * pred,
                "Λ={big}: local slope in [{lo}, {hi}], want {pred}"
            );
        }
    }

    /// `hit_ratio`: ellipse-wall hits / hyperbola-wall hits → `W₂/W₁`.
    #[test]
    fn wall_hit_ratio_is_the_rotation_number() {
        let c = cf();
        let dom = domain::confocal_quad(c, 0.0, BETA);
        let (ell, hyp) = (confocal(c, 0.0), confocal(c, BETA));
        for &big in &[0.3f32, 0.5, 0.8, 1.6, 2.2] {
            let w1 = w(Oval::lambda1(&c, big, 0.0));
            let w2 = w(Oval::lambda2(&c, big, Some(BETA)));
            let (p0, v0) = start(&dom, big);
            let (mut ne, mut nh) = (0u32, 0u32);
            for (_, hit) in dom.trace(p0, v0, 20000) {
                if ell.eval(hit).abs() < hyp.eval(hit).abs() {
                    ne += 1;
                } else {
                    nh += 1;
                }
            }
            let got = ne as f64 / nh as f64;
            let want = w2 / w1;
            assert!(
                (got - want).abs() < 0.01 * want,
                "Λ={big}: hits {ne}/{nh} = {got}, W₂/W₁ = {want}"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// BilliardSpec/Rounding.lean — proved per-operation bounds
// ---------------------------------------------------------------------------
mod rounding_spec {
    use super::*;

    const U: f64 = 1.0 / (1u64 << 24) as f64;

    fn e4() -> f64 {
        spec::e4(U)
    }

    /// `reflectBound u e₄ V`.
    fn reflect_bound(v: f64) -> f64 {
        spec::reflect_bound(U, e4(), v)
    }

    /// `normalize_error` + `reflect_error` + `offline_error`: on every bounce of
    /// real traces, the f32 `reflect` and the hit `p + dir·t` stay within the
    /// bounds proved in the rounding model.
    #[test]
    fn reflect_and_flight_within_proved_bounds() {
        let c = cf();
        let (a, b) = (c.a as f64, c.b as f64);
        let mut rng = Rng::new(70);
        let doms = [
            domain::confocal_quad(c, 0.0, 2.5),
            domain::confocal_quad(c, -1.0, 2.8),
            domain::confocal_ellipse(c, 0.0),
            billiards::presets::all_presets()[3].domain.clone(),
        ];
        let (mut worst_r, mut worst_l, mut n) = (0.0f64, 0.0f64, 0);
        for dom in &doms {
            for _ in 0..30 {
                let mut p = vec2(rng.range(-1.0, 2.0), rng.range(-0.5, 0.8));
                if !dom.contains(p) {
                    continue;
                }
                let a0 = rng.range(0.0, std::f32::consts::TAU);
                let mut v = vec2(a0.cos(), a0.sin());
                for _ in 0..300 {
                    let dir = v / v.length();
                    let Some((t, idx, hit)) = dom.intersect(p, dir) else {
                        break;
                    };
                    let v2 = dom.reflect(hit, v, idx);
                    let Segment::Quad { curve, .. } = &dom.segments[idx] else {
                        unreachable!()
                    };
                    // offline_error, with the exact unit v̂ of the f32 v.
                    let (vx, vy) = (v.x as f64, v.y as f64);
                    let nv = (vx * vx + vy * vy).sqrt();
                    let vh = (vx / nv, vy / nv);
                    let (px, py) = (p.x as f64, p.y as f64);
                    let dl = (hit.x as f64 - px) * vh.1 - (hit.y as f64 - py) * vh.0;
                    let lb = spec::offline_bound(U, e4(), t as f64, vh.0, vh.1, px, py);
                    assert!(
                        dl.abs() <= lb * (1.0 + 1e-9) + 1e-15,
                        "off-ray {dl:e} > proved {lb:e}"
                    );
                    worst_l = worst_l.max(dl.abs() / lb);
                    // reflect_error (skip corner retro-reflections).
                    if v2 == curve.reflect(hit, v) {
                        let lam = curve.lambda as f64;
                        let (x, y) = (hit.x as f64, hit.y as f64);
                        let g = (2.0 * (b - lam) * x, 2.0 * (a - lam) * y);
                        let ng = (g.0 * g.0 + g.1 * g.1).sqrt();
                        let gh = (-g.0 / ng, -g.1 / ng);
                        let d = vx * gh.0 + vy * gh.1;
                        let r = (vx - 2.0 * d * gh.0, vy - 2.0 * d * gh.1);
                        let bound = reflect_bound(vx.abs().max(vy.abs()));
                        let err = (v2.x as f64 - r.0).abs().max((v2.y as f64 - r.1).abs());
                        assert!(
                            err <= bound * (1.0 + 1e-9) + 1e-15,
                            "reflect {err:e} > proved {bound:e}"
                        );
                        worst_r = worst_r.max(err / bound);
                        n += 1;
                    }
                    p = hit + 1e-4 * v2.normalize();
                    v = v2;
                }
            }
        }
        eprintln!(
            "worst measured / proved: reflect {worst_r:.3}, off-ray {worst_l:.3} over {n} bounces"
        );
        assert!(n > 1000);
    }
}

// ---------------------------------------------------------------------------
// Exact: the real geometry code (`billiards::geom`, the same source production
// runs on f32) evaluated on interval enclosures of ℝ. Each Lean identity
// becomes `0 ∈ enclosure` — no tolerance — and the enclosure must be tight,
// so the check is not vacuous.
// ---------------------------------------------------------------------------
mod exact_spec {
    use super::common::interval::I;
    use super::*;
    use billiards::geom;
    use billiards::real::Real;

    const TIGHT: f64 = 1e-9;

    fn ab() -> (I, I) {
        let c = cf();
        (I::pt(c.a), I::pt(c.b))
    }

    /// `0 ∈ x`, with `x` tight.
    #[track_caller]
    fn zero(x: I, what: &str) {
        assert!(
            x.width() < TIGHT,
            "{what}: enclosure too wide to mean anything: {x:?}"
        );
        assert!(x.contains(0.0), "{what}: 0 ∉ {x:?}");
    }

    fn lam_of(a: I, b: I, p: geom::V2<I>, v: geom::V2<I>) -> I {
        spec::f(a, b, p.0, p.1, v.0, v.1) / spec::energy(v.0, v.1)
    }

    /// Random exact chart point `λ₁ < b < λ₂ < a`, its four corners enclosed.
    fn corners(rng: &mut Rng) -> (I, I, [geom::V2<I>; 4]) {
        let c = cf();
        let (a, b) = ab();
        let l1 = I::pt(rng.range(-2.0, c.b - 0.05));
        let l2 = I::pt(rng.range(c.b + 0.05, c.a - 0.05));
        (
            l1,
            l2,
            geom::intersections(a, b, l1, l2).expect("corner_exists"),
        )
    }

    /// `corner_on_both`: `geom::intersections` lands on both quadrics.
    #[test]
    fn corners_on_both_quadrics_exactly() {
        let (a, b) = ab();
        let mut rng = Rng::new(80);
        for _ in 0..500 {
            let (l1, l2, ps) = corners(&mut rng);
            for p in ps {
                zero(spec::q(a, b, l1, p.0, p.1), "Q_λ₁(corner)");
                zero(spec::q(a, b, l2, p.0, p.1), "Q_λ₂(corner)");
            }
        }
    }

    /// `caustic_reflect`, `energy_reflect`: `geom::reflect` at an exact wall
    /// point preserves Λ and |v| exactly.
    #[test]
    fn reflect_preserves_integrals_exactly() {
        let (a, b) = ab();
        let mut rng = Rng::new(81);
        for _ in 0..500 {
            let (l1, l2, ps) = corners(&mut rng);
            let p = ps[(rng.next_u64() % 4) as usize];
            let v = (I::pt(rng.range(-1.0, 1.0)), I::pt(rng.range(-1.0, 1.0)));
            for wall in [l1, l2] {
                let w = geom::reflect(a, b, wall, p, v);
                zero(lam_of(a, b, p, w) - lam_of(a, b, p, v), "ΔΛ");
                zero(spec::energy(w.0, w.1) - spec::energy(v.0, v.1), "Δ|v|²");
            }
        }
    }

    /// `caustic_tangent_orth`, `tangent_iff`: `geom::velocity_from_caustic`
    /// is ⟂ ∇Q_Λ, and at a point of the caustic it carries exactly Λ.
    #[test]
    fn caustic_tangent_exactly() {
        let c = cf();
        let (a, b) = ab();
        let mut rng = Rng::new(82);
        for _ in 0..500 {
            // A point exactly on the caustic Λ: a corner of (Λ, other).
            let (big, other) = if rng.next_u64().is_multiple_of(2) {
                (
                    rng.range(-1.0, c.b - 0.05),
                    rng.range(c.b + 0.05, c.a - 0.05),
                )
            } else {
                (
                    rng.range(c.b + 0.05, c.a - 0.05),
                    rng.range(-1.0, c.b - 0.05),
                )
            };
            let (lam, oth) = (I::pt(big), I::pt(other));
            let p = geom::intersections(a, b, lam, oth).unwrap()[(rng.next_u64() % 4) as usize];
            let t = geom::velocity_from_caustic(a, b, p, lam, (I::lit(0.3), I::lit(1.0)));
            let g = geom::grad(a, b, lam, p);
            zero(geom::dot(t, g), "t · ∇Q_Λ");
            zero(lam_of(a, b, p, t) - lam, "Λ(p, t) − Λ");
        }
    }

    /// `Q_eq_neg_charPoly`, `charPoly_factor`: `geom::confocal_coords` returns
    /// roots, with the Vieta sum.
    #[test]
    fn confocal_coords_are_roots_exactly() {
        let (a, b) = ab();
        let mut rng = Rng::new(83);
        let mut n = 0;
        for _ in 0..1000 {
            let (x, y) = (I::pt(rng.range(-2.5, 2.5)), I::pt(rng.range(-1.5, 1.5)));
            let (l1, l2) = geom::confocal_coords(a, b, x, y);
            if (l2 - l1).val() < 0.05 {
                continue; // near the foci the root is ill-conditioned: enclosure wide
            }
            zero(spec::q(a, b, l1, x, y), "Q_λ₁(p)");
            zero(spec::q(a, b, l2, x, y), "Q_λ₂(p)");
            zero(l1 + l2 - (a + b - x * x - y * y), "λ₁ + λ₂ − (a + b − r²)");
            n += 1;
        }
        assert!(n > 800);
    }

    /// `Q_along_ray`: every root `geom::intersect_roots` returns is on the quadric.
    #[test]
    fn intersect_roots_are_roots_exactly() {
        let (a, b) = ab();
        let mut rng = Rng::new(84);
        let mut n = 0;
        for _ in 0..1000 {
            let lam = I::pt(rng.range(-2.0, 3.9));
            let p = (I::pt(rng.range(-1.5, 1.5)), I::pt(rng.range(-0.8, 0.8)));
            let d = (I::pt(rng.range(-1.0, 1.0)), I::pt(rng.range(-1.0, 1.0)));
            let (r1, r2) = geom::intersect_roots(a, b, lam, p, d);
            for t in [r1, r2].into_iter().flatten() {
                let hit = (p.0 + t * d.0, p.1 + t * d.1);
                let qh = spec::q(a, b, lam, hit.0, hit.1);
                if qh.width() < TIGHT {
                    zero(qh, "Q(p + t·d)");
                    n += 1;
                } else {
                    assert!(qh.contains(0.0), "Q(p + t·d): 0 ∉ {qh:?}");
                }
            }
        }
        assert!(n > 500, "only {n} tight roots");
    }

    /// `caustic_rust_form`: `geom::caustic` is exactly `F/|v|²`.
    #[test]
    fn caustic_is_f_over_energy_exactly() {
        let (a, b) = ab();
        let mut rng = Rng::new(85);
        for _ in 0..1000 {
            let p = (I::pt(rng.range(-2.0, 2.0)), I::pt(rng.range(-1.0, 1.0)));
            let v = (I::pt(rng.range(-3.0, 3.0)), I::pt(rng.range(-3.0, 3.0)));
            if spec::energy(v.0, v.1).val() < 1e-2 {
                continue;
            }
            zero(
                geom::caustic(a, b, p, v) - lam_of(a, b, p, v),
                "caustic − F/E",
            );
        }
    }

    /// `lamDot` + `chart_speed_sq`, and `reflect_chart`: `geom::lam_dots`
    /// obeys `(λ̇ᵢ(λ₁−λ₂))² = 4P(λᵢ)|v|²`, and a wall flips exactly its own λ̇.
    #[test]
    fn chart_velocities_exactly() {
        let (a, b) = ab();
        let mut rng = Rng::new(86);
        for _ in 0..500 {
            let (l1, l2, ps) = corners(&mut rng);
            let p = ps[(rng.next_u64() % 4) as usize];
            let v = (I::pt(rng.range(-1.0, 1.0)), I::pt(rng.range(-1.0, 1.0)));
            let big = lam_of(a, b, p, v);
            let e = spec::energy(v.0, v.1);
            let (d1, d2) = geom::lam_dots(a, b, p, v, l1, l2);
            for (d, l) in [(d1, l1), (d2, l2)] {
                let lhs = (d * (l1 - l2)).powi(2);
                zero(
                    lhs - I::lit(4.0) * spec::p_cubic(a, b, big, l) * e,
                    "chart speed law",
                );
            }
            let w = geom::reflect(a, b, l1, p, v);
            let (e1, e2) = geom::lam_dots(a, b, p, w, l1, l2);
            zero(e1 + d1, "wall λ₁ flips λ̇₁");
            zero(e2 - d2, "wall λ₁ keeps λ̇₂");
        }
    }
}

// ---------------------------------------------------------------------------
// BilliardSpec/Hooke.lean, BilliardSpec/HookeGenus.lean
// ---------------------------------------------------------------------------
mod hooke_spec {
    use super::*;
    use billiards::geom;
    use billiards::hooke::{self, Flight};

    const KS: [f64; 5] = [0.9, 0.25, 1e-12, -0.2, -0.7];

    fn ab() -> (f64, f64) {
        (cf().a as f64, cf().b as f64)
    }

    fn h2(k: f64, p: (f64, f64), v: (f64, f64)) -> f64 {
        spec::h_energy(k, p.0, p.1, v.0, v.1)
    }

    fn kh(k: f64, p: (f64, f64), v: (f64, f64)) -> f64 {
        let (a, b) = ab();
        spec::k_hooke(a, b, k, p.0, p.1, v.0, v.1)
    }

    fn rel(x: f64, y: f64) -> f64 {
        (x - y).abs() / (1.0 + x.abs().max(y.abs()))
    }

    fn state(rng: &mut Rng) -> ((f64, f64), (f64, f64)) {
        let p = (rng.range(-1.5, 1.5) as f64, rng.range(-0.9, 0.9) as f64);
        let v = (rng.range(-2.0, 2.0) as f64, rng.range(-2.0, 2.0) as f64);
        (p, v)
    }

    /// `Propagator.wronskian`, `hasDerivAt_pos`, `hasDerivAt_vel`, `harmonic`,
    /// `hyperbolic`, `free`: `C² + kS² = 1`, `ẋ = u(t)`, `u̇ = −k x(t)`.
    #[test]
    fn flights_solve_newton() {
        let mut rng = Rng::new(31);
        for &k in &KS {
            let fl = Flight::new(k);
            for _ in 0..200 {
                let (p, v) = state(&mut rng);
                let t = rng.range(0.0, 3.0) as f64;
                let (c, s) = fl.propagator(t);
                assert!(
                    rel(c * c + fl.k() * s * s, 1.0) < 1e-12,
                    "wronskian k={k} t={t}"
                );
                let hstep = 1e-5;
                let (pm, vm) = fl.advance(p, v, t - hstep);
                let (pp, vp) = fl.advance(p, v, t + hstep);
                let (p0, v0) = fl.advance(p, v, t);
                for (d, want) in [
                    ((pp.0 - pm.0) / (2.0 * hstep), v0.0),
                    ((pp.1 - pm.1) / (2.0 * hstep), v0.1),
                    ((vp.0 - vm.0) / (2.0 * hstep), -fl.k() * p0.0),
                    ((vp.1 - vm.1) / (2.0 * hstep), -fl.k() * p0.1),
                ] {
                    assert!(
                        (d - want).abs() < 1e-5 * (1.0 + want.abs()),
                        "k={k}: {d} vs {want}"
                    );
                }
            }
        }
    }

    /// `hEnergy_flow`, `Kh_flow`: a flight keeps `2h` and `K`.
    #[test]
    fn flight_conserves_integrals() {
        let mut rng = Rng::new(32);
        for &k in &KS {
            let fl = Flight::new(k);
            for _ in 0..500 {
                let (p, v) = state(&mut rng);
                let (q, w) = fl.advance(p, v, rng.range(0.0, 2.0) as f64);
                assert!(rel(h2(k, q, w), h2(k, p, v)) < 1e-10, "2h, k={k}");
                assert!(rel(kh(k, q, w), kh(k, p, v)) < 1e-10, "K, k={k}");
            }
        }
    }

    /// `Q_along_hooke` (+ the closed-form solver): every reported hit lies on
    /// its wall, and sampling `Q` along the flight finds no earlier crossing.
    #[test]
    fn wall_hits_are_on_the_wall_and_first() {
        let (a, b) = ab();
        let mut rng = Rng::new(33);
        let dom = domain::confocal_ellipse(cf(), 0.0);
        for &k in &KS {
            let fl = Flight::new(k);
            let mut hits = 0;
            for _ in 0..300 {
                let (p, v) = state(&mut rng);
                if spec::q(a, b, 0.0, p.0, p.1) >= -1e-3 {
                    continue; // start strictly inside
                }
                let best = dom
                    .segments
                    .iter()
                    .filter_map(|s| hooke::segment_hit(s, fl, p, v))
                    .min_by(|x, y| x.t.total_cmp(&y.t));
                let Some(hooke::Hit { t, p: hp, .. }) = best else {
                    // Only a harmonic orbit may miss: then it stays inside.
                    assert!(matches!(fl, Flight::Harmonic { .. }), "k={k}: no hit");
                    let per = fl.period().unwrap();
                    for i in 0..=400 {
                        let (q, _) = fl.advance(p, v, per * i as f64 / 400.0);
                        assert!(spec::q(a, b, 0.0, q.0, q.1) < 1e-9, "k={k}: missed wall");
                    }
                    continue;
                };
                hits += 1;
                assert!(
                    spec::q(a, b, 0.0, hp.0, hp.1).abs() < 1e-9,
                    "k={k}: hit off wall"
                );
                for i in 1..400 {
                    let (q, _) = fl.advance(p, v, t * i as f64 / 400.0);
                    assert!(
                        spec::q(a, b, 0.0, q.0, q.1) < 1e-9,
                        "k={k}: earlier crossing"
                    );
                }
            }
            assert!(hits > 50, "k={k}: only {hits} hits");
        }
    }

    /// `hooke_discriminant`, `hooke_tangent_iff`: at a root `μ` of `Φ`, the
    /// flight touches `Q_μ` (double root): `Q_μ` along the orbit has a zero
    /// maximum or minimum, never a sign change.
    #[test]
    fn caustics_are_roots_of_phi() {
        let (a, b) = ab();
        let mut rng = Rng::new(34);
        let mut checked = 0;
        for &k in &[0.9, 0.25, -0.3] {
            let fl = Flight::new(k);
            for _ in 0..300 {
                let (p, v) = state(&mut rng);
                let (hh, kk) = (h2(k, p, v), kh(k, p, v));
                // Φ(μ) = −kμ² + (k(a+b) − H)μ + (K − kab)
                let (qa, qb, qc) = (-k, k * (a + b) - hh, kk - k * a * b);
                let disc = qb * qb - 4.0 * qa * qc;
                if disc <= 0.0 {
                    continue;
                }
                for mu in [
                    (-qb + disc.sqrt()) / (2.0 * qa),
                    (-qb - disc.sqrt()) / (2.0 * qa),
                ] {
                    if (mu - a).abs() < 1e-2 || (mu - b).abs() < 1e-2 || mu > a {
                        continue;
                    }
                    let phi = spec::phi(a, b, k, hh, kk, mu);
                    assert!(
                        phi.abs() < 1e-8 * (1.0 + kk.abs() + hh.abs()),
                        "Φ(μ) = {phi}"
                    );
                    // Identity: B² − (A − E)(D − kE) = (a−μ)(b−μ)Φ(μ) = 0.
                    let e = (a - mu) * (b - mu);
                    let dsc = spec::hit_b(a, b, mu, p.0, p.1, v.0, v.1).powi(2)
                        - (spec::hit_a(a, b, mu, p.0, p.1) - e)
                            * (spec::hit_d(a, b, mu, v.0, v.1) - k * e);
                    assert!(dsc.abs() < 1e-8 * (1.0 + e.abs()) * (1.0 + kk.abs() + hh.abs()));
                    // Q_μ along the flight keeps one sign.
                    let span = fl.period().unwrap_or(2.0);
                    let (mut lo, mut hi) = (f64::MAX, f64::MIN);
                    for i in 0..=2000 {
                        let (q, _) = fl.advance(p, v, span * i as f64 / 2000.0);
                        let val = spec::q(a, b, mu, q.0, q.1);
                        lo = lo.min(val);
                        hi = hi.max(val);
                    }
                    let scale = 1.0 + hi.abs().max(lo.abs());
                    assert!(
                        lo > -1e-6 * scale || hi < 1e-6 * scale,
                        "k={k} μ={mu}: [{lo}, {hi}]"
                    );
                    checked += 1;
                }
            }
        }
        assert!(checked > 100, "only {checked} caustics checked");
    }

    fn start_inside(dom: &domain::Domain, rng: &mut Rng) -> Option<(Vec2, Vec2)> {
        let (mut lo, mut hi) = (vec2(f32::MAX, f32::MAX), vec2(f32::MIN, f32::MIN));
        for q in dom.sample_boundary(32) {
            lo = lo.min(q);
            hi = hi.max(q);
        }
        for _ in 0..200 {
            let p = vec2(rng.range(lo.x, hi.x), rng.range(lo.y, hi.y));
            if dom.contains(p) {
                let ang = rng.range(0.0, std::f32::consts::TAU);
                let s = rng.range(0.5, 2.0);
                return Some((p, s * vec2(ang.cos(), ang.sin())));
            }
        }
        None
    }

    /// `hooke_integrals_conserved` (with `Kh_reflect`, `hEnergy_reflect`): on
    /// every confocal preset — quadrilaterals and the L — a real
    /// `hooke::trace` keeps `2h` and `K` at every bounce, for both signs of `k`.
    #[test]
    fn trace_conserves_h_and_k_on_every_confocal_preset() {
        let mut rng = Rng::new(35);
        for preset in billiards::presets::all_presets()
            .into_iter()
            .filter(|p| p.is_confocal)
        {
            let dom = &preset.domain;
            let mut bounces = 0;
            for &k in &[0.8f32, 0.2, -0.4] {
                for _ in 0..10 {
                    let (p0, v0) = start_inside(dom, &mut rng).expect("start inside");
                    let arcs = hooke::trace(dom, p0, v0, k, 200);
                    assert!(!arcs.is_empty(), "{}: empty trace", preset.label);
                    bounces += arcs.len() - 1;
                    let (h0, k0) = (
                        h2(k as f64, arcs[0].p, arcs[0].v),
                        kh(k as f64, arcs[0].p, arcs[0].v),
                    );
                    for (i, arc) in arcs.iter().enumerate() {
                        assert!(
                            rel(h2(k as f64, arc.p, arc.v), h0) < 1e-9,
                            "{}: 2h at bounce {i}",
                            preset.label
                        );
                        assert!(
                            rel(kh(k as f64, arc.p, arc.v), k0) < 1e-9,
                            "{}: K at bounce {i}",
                            preset.label
                        );
                    }
                }
            }
            assert!(bounces > 1000, "{}: only {bounces} bounces", preset.label);
        }
    }

    /// `accessible_hooke_elliptic`, `accessible_hooke_hyperbolic`: along a
    /// trace, `Φ(λ₁) ≥ 0` and `Φ(λ₂) ≤ 0` (L-shape included).
    #[test]
    fn trace_stays_in_accessible_region() {
        let (a, b) = ab();
        let mut rng = Rng::new(36);
        for preset in billiards::presets::all_presets()
            .into_iter()
            .filter(|p| p.is_confocal)
        {
            let dom = &preset.domain;
            for &k in &[0.8f32, -0.4] {
                let (p0, v0) = start_inside(dom, &mut rng).unwrap();
                let arcs = hooke::trace(dom, p0, v0, k, 60);
                let (hh, kk) = (
                    h2(k as f64, arcs[0].p, arcs[0].v),
                    kh(k as f64, arcs[0].p, arcs[0].v),
                );
                let tol = 1e-6 * (1.0 + hh.abs() + kk.abs());
                for arc in &arcs {
                    for i in 0..=20 {
                        let (q, _) = arc.flight.advance(arc.p, arc.v, arc.t * i as f64 / 20.0);
                        let (l1, l2) = geom::confocal_coords(a, b, q.0, q.1);
                        if l1 < b - 1e-6 {
                            assert!(
                                spec::phi(a, b, k as f64, hh, kk, l1) > -tol,
                                "{}: Φ(λ₁) < 0",
                                preset.label
                            );
                        }
                        if l2 > b + 1e-6 && l2 < a - 1e-6 {
                            assert!(
                                spec::phi(a, b, k as f64, hh, kk, l2) < tol,
                                "{}: Φ(λ₂) > 0",
                                preset.label
                            );
                        }
                    }
                }
            }
        }
    }

    /// `chart_speed_sq_hooke`, `lamDot_sq_hooke`: `(λ₁ − λ₂)² λ̇ᵢ² = 4R(λᵢ)`,
    /// `λ̇` by finite differences along the real flight.
    #[test]
    fn separated_equation_along_flights() {
        let (a, b) = ab();
        let mut rng = Rng::new(37);
        let mut n = 0;
        for &k in &[0.9, -0.5] {
            let fl = Flight::new(k);
            for _ in 0..400 {
                let (p, v) = state(&mut rng);
                let t = rng.range(0.0, 1.0) as f64;
                let (q, w) = fl.advance(p, v, t);
                let (l1, l2) = geom::confocal_coords(a, b, q.0, q.1);
                if (l2 - l1) < 0.05
                    || (l1 - b).abs() < 0.05
                    || (l2 - b).abs() < 0.05
                    || (a - l2) < 0.05
                {
                    continue; // folds and foci: λ is not smooth there
                }
                let hs = 1e-6;
                let (qp, _) = fl.advance(p, v, t + hs);
                let (qm, _) = fl.advance(p, v, t - hs);
                let (p1, p2) = geom::confocal_coords(a, b, qp.0, qp.1);
                let (m1, m2) = geom::confocal_coords(a, b, qm.0, qm.1);
                let (hh, kk) = (h2(k, q, w), kh(k, q, w));
                for (lam, other, d) in [
                    (l1, l2, (p1 - m1) / (2.0 * hs)),
                    (l2, l1, (p2 - m2) / (2.0 * hs)),
                ] {
                    let lhs = (lam - other).powi(2) * d * d;
                    let rhs = 4.0 * spec::r_quartic(a, b, k, hh, kk, lam);
                    assert!(
                        (lhs - rhs).abs() < 1e-5 * (1.0 + rhs.abs()),
                        "k={k}: {lhs} vs {rhs}"
                    );
                }
                n += 1;
            }
        }
        assert!(n > 200, "only {n} points");
    }

    /// `hooke_k_zero`: with `k = 0` the Hooke trace is the free billiard —
    /// the same bounce points as `Domain::trace`.
    #[test]
    fn k_zero_is_the_free_trace() {
        let mut rng = Rng::new(38);
        for preset in billiards::presets::all_presets()
            .into_iter()
            .filter(|p| p.is_confocal)
        {
            let dom = &preset.domain;
            let (p0, v0) = start_inside(dom, &mut rng).unwrap();
            let free = dom.trace(p0, v0, 8);
            let arcs = hooke::trace(dom, p0, v0, 0.0, 8);
            for (i, (arc, (_, hit))) in arcs.iter().zip(&free).enumerate() {
                let (e, _) = arc.end();
                let d = vec2(e.0 as f32, e.1 as f32).distance(*hit);
                assert!(
                    d < 2e-3 * (1 + i) as f32,
                    "{}: bounce {i} off by {d}",
                    preset.label
                );
            }
        }
    }

    /// `reflex_inter_box`, `genus_inter_box`, `box_component`: Rust's
    /// `molecule::grid::topology` on (random mask) ∩ (box) gives genus
    /// `1 + #reflex corners of the mask strictly inside the box`, and two
    /// boxes with a gap give two components.
    #[test]
    fn genus_of_table_cut_by_box() {
        use billiards::molecule::{topology, Grid};
        let mut rng = Rng::new(39);
        let reflex = |m: &Vec<Vec<bool>>, vi: usize, vj: usize| {
            let get =
                |i: usize, j: usize| m.get(i).and_then(|r| r.get(j)).copied().unwrap_or(false);
            if vi == 0 || vj == 0 {
                return false;
            }
            [
                get(vi - 1, vj - 1),
                get(vi, vj - 1),
                get(vi - 1, vj),
                get(vi, vj),
            ]
            .iter()
            .filter(|&&c| c)
            .count()
                == 3
        };
        let grid = |m: &Vec<Vec<bool>>| Grid {
            xs: (0..=m.len()).map(|i| i as f32).collect(),
            ys: (0..=m[0].len()).map(|j| j as f32).collect(),
            inside: m.clone(),
        };
        let mut checked = 0;
        for _ in 0..400 {
            let (nx, ny) = (5usize, 6usize);
            // An "L" of random arm lengths: full rectangle minus a corner block.
            let (ci, cj) = (
                (rng.range(1.0, 4.0)) as usize,
                (rng.range(1.0, 5.0)) as usize,
            );
            let s: Vec<Vec<bool>> = (0..nx)
                .map(|i| (0..ny).map(|j| i < ci || j < cj).collect())
                .collect();
            let i0 = rng.range(0.0, 3.0) as usize;
            let i1 = (i0 + 1 + rng.range(0.0, 4.0) as usize).min(nx);
            let j0 = rng.range(0.0, 2.0) as usize;
            let j1 = (j0 + 1 + rng.range(0.0, 2.0) as usize).min(ny);
            let j2 = (j1 + 1).min(ny);
            let j3 = (j2 + rng.range(0.0, 3.0) as usize).min(ny);
            let in_box =
                |i: usize, j: usize, lo: usize, hi: usize| i >= i0 && i < i1 && j >= lo && j < hi;
            let one: Vec<Vec<bool>> = (0..nx)
                .map(|i| (0..ny).map(|j| s[i][j] && in_box(i, j, j0, j1)).collect())
                .collect();
            let count_inside = |lo: usize, hi: usize| {
                (0..=nx)
                    .flat_map(|vi| (0..=ny).map(move |vj| (vi, vj)))
                    .filter(|&(vi, vj)| {
                        reflex(&s, vi, vj) && i0 < vi && vi < i1 && lo < vj && vj < hi
                    })
                    .count() as u32
            };
            let t = topology(&grid(&one));
            if t.empty {
                continue;
            }
            assert_eq!(
                t.genus,
                vec![1 + count_inside(j0, j1)],
                "box [{i0},{i1})×[{j0},{j1}), corner ({ci},{cj})"
            );
            // Two boxes with a gap: one surface per box.
            if j3 > j2 {
                let two: Vec<Vec<bool>> = (0..nx)
                    .map(|i| {
                        (0..ny)
                            .map(|j| s[i][j] && (in_box(i, j, j0, j1) || in_box(i, j, j2, j3)))
                            .collect()
                    })
                    .collect();
                let t2 = topology(&grid(&two));
                let second = (i0..i1).any(|i| (j2..j3).any(|j| s[i][j]));
                let mut want = vec![1 + count_inside(j0, j1)];
                if second {
                    want.push(1 + count_inside(j2, j3));
                }
                let mut got = t2.genus.clone();
                got.sort();
                want.sort();
                assert_eq!(got, want, "two boxes");
            }
            checked += 1;
        }
        assert!(checked > 200);
    }
}

// ---------------------------------------------------------------------------
// Hooke levels: start points, torus angles, molecule (`hooke_level`)
// ---------------------------------------------------------------------------
mod hooke_level_spec {
    use super::*;
    use billiards::hooke_level::{self, Chart, HookeView, Level, LevelInfo};
    use std::f64::consts::{PI, TAU};

    fn confocal_presets() -> Vec<billiards::presets::Preset> {
        billiards::presets::all_presets()
            .into_iter()
            .filter(|p| p.is_confocal)
            .collect()
    }

    /// A regular `s` for `(preset, k)`: the middle of the widest gap between
    /// critical values whose level is non-empty.
    fn regular_levels(dom: &domain::Domain, chart: &Chart, k: f32) -> Vec<f32> {
        regular_levels_at(chart, k, hooke_level::energy_for(dom, k))
    }

    fn regular_levels_at(chart: &Chart, k: f32, h2: f64) -> Vec<f32> {
        let m = hooke_level::markers(chart, k, h2);
        m.windows(2)
            .filter(|w| w[0].label == "regular" || w[1].label == "regular")
            .map(|w| 0.5 * (w[0].lam + w[1].lam))
            .collect()
    }

    /// `hooke_level_iff`, `fiber_signs_hooke`: every start velocity is on the
    /// level — its `2h` and `K` are the level's.
    #[test]
    fn starts_are_on_the_level() {
        let mut n = 0;
        for p in confocal_presets() {
            let chart = Chart::of_domain(&p.domain).unwrap();
            for (k, scale) in [(0.6f32, 1.0), (-0.4, 1.0), (0.6, 0.4), (1.5, 0.3)] {
                let h2 = scale * hooke_level::energy_for(&p.domain, k);
                for s in regular_levels_at(&chart, k, h2) {
                    let info = LevelInfo::new(&chart, Level::new(&chart, k as f64, h2, s as f64));
                    for (_, list) in hooke_level::starts_by_surface(&p.domain, &info, 4) {
                        for (q, v) in list {
                            let (x, y, u, w) = (q.x as f64, q.y as f64, v.x as f64, v.y as f64);
                            let (a, b) = (chart.a, chart.b);
                            let hh = spec::h_energy(k as f64, x, y, u, w);
                            let kk = spec::k_hooke(a, b, k as f64, x, y, u, w);
                            assert!((hh - h2).abs() < 1e-4 * h2, "{}: 2h {hh} vs {h2}", p.label);
                            assert!(
                                (kk - s as f64 * h2).abs() < 1e-3 * (1.0 + kk.abs()),
                                "{}: K",
                                p.label
                            );
                            n += 1;
                        }
                    }
                }
            }
        }
        assert!(n > 200, "only {n} starts");
    }

    /// `lamDot_sq_hooke` integrated: along a real trace both torus angles are
    /// continuous (through walls, caustics and the folds of the chart) and
    /// advance *linearly* in `τ = ∫ dt/|λ₁ − λ₂|` — the orbit is a straight
    /// line on the torus.
    #[test]
    fn torus_angles_are_straight_lines() {
        let mut checked = 0;
        for p in confocal_presets() {
            let chart = Chart::of_domain(&p.domain).unwrap();
            for (k, scale) in [
                (0.6f32, 1.0),
                (0.15, 1.0),
                (-0.4, 1.0),
                (0.6, 0.4),
                (1.5, 0.3),
            ] {
                let h2 = scale * hooke_level::energy_for(&p.domain, k);
                for s in regular_levels_at(&chart, k, h2).into_iter().step_by(3) {
                    let info = LevelInfo::new(&chart, Level::new(&chart, k as f64, h2, s as f64));
                    for (_, list) in hooke_level::starts_by_surface(&p.domain, &info, 1) {
                        let (q0, v0) = list[0];
                        if info
                            .angles(q0.x as f64, q0.y as f64, v0.x as f64, v0.y as f64)
                            .is_none()
                        {
                            continue; // genus ≥ 2: no torus
                        }
                        let arcs = billiards::hooke::trace(&p.domain, q0, v0, k, 25);
                        let (mut tau, mut prev): (f64, Option<(f64, f64)>) = (0.0, None);
                        let (mut un1, mut un2) = (0.0, 0.0);
                        let mut samples: Vec<(f64, f64, f64)> = Vec::new();
                        for arc in &arcs {
                            let m = 400;
                            for i in 0..m {
                                let dt = arc.t / m as f64;
                                let (q, w) =
                                    arc.flight.advance(arc.p, arc.v, dt * (i as f64 + 0.5));
                                let (l1, l2) = hooke_level::chart_point(&info.level, q.0, q.1);
                                let Some((t1, t2)) = info.angles(q.0, q.1, w.0, w.1) else {
                                    panic!("{}: k={k} s={s}: trace left the torus family at λ=({l1},{l2}) roots={:?} xs={:?} ys={:?} inside={:?} phi=({},{})", p.label, info.level.roots(), info.grid.xs, info.grid.ys, info.grid.inside, info.level.phi(l1), info.level.phi(l2));
                                };
                                if let Some((p1, p2)) = prev {
                                    let d = |a: f64, b: f64| (a - b + PI).rem_euclid(TAU) - PI;
                                    let (d1, d2) = (d(t1, p1), d(t2, p2));
                                    assert!(
                                        d1.abs() < 0.35 && d2.abs() < 0.35,
                                        "{}: k={k} s={s}: angle jump ({d1:.3}, {d2:.3}) at {q:?}",
                                        p.label
                                    );
                                    un1 += d1;
                                    un2 += d2;
                                }
                                prev = Some((t1, t2));
                                samples.push((tau, un1, un2));
                                tau += dt / (l2 - l1).abs().max(1e-9);
                            }
                        }
                        // Least-squares line through each angle; residual small.
                        for col in [1usize, 2] {
                            let n = samples.len() as f64;
                            let pick = |s: &(f64, f64, f64)| if col == 1 { s.1 } else { s.2 };
                            let (mt, my) = (
                                samples.iter().map(|s| s.0).sum::<f64>() / n,
                                samples.iter().map(pick).sum::<f64>() / n,
                            );
                            let sxy: f64 =
                                samples.iter().map(|s| (s.0 - mt) * (pick(s) - my)).sum();
                            let sxx: f64 = samples.iter().map(|s| (s.0 - mt).powi(2)).sum();
                            let slope = sxy / sxx;
                            let worst = samples
                                .iter()
                                .map(|s| (pick(s) - my - slope * (s.0 - mt)).abs())
                                .fold(0.0, f64::max);
                            assert!(
                                worst < 0.15,
                                "{}: k={k} s={s}: θ{col} off its line by {worst:.3}",
                                p.label
                            );
                        }
                        checked += 1;
                    }
                }
            }
        }
        assert!(checked > 20, "only {checked} tori checked");
    }

    /// `hooke_k_zero`: for small `k` the number of tori on a regular level is
    /// the free billiard's (`TorusRegime::n_tori`) at `Λ = s`.
    #[test]
    fn small_k_counts_match_the_free_billiard() {
        for p in confocal_presets() {
            let Some(st) = billiards::confocal::ConfocalStructure::of_domain(&p.domain) else {
                continue;
            };
            if !(st.is_quadrilateral || st.is_full_ellipse) {
                continue;
            }
            let chart = Chart::of_domain(&p.domain).unwrap();
            for s in regular_levels(&p.domain, &chart, 1e-4) {
                let v = HookeView::build(
                    &p.domain,
                    &chart,
                    1e-4,
                    hooke_level::energy_for(&p.domain, 1e-4),
                    s,
                    false,
                    None,
                );
                assert_eq!(
                    v.surfaces.len() as u32,
                    st.regime(s).n_tori(),
                    "{}: s={s}",
                    p.label
                );
                assert!(v.surfaces.iter().all(|&g| g == 1));
                assert_eq!(
                    v.starts.len(),
                    v.surfaces.len(),
                    "{}: one start per torus",
                    p.label
                );
            }
        }
    }

    /// `genus_inter_box`, `Phi_zero_iff_line`: on the L the strip has genus
    /// jumps for every `k`, and the double torus appears between them.
    #[test]
    fn l_shape_has_genus_jumps_with_a_potential() {
        let p = confocal_presets()
            .into_iter()
            .find(|p| p.label.starts_with("L-shape"))
            .unwrap();
        let chart = Chart::of_domain(&p.domain).unwrap();
        for &k in &[0.5f32, -0.3] {
            let m = hooke_level::markers(&chart, k, hooke_level::energy_for(&p.domain, k));
            assert!(
                m.iter().any(|m| m.label == "genus jump"),
                "k={k}: no genus jump"
            );
            let genus2 = regular_levels(&p.domain, &chart, k).into_iter().any(|s| {
                HookeView::build(
                    &p.domain,
                    &chart,
                    k,
                    hooke_level::energy_for(&p.domain, k),
                    s,
                    false,
                    None,
                )
                .surfaces
                .contains(&2)
            });
            assert!(genus2, "k={k}: no genus-2 level");
        }
    }

    /// Walls and caustics on the torus: a wall or caustic is an end of a
    /// libration, where that coordinate's phase is `0` (lower end) or `π`
    /// (upper end) — so every boundary point lies on a `θ = 0` or `θ = π`
    /// circle of one of the two angles.
    #[test]
    fn boundary_points_lie_on_end_circles() {
        let mut n = 0;
        for p in confocal_presets() {
            let chart = Chart::of_domain(&p.domain).unwrap();
            if !chart.symmetric {
                continue;
            }
            for &k in &[0.6f32, -0.4] {
                for s in regular_levels(&p.domain, &chart, k).into_iter().step_by(4) {
                    let v = HookeView::build(
                        &p.domain,
                        &chart,
                        k,
                        hooke_level::energy_for(&p.domain, k),
                        s,
                        true,
                        None,
                    );
                    for (pt, _) in &v.boundary {
                        let off = |t: f32| {
                            let t = t.rem_euclid(std::f32::consts::TAU);
                            t.min((t - std::f32::consts::PI).abs())
                                .min(std::f32::consts::TAU - t)
                        };
                        let d = off(pt.theta1).min(off(pt.theta2));
                        assert!(
                            d < 0.05,
                            "{}: k={k} s={s}: boundary point off end circles by {d}",
                            p.label
                        );
                        n += 1;
                    }
                }
            }
        }
        assert!(n > 1000, "only {n} boundary points");
    }

    /// The flat picture of the L (`genus_inter_box`): on a genus-2 level the
    /// geometry has one pinch (the reflex corner), a handle beyond the split
    /// with positive depth and thickness, and every trajectory point lies in
    /// the spine or over the handle's attach band — the shape
    /// `pseudo::unified_embed` draws.
    #[test]
    fn l_flat_surface_has_spine_and_handle() {
        let p = confocal_presets()
            .into_iter()
            .find(|p| p.label.starts_with("L-shape"))
            .unwrap();
        let chart = Chart::of_domain(&p.domain).unwrap();
        let k = 0.5f32;
        let mut seen = false;
        for s in regular_levels(&p.domain, &chart, k) {
            let v = HookeView::build(
                &p.domain,
                &chart,
                k,
                hooke_level::energy_for(&p.domain, k),
                s,
                true,
                None,
            );
            let f = v.flat.expect("L levels draw the flat surface");
            let g = &f.geo;
            if !v.surfaces.contains(&2) {
                assert!(
                    g.d1 == 0.0 && g.d2 == 0.0 && g.pinch.is_empty(),
                    "torus level with a handle"
                );
                continue;
            }
            seen = true;
            assert_eq!(g.pinch.len(), 1);
            assert!(g.d1 > 0.0 && g.d2 > 0.0);
            let tol = 1e-3 * (g.u1_extent + g.u2_extent);
            for q in f.trajectories.iter().flatten() {
                assert!(q.u1 >= g.origin.0 - tol && q.u1 <= g.origin.0 + g.u1_extent + tol);
                assert!(q.u2 >= g.origin.1 - tol && q.u2 <= g.origin.1 + g.u2_extent + tol);
                if q.u1 > g.split + tol {
                    assert!(
                        q.u2 >= g.attach.0 - tol && q.u2 <= g.attach.1 + tol,
                        "handle point off its band"
                    );
                }
            }
            assert!(!f.boundary.is_empty());
        }
        assert!(seen, "no genus-2 level");
    }

    /// The tube factor is 0 on a degenerate level, 1 mid-band, and continuous.
    #[test]
    fn collapse_factor_vanishes_at_degenerations() {
        for p in confocal_presets() {
            let chart = Chart::of_domain(&p.domain).unwrap();
            let m = hooke_level::markers(&chart, 0.5, hooke_level::energy_for(&p.domain, 0.5));
            for c in m
                .iter()
                .filter(|m| matches!(m.label, "birth" | "death" | "split/merge"))
            {
                assert!(
                    hooke_level::collapse(&m, c.lam).0 < 1e-6,
                    "{}: {}",
                    p.label,
                    c.label
                );
            }
            let (lo, hi) = (m.first().unwrap().lam, m.last().unwrap().lam);
            let mut prev = hooke_level::collapse(&m, lo).0;
            // Fine steps: a narrow band (e.g. birth → split) is steep but continuous.
            for i in 1..=20000 {
                let f = hooke_level::collapse(&m, lo + (hi - lo) * i as f32 / 20000.0).0;
                assert!((f - prev).abs() < 0.05, "{}: jump in tube factor", p.label);
                prev = f;
            }
        }
    }
}
