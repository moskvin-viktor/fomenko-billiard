use crate::quadratic::ConfocalQuadric;
use crate::torus::ConfocalParams;
use macroquad::prelude::*;

/// A single smooth piece of the boundary.
#[derive(Clone, Debug)]
pub enum Segment {
    /// Straight wall from `a` to `b`.
    Line { a: Vec2, b: Vec2 },
    /// Confocal quadric arc from `a` to `b`.
    /// Only intersections that lie between the two endpoints are accepted.
    Quad {
        curve: ConfocalQuadric,
        a: Vec2,
        b: Vec2,
    },
}

impl Segment {
    /// Endpoint `b` of this segment (the corner shared with the next segment).
    pub fn end(&self) -> Vec2 {
        match self {
            Segment::Line { b, .. } | Segment::Quad { b, .. } => *b,
        }
    }

    pub fn inward_normal(&self, p: Vec2) -> Vec2 {
        match self {
            Segment::Line { a, b } => {
                let d = *b - *a;
                vec2(-d.y, d.x).normalize()
            }
            Segment::Quad { curve, .. } => curve.inward_normal(p),
        }
    }

    pub fn reflect(&self, p: Vec2, dir: Vec2) -> Vec2 {
        match self {
            Segment::Line { .. } => {
                let n = self.inward_normal(p);
                dir - 2.0 * dir.dot(n) * n
            }
            Segment::Quad { curve, .. } => curve.reflect(p, dir),
        }
    }

    /// Count how many times the ray `p + t·dir` (`t > 0`) crosses this
    /// segment. Used by `Domain::contains`'s parity test, which — unlike
    /// billiard tracing — needs *every* crossing, not just the nearest: a
    /// ray through a domain wall built from a single closed quadric (e.g.
    /// `confocal_ellipse`'s 4 quadrant arcs sharing one curve) can cross that
    /// curve twice, and `Segment::intersect` only ever surfaces the nearer
    /// root.
    fn count_ray_crossings(&self, p: Vec2, dir: Vec2) -> usize {
        match self {
            Segment::Line { .. } => usize::from(
                self.intersect(p, dir)
                    .map(|(t, _, _)| t > 1e-8)
                    .unwrap_or(false),
            ),
            Segment::Quad { curve, a, b } => {
                let (r1, r2) = curve.intersect_roots(p, dir);
                [r1, r2]
                    .into_iter()
                    .flatten()
                    .filter(|&t| t > 1e-8 && on_arc(p + dir * t, *a, *b, curve))
                    .count()
            }
        }
    }

    /// Intersect ray `p + t.dir` with the segment.
    /// Returns `(t, hit, s)` where s is normalised position along the segment.
    pub fn intersect(&self, p: Vec2, dir: Vec2) -> Option<(f32, Vec2, f32)> {
        match self {
            Segment::Line { a, b } => {
                let ab = *b - *a;
                let denom = dir.x * ab.y - dir.y * ab.x;
                if denom.abs() < 1e-12 {
                    return None;
                }
                let ap = *a - p;
                let t = (ap.x * ab.y - ap.y * ab.x) / denom;
                let s = (ap.x * dir.y - ap.y * dir.x) / denom;
                if (0.0..=1.0).contains(&s) && t > 1e-8 {
                    Some((t, p + dir * t, s))
                } else {
                    None
                }
            }
            Segment::Quad { curve, a, b } => {
                let t = curve.intersect(p, dir)?;
                let hit = p + dir * t;
                if !on_arc(hit, *a, *b, curve) {
                    return None;
                }
                let s = arc_frac(hit, *a, *b, curve);
                Some((t, hit, s))
            }
        }
    }
}

/// True if `x` lies between `a` and `b` (inclusive), using the ordered pair.
fn between(x: f32, a: f32, b: f32) -> bool {
    let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
    x >= lo - 1e-4 && x <= hi + 1e-4
}

/// Shift `theta` by a multiple of `2π` so it lies within `π` of `reference`.
///
/// `atan2` only returns the principal range `(-π, π]`, so a conic-angle arc
/// that crosses the branch cut (e.g. a quadrant-III arc of a full ellipse,
/// which runs from `θ=π` down through `θ=-π` to `θ=-π/2`) reads as
/// non-monotonic if the raw `atan2` values are compared directly. Unwrapping
/// every angle to the branch nearest its arc's start point restores
/// monotonicity for any arc under half a turn (true of every quadric arc used
/// in this crate).
fn unwrap_near(theta: f32, reference: f32) -> f32 {
    let two_pi = std::f32::consts::TAU;
    let mut t = theta;
    while t - reference > std::f32::consts::PI {
        t -= two_pi;
    }
    while t - reference < -std::f32::consts::PI {
        t += two_pi;
    }
    t
}

/// Conic parameter angle `θ` on an ellipse `x = √(a−λ) cos θ, y = √(b−λ) sin θ`.
fn ellipse_angle(curve: &ConfocalQuadric, p: Vec2) -> f32 {
    let ca = (curve.a_param - curve.lambda).max(1e-30).sqrt();
    let cb = (curve.b_param - curve.lambda).max(1e-30).sqrt();
    (p.y / cb).atan2(p.x / ca)
}

/// Whether `hit` lies on the quadric arc from `a` to `b`, insensitive to the
/// polar angle from the origin.
///
/// For a hyperbola (`b < λ < a`) we restrict to the branch of the endpoints
/// (sign(x)) and use that `y` is monotone along a branch.  For an ellipse
/// (`λ < b`) we use the conic parameter angle `θ` with
/// `x = √(a−λ) cos θ, y = √(b−λ) sin θ` — the polar angle is *not* an affine
/// function of `θ` unless `a−λ = b−λ`, which is why the old origin-angle test
/// was wrong.  Both endpoints' coordinates are single-quadrant for the tables
/// in this crate; when they straddle quadrants the range test below still
/// holds because the arc spans monotonically.
pub(crate) fn on_arc(hit: Vec2, a: Vec2, b: Vec2, curve: &ConfocalQuadric) -> bool {
    if curve.is_hyperbola() {
        // Same branch, then y monotone along the branch.
        return curve.branch_sign(hit) == curve.branch_sign(a) && between(hit.y, a.y, b.y);
    }
    let ta = ellipse_angle(curve, a);
    let tb = unwrap_near(ellipse_angle(curve, b), ta);
    let th = unwrap_near(ellipse_angle(curve, hit), ta);
    between(th, ta, tb)
}

/// Normalised position `s ∈ [0, 1]` along the arc `a → b`.
fn arc_frac(hit: Vec2, a: Vec2, b: Vec2, curve: &ConfocalQuadric) -> f32 {
    if curve.is_hyperbola() {
        // y is monotone along a branch.
        if (b.y - a.y).abs() < 1e-9 {
            0.5
        } else {
            ((hit.y - a.y) / (b.y - a.y)).clamp(0.0, 1.0)
        }
    } else {
        // Ellipse: monotone in conic angle θ.
        let ta = ellipse_angle(curve, a);
        let tb = unwrap_near(ellipse_angle(curve, b), ta);
        let th = unwrap_near(ellipse_angle(curve, hit), ta);
        if (ta - tb).abs() < 1e-9 {
            0.5
        } else {
            ((th - ta) / (tb - ta)).clamp(0.0, 1.0)
        }
    }
}

// ---------------------------------------------------------------------------
// Domain
// ---------------------------------------------------------------------------
#[derive(Clone)]
pub struct Domain {
    pub segments: Vec<Segment>,
}

impl Domain {
    pub fn new(segments: Vec<Segment>) -> Self {
        Self { segments }
    }

    /// Every vertex of the (closed) boundary loop: segment `i`'s endpoint `b`
    /// is the same point as segment `i+1`'s start `a`, wrapping around, so
    /// this is exactly one corner per segment. (A `windows(2)` walk here
    /// would silently drop the corner between the last and first segment —
    /// see the same fix in `reflect`.)
    pub fn corners(&self) -> Vec<Vec2> {
        self.segments.iter().map(Segment::end).collect()
    }

    pub fn contains(&self, point: Vec2) -> bool {
        // Try multiple ray directions for robustness in non-convex domains.
        // Single-direction ray casting can miss boundaries when the ray
        // grazes past a vertex (e.g. L-shape's top-right corner).
        for &ray_dir in &[
            vec2(1.0, 0.0),
            vec2(0.0, -1.0),
            vec2(0.5, -0.866),
            vec2(-0.5, -0.866),
        ] {
            let mut crossings = 0;
            for seg in &self.segments {
                crossings += seg.count_ray_crossings(point, ray_dir);
            }
            if crossings % 2 == 1 {
                return true;
            }
        }
        false
    }

    pub fn intersect(&self, p: Vec2, dir: Vec2) -> Option<(f32, usize, Vec2)> {
        let mut best: Option<(f32, usize, Vec2)> = None;
        for (i, seg) in self.segments.iter().enumerate() {
            if let Some((t, hit, _)) = seg.intersect(p, dir) {
                match &best {
                    Some((best_t, _, _)) if t >= *best_t => {}
                    _ => best = Some((t, i, hit)),
                }
            }
        }
        best
    }

    /// Whether `p` is (within float roundoff of) a right-angle corner of the
    /// boundary, where `reflect` retro-reflects (`-dir`): the composition of
    /// the mirrors in two perpendicular walls. Shared with `hooke::trace`.
    pub fn at_right_angle_corner(&self, p: Vec2) -> bool {
        // π/2 corner handling. Pair segment `i` with segment `i+1` (wrapping
        // around) so the vertex closing the loop — between the last and
        // first segments — is included; a `windows(2)` walk drops it, which
        // let a ball hitting a square's corner reflect off only one wall and
        // exit through the other (e.g. `square()`'s (-1,-1), or
        // `lshape_poly()`'s (0,0)).
        //
        // Tight on purpose: a genuine corner-aimed shot lands within ~1e-7 of
        // the vertex (float roundoff only), while a generic near-miss lands
        // within 1e-5–1e-4. Check distance first so normal bounces do zero
        // allocations and skip normal/angle computation entirely.
        const CORNER_EPS: f32 = 1e-6;
        let n = self.segments.len();
        for i in 0..n {
            let seg0 = &self.segments[i];
            let corner = seg0.end();
            if p.distance_squared(corner) < CORNER_EPS * CORNER_EPS {
                let seg1 = &self.segments[(i + 1) % n];
                let n1 = seg0.inward_normal(corner);
                let n2 = seg1.inward_normal(corner);
                let angle = n1.angle_between(n2).abs();
                return (angle - std::f32::consts::FRAC_PI_2).abs() < 0.1;
            }
        }
        false
    }

    pub fn reflect(&self, p: Vec2, dir: Vec2, segment_idx: usize) -> Vec2 {
        if self.at_right_angle_corner(p) {
            return -dir;
        }
        self.segments[segment_idx].reflect(p, dir)
    }

    pub fn trace(&self, mut p: Vec2, mut v: Vec2, max_steps: usize) -> Vec<(Vec2, Vec2)> {
        let mut segs = Vec::with_capacity(max_steps);
        for _ in 0..max_steps {
            let speed = v.length();
            if speed < 1e-12 {
                break;
            }
            let dir = v / speed;
            let (_t, idx, hit) = match self.intersect(p, dir) {
                Some(r) => r,
                None => break,
            };
            segs.push((p, hit));
            let v2 = self.reflect(hit, v, idx);
            let p2 = hit + 1e-4 * v2.normalize();
            // Debug builds: Λ may only drift by the proved f32 budget
            // (`crate::budget`, Lean `Perturbation.lean`).
            #[cfg(debug_assertions)]
            if let Segment::Quad { curve, .. } = &self.segments[idx] {
                let c = crate::budget::Bounce {
                    curve,
                    p,
                    v,
                    t: _t,
                    hit,
                    v2,
                    p2,
                }
                .check();
                debug_assert!(
                    c.ok(),
                    "bounce at {hit:?} outside its proved f32 bounds: {c:?}"
                );
            }
            v = v2;
            p = p2;
        }
        segs
    }

    /// Sample boundary points for drawing. Returns them in order.
    pub fn sample_boundary(&self, n: usize) -> Vec<Vec2> {
        let mut pts = Vec::new();
        for seg in &self.segments {
            match seg {
                Segment::Line { a, b } => {
                    pts.push(*a);
                    pts.push(*b);
                }
                Segment::Quad { curve, a, b } => {
                    pts.extend(sample_wall_arc(curve, *a, *b, n));
                }
            }
        }
        pts
    }
}

/// Sample a confocal-quadric wall arc (`curve` between endpoints `a` and `b`)
/// into `n` steps (inclusive of both ends), parameterized by the **conic
/// parameter** rather than the polar angle from the origin.
///
/// For an ellipse the conic angle `θ` (`x = √(a−λ) cos θ, y = √(b−λ) sin θ`) is
/// monotonic along a single-quadrant arc; for a hyperbola the branch's `y` is
/// monotonic and `x` follows the branch.
pub fn sample_wall_arc(curve: &ConfocalQuadric, a: Vec2, b: Vec2, n: usize) -> Vec<Vec2> {
    let lam = curve.lambda;
    let ca = (curve.a_param - lam).max(1e-30);
    if curve.is_hyperbola() {
        // Branch x≥0 (or x<0): x²/(a−λ) − y²/(λ−b) = 1,
        // so x = ±√(ca)·√(1 + y²/(λ−b)), y monotone between endpoints.
        let d = (lam - curve.b_param).max(1e-30);
        let sign = if a.x >= 0.0 { 1.0 } else { -1.0 };
        let (y0, y1) = (a.y, b.y);
        let steps = n.max(3);
        let mut pts = Vec::with_capacity(steps + 1);
        for i in 0..=steps {
            let t = i as f32 / steps as f32;
            let y = y0 + (y1 - y0) * t;
            let x = sign * (ca * (1.0 + y * y / d)).max(0.0).sqrt();
            pts.push(vec2(x, y));
        }
        pts
    } else {
        // Ellipse: conic angle θ.
        let cb = (curve.b_param - lam).max(1e-30);
        let t0 = ellipse_angle(curve, a);
        let t1 = unwrap_near(ellipse_angle(curve, b), t0);
        let steps = n.max(3);
        let mut pts = Vec::with_capacity(steps + 1);
        let (ra, rb) = (ca.sqrt(), cb.sqrt());
        for i in 0..=steps {
            let f = i as f32 / steps as f32;
            let th = t0 + (t1 - t0) * f;
            pts.push(vec2(ra * th.cos(), rb * th.sin()));
        }
        pts
    }
}

// ---------------------------------------------------------------------------
// Convenience constructors
// ---------------------------------------------------------------------------

/// Build a confocal quadrilateral domain from an ellipse (λ₁) and
/// a hyperbola (λ₂) of the same confocal family `cf`.
pub fn confocal_quad(cf: ConfocalParams, lambda_ell: f32, lambda_hyp: f32) -> Domain {
    let arcs = crate::quadratic::quadrilateral_arcs(cf, lambda_ell, lambda_hyp);
    Domain::new(
        arcs.iter()
            .map(|(from, to, curve)| Segment::Quad {
                curve: *curve,
                a: *from,
                b: *to,
            })
            .collect(),
    )
}

/// Build a full-ellipse domain: the single confocal ellipse `λ = lambda_ell`
/// (no hyperbola walls).  This is the classical confocal-ellipse billiard whose
/// phase manifold is two tori below the focal separatrix and one torus above
/// (the A–B–A molecule).
pub fn confocal_ellipse(cf: ConfocalParams, lambda_ell: f32) -> Domain {
    let ell = crate::quadratic::confocal(cf, lambda_ell);
    // The full ellipse is a single closed quadric arc; sample its 4 quadrant
    // arcs so `intersect`/`reflect` see a closed boundary.
    let a = cf.a;
    let b = cf.b;
    let ca = (a - lambda_ell).max(1e-30).sqrt();
    let cb = (b - lambda_ell).max(1e-30).sqrt();
    let pts = [
        vec2(ca, 0.0),  // right
        vec2(0.0, cb),  // top
        vec2(-ca, 0.0), // left
        vec2(0.0, -cb), // bottom
    ];
    let quad = |from: Vec2, to: Vec2| Segment::Quad {
        curve: ell,
        a: from,
        b: to,
    };
    Domain::new(vec![
        quad(pts[0], pts[1]),
        quad(pts[1], pts[2]),
        quad(pts[2], pts[3]),
        quad(pts[3], pts[0]),
    ])
}

/// Standard L-shape from the pseudo-integrable doc (§2): the region
/// `([0, α₁] × [β₁, β₃]) ∪ ([0, α₂] × [β₁, β₂])` in the (λ₁, λ₂) chart, with
/// `0 < α₁ < α₂ < b < β₁ < β₂ < β₃ < a`.
///
/// An **in-quadrant** table (strictly inside x>0, y>0) so the λ-chart is 1:1
/// (no fold labels needed).  Six corners: five convex, one reflex at
/// `(λ₁, λ₂) = (α₁, β₂)`.
///
/// Walls (CCW):
///   1. outer ellipse λ₁=0 (tall leg's left),
///   2. hyperbola β₁ (base bottom),
///   3. ellipse α₂ (base right),
///   4. hyperbola β₂ (step — top of the base),
///   5. ellipse α₁ (tall leg's right),
///   6. hyperbola β₃ (top).
pub fn confocal_lshape_standard(
    cf: ConfocalParams,
    alpha1: f32,
    alpha2: f32,
    beta1: f32,
    beta2: f32,
    beta3: f32,
) -> Domain {
    let a = cf.a;
    let b = cf.b;

    let q = |lam| ConfocalQuadric {
        a_param: a,
        b_param: b,
        lambda: lam,
    };
    let ell_outer = q(0.0);
    let ell_alpha1 = q(alpha1);
    let ell_alpha2 = q(alpha2);
    let hyp_beta1 = q(beta1);
    let hyp_beta2 = q(beta2);
    let hyp_beta3 = q(beta3);

    // Corner at the intersection of an ellipse and a hyperbola: take the
    // top-right image (x>0, y>0), which is the one in the first quadrant.
    let corner = |ell: &ConfocalQuadric, hyp: &ConfocalQuadric| {
        ConfocalQuadric::intersections(ell, hyp).expect("confocal intersection")[0]
    };

    // Six corners, labelled by the (ellipse, hyperbola) walls meeting there.
    let tl0 = corner(&ell_outer, &hyp_beta1); // (λ₁, λ₂) = (0, β₁)
    let br_base = corner(&ell_alpha2, &hyp_beta1); // (α₂, β₁)
    let tr_base = corner(&ell_alpha2, &hyp_beta2); // (α₂, β₂)
    let reflex = corner(&ell_alpha1, &hyp_beta2); // (α₁, β₂) — reflex corner
    let tr_tall = corner(&ell_alpha1, &hyp_beta3); // (α₁, β₃)
    let tl_tall = corner(&ell_outer, &hyp_beta3); // (0, β₃)

    Domain::new(vec![
        // 1. Hyperbola β₁, outer ellipse → α₂-ellipse (base bottom)
        Segment::Quad {
            curve: hyp_beta1,
            a: tl0,
            b: br_base,
        },
        // 2. Ellipse α₂, from β₁ up to β₂ (base right)
        Segment::Quad {
            curve: ell_alpha2,
            a: br_base,
            b: tr_base,
        },
        // 3. Hyperbola β₂, from (α₂,β₂) back to (α₁,β₂) (step)
        Segment::Quad {
            curve: hyp_beta2,
            a: tr_base,
            b: reflex,
        },
        // 4. Ellipse α₁, from β₂ up to β₃ (tall leg right)
        Segment::Quad {
            curve: ell_alpha1,
            a: reflex,
            b: tr_tall,
        },
        // 5. Hyperbola β₃, from (α₁,β₃) to (0,β₃) (top)
        Segment::Quad {
            curve: hyp_beta3,
            a: tr_tall,
            b: tl_tall,
        },
        // 6. Outer ellipse, from (0,β₃) down to (0,β₁) (left wall, closes)
        Segment::Quad {
            curve: ell_outer,
            a: tl_tall,
            b: tl0,
        },
    ])
}

/// Simple axis-aligned square domain.
pub fn square() -> Domain {
    Domain::new(vec![
        Segment::Line {
            a: vec2(-1.0, -1.0),
            b: vec2(1.0, -1.0),
        },
        Segment::Line {
            a: vec2(1.0, -1.0),
            b: vec2(1.0, 1.0),
        },
        Segment::Line {
            a: vec2(1.0, 1.0),
            b: vec2(-1.0, 1.0),
        },
        Segment::Line {
            a: vec2(-1.0, 1.0),
            b: vec2(-1.0, -1.0),
        },
    ])
}

/// L-shape polyline.
pub fn lshape_poly() -> Domain {
    Domain::new(vec![
        Segment::Line {
            a: vec2(0.0, 0.0),
            b: vec2(2.0, 0.0),
        },
        Segment::Line {
            a: vec2(2.0, 0.0),
            b: vec2(2.0, 1.0),
        },
        Segment::Line {
            a: vec2(2.0, 1.0),
            b: vec2(1.0, 1.0),
        },
        Segment::Line {
            a: vec2(1.0, 1.0),
            b: vec2(1.0, 2.0),
        },
        Segment::Line {
            a: vec2(1.0, 2.0),
            b: vec2(0.0, 2.0),
        },
        Segment::Line {
            a: vec2(0.0, 2.0),
            b: vec2(0.0, 0.0),
        },
    ])
}
