use crate::torus::ConfocalParams;
use macroquad::prelude::*;

/// Confocal quadric family:
///
///   (b − λ)·x² + (a − λ)·y² = (a − λ)·(b − λ),   λ ≤ a
///
/// where ∞ > a > b > 0 are fixed constants.
/// The foci are at (±c, 0) with c² = a − b.
///
/// At λ = 0 we get the base ellipse x²/a + y²/b = 1.
/// At λ = b we get the degenerate union of:
///   - the segment [−c, +c] on the x-axis ("degenerate ellipse"), and
///   - the two horizontal rays (−∞, −c] ∪ [+c, ∞) ("degenerate hyperbola").
/// At λ = a we get the vertical segment x = 0, −√b ≤ y ≤ √b.
#[derive(Clone, Copy, Debug)]
pub struct ConfocalQuadric {
    pub a_param: f32, // a
    pub b_param: f32, // b
    pub lambda: f32,  // λ
}

impl ConfocalQuadric {
    /// Semi-focal distance c = √(a − b).
    #[allow(dead_code)]
    pub fn c(&self) -> f32 {
        (self.a_param - self.b_param).sqrt()
    }

    /// Evaluate Q(x, y).  The interior (inside the billiard) is Q(p) < 0.
    #[allow(dead_code)]
    pub fn eval(&self, p: Vec2) -> f32 {
        crate::geom::q(self.a_param, self.b_param, self.lambda, (p.x, p.y))
    }

    /// Gradient ∇Q.
    pub fn grad(&self, p: Vec2) -> Vec2 {
        let g = crate::geom::grad(self.a_param, self.b_param, self.lambda, (p.x, p.y));
        vec2(g.0, g.1)
    }

    pub fn inward_normal(&self, p: Vec2) -> Vec2 {
        let n = crate::geom::inward_normal(self.a_param, self.b_param, self.lambda, (p.x, p.y));
        vec2(n.0, n.1)
    }

    pub fn reflect(&self, p: Vec2, dir: Vec2) -> Vec2 {
        let r = crate::geom::reflect(self.a_param, self.b_param, self.lambda, (p.x, p.y), (dir.x, dir.y));
        vec2(r.0, r.1)
    }

    /// Smallest positive t where ray p + t·dir hits Q = 0.
    pub fn intersect(&self, p: Vec2, dir: Vec2) -> Option<f32> {
        let (t1, t2) = self.intersect_roots(p, dir);
        t1.or(t2)
    }

    /// Both forward (`t > 0`) roots where ray `p + t·dir` hits `Q = 0`, in
    /// ascending order. A ray through a full closed quadric (e.g. the single
    /// ellipse `confocal_ellipse` splits into 4 quadrant arcs) crosses the
    /// *same* underlying curve twice; `intersect` only ever returns the
    /// nearer one, which is right for billiard tracing (the ball is always
    /// inside, so the near wall is the physical hit) but wrong for
    /// ray-casting containment tests, which need every crossing to get
    /// parity right.
    pub fn intersect_roots(&self, p: Vec2, dir: Vec2) -> (Option<f32>, Option<f32>) {
        // Cancellation-free roots (see `geom::intersect_roots`): the textbook
        // `(−qb ± √disc)/2qa` landed hits hundreds of ulps off the wall
        // (`float_spec` in `tests/lean_spec.rs`).
        crate::geom::intersect_roots(self.a_param, self.b_param, self.lambda, (p.x, p.y), (dir.x, dir.y))
    }

    /// Centre of the quadric (∇Q = 0).
    pub fn centre(&self) -> Vec2 {
        vec2(0.0, 0.0)
    }

    /// Whether this quadric is a hyperbola (`b < λ < a`), which has two
    /// branches (x > 0 and x < 0).  Ellipses (`λ < b`) are single-branched.
    pub fn is_hyperbola(&self) -> bool {
        self.lambda > self.b_param
    }

    /// The branch sign `sign(x)` of a point on this quadric.  For a hyperbola
    /// this selects which of the two sheets the point is on; for an ellipse it
    /// is always `+` (single branch).
    pub fn branch_sign(&self, p: Vec2) -> i8 {
        if self.is_hyperbola() {
            if p.x >= 0.0 {
                1
            } else {
                -1
            }
        } else {
            1
        }
    }

    /// Intersection points of two confocal quadrics with the same a, b.
    /// Returns 4 points [tr, br, bl, tl] when they exist.
    pub fn intersections(l1: &Self, l2: &Self) -> Option<[Vec2; 4]> {
        // Cramer's rule on the linear system in (x², y²); derivation in
        // `lean/BilliardSpec/Confocal.lean` (`corner_on_both`, `corner_exists`).
        crate::geom::intersections(l1.a_param, l1.b_param, l1.lambda, l2.lambda)
            .map(|ps| ps.map(|p| vec2(p.0, p.1)))
    }

    /// Sample points on this quadric by casting rays from the origin.
    #[allow(dead_code)]
    pub fn sample_boundary(&self, n: usize) -> Vec<Vec2> {
        (0..n)
            .filter_map(|i| {
                let angle = 2.0 * std::f32::consts::PI * i as f32 / n as f32;
                let dir = vec2(angle.cos(), angle.sin());
                self.intersect(vec2(0.0, 0.0), dir).map(|t| dir * t)
            })
            .collect()
    }

    /// Velocity tangent to the caustic quadric Q_Λ(x,y) = 0 at point p.
    ///
    /// The tangent direction at p is perpendicular to ∇Q_Λ(p), so:
    ///   v = ± normalize( ∇Q_Λ(p) × (0,0,1) )  =  ± normalize( -∂Q/∂y, ∂Q/∂x )
    ///
    /// Gradient of the caustic: (2(b-Λ)x, 2(a-Λ)y)
    /// Tangent: (-(a-Λ)y, (b-Λ)x)  — rotates gradient 90° CW.
    ///
    /// We pick the sign closest to `hint_dir`.
    pub fn velocity_from_caustic(cf: ConfocalParams, p: Vec2, lambda: f32, hint_dir: Vec2) -> Vec2 {
        let t = crate::geom::velocity_from_caustic(cf.a, cf.b, (p.x, p.y), lambda, (hint_dir.x, hint_dir.y));
        vec2(t.0, t.1)
    }
}

// ---------------------------------------------------------------------------
// Convenience constructors
// ---------------------------------------------------------------------------

/// Create a confocal quadric: (b − λ)x² + (a − λ)y² = (a − λ)(b − λ).
pub fn confocal(cf: ConfocalParams, lambda: f32) -> ConfocalQuadric {
    ConfocalQuadric {
        a_param: cf.a,
        b_param: cf.b,
        lambda,
    }
}

/// Given an ellipse (λ₁) and a hyperbola (λ₂) from the same confocal family,
/// return 4 arcs `[(from, to, quadric)]` in CCW order:
///   0 = top (ellipse, right → left), 1 = left (hyperbola, top → bottom),
///   2 = bottom (ellipse, left → right), 3 = right (hyperbola, bottom → top).
pub fn quadrilateral_arcs(
    cf: ConfocalParams,
    lambda_ell: f32,
    lambda_hyp: f32,
) -> Vec<(Vec2, Vec2, ConfocalQuadric)> {
    let ell = confocal(cf, lambda_ell);
    let hyp = confocal(cf, lambda_hyp);

    let pts = ConfocalQuadric::intersections(&ell, &hyp)
        .expect("The two confocal quadrics must intersect");

    let [tr, br, bl, tl] = pts;

    vec![
        (tr, tl, ell), // top: ellipse right → left
        (tl, bl, hyp), // left: hyperbola top → bottom
        (bl, br, ell), // bottom: ellipse left → right
        (br, tr, hyp), // right: hyperbola bottom → top
    ]
}
