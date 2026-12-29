use crate::level::{fibre, LevelPoint};
use macroquad::prelude::*;

/// A 3D phase space point (x, y, θ/π) where θ = atan2(vy, vx)
/// is the velocity direction angle, normalized to [-1, 1].
///
/// The torus angles `theta1`, `theta2` and `torus_index` are precomputed at
/// sampling time (once per trajectory, sharing a `TorusCache`) so the renderer
/// never rebuilds the expensive quadrature splines per point.
#[derive(Clone, Copy, Debug)]
pub struct PhasePoint {
    pub x: f32,
    pub y: f32,
    pub theta: f32,  // θ/π ∈ [-1, 1]
    pub theta1: f32, // torus phase on the first oval, ∈ [0, 2π)
    pub theta2: f32, // torus phase on the second oval, ∈ [0, 2π)
    pub torus_index: u32,
}

/// The stride for drawing a cloud of `n` points under a `budget` cap, so the
/// drawn set `0, step, 2·step, …` has at most `budget` elements.
///
/// This bounds the per-frame `draw_circle` cost when orbiting (the profiled
/// ~150K-point wall): larger clouds are decimated, small clouds keep every
/// point (`step = 1`).
///
/// Returns the smallest `step ≥ 1` with `⌊n/step⌋ + 1 ≤ budget`.
pub fn decimation_step(n: usize, budget: usize) -> usize {
    assert!(budget >= 1, "budget must be >= 1");
    if n == 0 || n <= budget {
        return 1;
    }
    // Need ⌊n/step⌋ + 1 ≤ budget  ⇒  n/step < budget  ⇒  step > n/budget.
    // The smallest such integer is ⌊n/budget⌋ + 1.
    (n / budget).max(1) + 1
}

// ----------------------------------------------------------------
// 3D orbit camera
// ----------------------------------------------------------------
pub struct OrbitCamera3 {
    /// Rotation around vertical axis (yaw), in radians.
    azimuth: f32,
    /// Rotation around horizontal axis (pitch), in radians.
    elevation: f32,
    /// Distance from origin.
    distance: f32,
    /// Last mouse position for drag tracking.
    last_mouse: Option<Vec2>,
    /// Whether the user is currently dragging.
    dragging: bool,
}

impl Default for OrbitCamera3 {
    fn default() -> Self {
        Self::new()
    }
}

/// Precomputed orthonormal camera basis for projecting many points per frame
/// without recomputing `sin`/`cos` and `normalize()` per point.
#[derive(Clone, Copy, Debug)]
pub struct CameraBasis {
    pos: Vec3,
    right: Vec3,
    up: Vec3,
    look: Vec3,
}

impl CameraBasis {
    /// Project a 3D world point to `(screen_x, screen_y, depth)`.
    pub fn project(&self, p: Vec3, win_w: f32, win_h: f32) -> Vec3 {
        let d = p - self.pos;
        let sx = d.dot(self.right);
        let sy = d.dot(self.up);
        let sz = d.dot(self.look); // depth (negative = in front of camera)

        let fov = 1.5;
        let near = 0.1;
        let scale = fov / (sz + near).max(0.1);

        let screen_x = win_w / 2.0 + sx * scale * win_h / 2.0;
        let screen_y = win_h / 2.0 - sy * scale * win_h / 2.0;
        vec3(screen_x, screen_y, sz)
    }
}

impl OrbitCamera3 {
    pub fn new() -> Self {
        Self {
            azimuth: -0.6,
            elevation: 0.5,
            distance: 3.2,
            last_mouse: None,
            dragging: false,
        }
    }

    /// Handle mouse input for orbit control. Call once per frame.
    pub fn handle_input(&mut self) {
        let (mx, my) = (mouse_position().0, mouse_position().1);
        let mouse = vec2(mx, my);

        // Scroll to zoom
        let scroll = mouse_wheel();
        self.distance = (self.distance - scroll.1 * 0.3).clamp(1.5, 20.0);

        // Right-click drag to orbit
        if is_mouse_button_pressed(MouseButton::Right) {
            self.dragging = true;
            self.last_mouse = Some(mouse);
        }
        if is_mouse_button_released(MouseButton::Right) {
            self.dragging = false;
            self.last_mouse = None;
        }

        if self.dragging {
            if let Some(last) = self.last_mouse {
                let dx = mouse.x - last.x;
                let dy = mouse.y - last.y;
                self.azimuth -= dx * 0.008;
                self.elevation = (self.elevation + dy * 0.008).clamp(-1.4, 1.4);
            }
            self.last_mouse = Some(mouse);
        }
    }

    /// Precompute the camera's position and orthonormal basis once per draw.
    pub fn basis(&self) -> CameraBasis {
        let (se, ce) = self.elevation.sin_cos();
        let (sa, ca) = self.azimuth.sin_cos();
        let pos = vec3(
            self.distance * ce * sa,
            self.distance * se,
            self.distance * ce * ca,
        );
        let look = (-pos).normalize();
        let right = look.cross(vec3(0.0, 1.0, 0.0)).normalize();
        let up = right.cross(look).normalize();
        CameraBasis {
            pos,
            right,
            up,
            look,
        }
    }

    /// Project a 3D point (world coordinates) to screen coordinates.
    /// Returns (screen_x, screen_y, depth) where depth is used for z-sorting.
    pub fn project(&self, p: Vec3, win_w: f32, win_h: f32) -> Vec3 {
        self.basis().project(p, win_w, win_h)
    }

    /// A cheap fingerprint of the camera state, used to detect when the cached
    /// torus render must be regenerated (orbit/zoom changed).
    pub fn state_key(&self) -> (f32, f32, f32) {
        (self.azimuth, self.elevation, self.distance)
    }
}

// ----------------------------------------------------------------
// Phase space sampling
// ----------------------------------------------------------------

/// Ray-march a trajectory and emit `per_seg` interior samples per bounce segment.
fn trace_samples<T>(
    domain: &crate::domain::Domain,
    p0: Vec2,
    v0: Vec2,
    max_steps: usize,
    per_seg: usize,
    mut emit: impl FnMut(Vec2, Vec2) -> T,
) -> Vec<T> {
    let mut pts = Vec::new();
    let mut p = p0;
    let mut v = v0;
    for _ in 0..max_steps {
        let speed = v.length();
        if speed < 1e-12 {
            break;
        }
        let dir = v / speed;
        let (_t, idx, hit) = match domain.intersect(p, dir) {
            Some(r) => r,
            None => break,
        };
        for k in 0..per_seg {
            let f = k as f32 / per_seg as f32;
            pts.push(emit(p + (hit - p) * f, v));
        }
        v = domain.reflect(hit, v, idx);
        p = hit + 1e-4 * v.normalize();
    }
    pts
}

/// Map a phase sample `(p, v)` onto its Liouville torus via `to_torus`,
/// mapping the separatrix sentinel (`u32::MAX`) to torus index `0`.
fn map_to_torus_point(
    p: Vec2,
    v: Vec2,
    cf: &crate::torus::ConfocalParams,
    bounds: (f32, Option<f32>),
    cache: &mut crate::torus::TorusCache,
) -> PhasePoint {
    let sample = crate::torus::PhaseSample::new(p.x, p.y, v.x, v.y);
    let mut params = crate::torus::TorusParams {
        confocal: cf,
        lam_wall: bounds.0,
        beta: bounds.1,
        sep_eps: 1e-9,
        cache,
    };
    let (th1, th2, tidx) = crate::torus::to_torus(&sample, &mut params);
    PhasePoint {
        x: p.x,
        y: p.y,
        theta: v.y.atan2(v.x) / std::f32::consts::PI,
        theta1: th1,
        theta2: th2,
        torus_index: if tidx == u32::MAX { 0 } else { tidx },
    }
}

/// Sample a single trajectory densely, recording interior points along each
/// segment (not just bounce points), together with the precomputed torus
/// angles `(θ₁, θ₂, index)`.
pub fn sample_trajectory_phase_dense(
    domain: &crate::domain::Domain,
    p0: Vec2,
    v0: Vec2,
    max_steps: usize,
    per_seg: usize,
    bounds: (f32, Option<f32>),
) -> Vec<PhasePoint> {
    let mut cache = crate::torus::TorusCache::default();
    let cf = crate::torus::ConfocalParams::standard();
    trace_samples(domain, p0, v0, max_steps, per_seg, |q, v| {
        map_to_torus_point(q, v, &cf, bounds, &mut cache)
    })
}

/// Sample a trajectory for a domain with **no confocal structure** (a plain
/// polygon like the square or L-shape polyline), embedding with position and
/// velocity angles so the donut embedding stays bounded.
pub fn sample_trajectory_phase_raw(
    domain: &crate::domain::Domain,
    p0: Vec2,
    v0: Vec2,
    max_steps: usize,
    per_seg: usize,
) -> Vec<PhasePoint> {
    trace_samples(domain, p0, v0, max_steps, per_seg, |q, v| PhasePoint {
        x: q.x,
        y: q.y,
        theta: v.y.atan2(v.x) / std::f32::consts::PI,
        theta1: q.y.atan2(q.x),
        theta2: v.y.atan2(v.x),
        torus_index: 0,
    })
}

/// Sample the full 4D phase space (x, y, vx, vy) along a trajectory,
/// including interior points between bounces.
pub fn sample_trajectory_phase_full(
    domain: &crate::domain::Domain,
    p0: Vec2,
    v0: Vec2,
    max_steps: usize,
    per_seg: usize,
) -> Vec<[f32; 4]> {
    trace_samples(domain, p0, v0, max_steps, per_seg, |q, v| {
        [q.x, q.y, v.x, v.y]
    })
}

/// A length scale for how much of the billiard the trajectory is allowed to
/// reach at the current second integral `lam`.
pub fn accessible_region_scale(
    domain: &crate::domain::Domain,
    lam: f32,
    domain_extent: f32,
) -> f32 {
    let cf = crate::torus::ConfocalParams::standard();
    const NUDGE: f32 = 2e-3;
    let lam = if (lam - cf.b).abs() < NUDGE {
        cf.b - NUDGE
    } else if (lam - cf.a).abs() < NUDGE {
        cf.a - NUDGE
    } else {
        lam
    };

    let quad = crate::quadratic::confocal(cf, lam);
    let pts = quad.sample_boundary(400);
    let mut sum = 0.0f32;
    let mut n = 0u32;
    for p in pts {
        if domain.contains(p) {
            sum += p.length();
            n += 1;
        }
    }
    if n == 0 {
        return domain_extent;
    }
    let mean_r = sum / n as f32;
    (mean_r / domain_extent).clamp(0.2, 1.0) * domain_extent
}

// ----------------------------------------------------------------
// 3D drawing helpers
// ----------------------------------------------------------------

/// Standard torus surface (see §12 of the spec):
/// `((R + r cos θ₁) cos θ₂, (R + r cos θ₁) sin θ₂, r sin θ₁)`.
///
/// θ₂ is the azimuth about the z-axis (major / toroidal); θ₁ parametrizes the
/// tube cross-section (minor / poloidal).
fn embed_surface(theta1: f32, theta2: f32, r_major: f32, r_minor: f32) -> Vec3 {
    let (sin1, cos1) = theta1.sin_cos();
    let (sin2, cos2) = theta2.sin_cos();
    vec3(
        (r_major + r_minor * cos1) * cos2,
        (r_major + r_minor * cos1) * sin2,
        r_minor * sin1,
    )
}

/// Normal of the standard torus surface at `(θ₁, θ₂)` for shading.
fn surface_normal(theta1: f32, theta2: f32) -> Vec3 {
    let (sin1, cos1) = theta1.sin_cos();
    let (sin2, cos2) = theta2.sin_cos();
    vec3(cos1 * cos2, cos1 * sin2, sin1)
}

/// Embed a phase-space point onto a Liouville torus (using its precomputed
/// angles) and return both the 3D position and the outward surface normal.
///
/// `torus_index` was baked into the point at sampling time; each disconnected
/// region gets its own torus, offset in space by `scale.gap` so multiple tori
/// are distinct.  The scale carries the (possibly level-morphed, see
/// [`crate::torus_render::DomainScale::morph_to_level`]) radii and lobe gap,
/// so every drawer — tori, highlights, boundary preimage, degenerate curves —
/// embeds through the identical geometry.
pub fn torus_embed(
    pt: &PhasePoint,
    scale: &crate::torus_render::DomainScale,
    torus_index: u32,
) -> (Vec3, Vec3) {
    let pos = embed_surface(pt.theta1, pt.theta2, scale.r_major, scale.r_minor);
    let normal = surface_normal(pt.theta1, pt.theta2);
    // Offset each torus in space so multiple lobes are visually distinct.
    let offset = torus_index as f32 * scale.gap;
    (pos + vec3(offset, 0.0, 0.0), normal)
}

/// Assign each phase point to a torus ID, one per disconnected region.
///
/// The number of tori and the observable that splits them are given by the
/// [`TorusRegime`], so this always agrees with the app-side per-torus picker
/// (`one_per_torus`) and with the `torus_index` baked into sampled points.
pub fn torus_ids(points: &[[f32; 4]], regime: crate::confocal::TorusRegime) -> Vec<u32> {
    points
        .iter()
        .map(|q| regime.index_of(q[0], q[1], q[2], q[3]))
        .collect()
}

/// Near-to-far depth factor `∈ [0, 1]` from projected `z` (1 = near, 0 = far).
#[inline]
fn depth_factor(z: f32) -> f32 {
    let depth = (-z).clamp(0.5, 5.0);
    1.0 - (depth - 0.5) / 4.5
}

/// Embed and project a slice of phase points onto the torus using a precomputed
/// camera basis.
fn project_torus_pts(
    pts: &[PhasePoint],
    scale: &crate::torus_render::DomainScale,
    basis: &CameraBasis,
    win_w: f32,
    win_h: f32,
) -> Vec<Vec3> {
    pts.iter()
        .map(|pt| {
            let (p, _n) = torus_embed(pt, scale, pt.torus_index);
            basis.project(p, win_w, win_h)
        })
        .collect()
}

/// Draw short, bold red trajectories on the torus so one can see where each
/// torus's orbit actually lives on the 3D torus surface.
pub fn draw_torus_highlights_scaled(
    trajectories: &[Vec<PhasePoint>],
    cam: &OrbitCamera3,
    win_w: f32,
    win_h: f32,
    scale: &crate::torus_render::DomainScale,
) {
    let basis = cam.basis();
    // One representative per distinct torus index (trajectories never cross
    // between tori — each `torus_index` is a disconnected accessible region).
    let mut seen: Vec<u32> = Vec::new();
    for traj in trajectories {
        if traj.is_empty() {
            continue;
        }
        let idx = traj[0].torus_index;
        if seen.contains(&idx) {
            continue;
        }
        seen.push(idx);

        let projected = project_torus_pts(traj, scale, &basis, win_w, win_h);

        // Bold red polyline through the consecutive samples.
        for win in projected.windows(2) {
            let a = win[0];
            let b = win[1];
            if a.z < -0.1 || b.z < -0.1 {
                continue;
            }
            draw_line(a.x, a.y, b.x, b.y, 4.0, RED);
        }

        // Bright marker dots so the short segment is easy to spot.
        for s in &projected {
            if s.z < -0.1 {
                continue;
            }
            draw_circle(s.x, s.y, 4.0, RED);
        }
    }
}

/// Draw the torus preimage π⁻¹ of the billiard boundary: every phase-space
/// point whose velocity is tangent to the caustic `Q_Λ = 0` and whose position
/// lies on the billiard boundary (the walls) or on the caustic itself (the
/// turning-point curves).
///
/// These are the curves on the torus that the *domain's* bounding curves map
/// to under the projection π, shown in a distinct color from the interior
/// point cloud so the size/shape of the billiard boundary is visible on the
/// abstract torus as it grows/shrinks with the domain.
pub fn boundary_preimage_points(
    domain: &crate::domain::Domain,
    lam: f32,
    bounds: (f32, Option<f32>),
) -> Vec<(PhasePoint, bool)> {
    let cf = crate::torus::ConfocalParams::standard();
    let mut cache = crate::torus::TorusCache::default();
    let mut out = Vec::new();

    // Map one point of the level onto the torus.  Taking a `LevelPoint` (not a
    // raw velocity) guarantees the sample is on the level `lam` being drawn.
    let mut map_velocity = |lp: &LevelPoint, is_caustic: bool| {
        let pt = map_to_torus_point(lp.pos(), lp.vel(), &cf, bounds, &mut cache);
        out.push((pt, is_caustic));
    };

    // Elliptic border: on the elliptic side (λc < b) the outer ellipse is a
    // *wall* of the λ₁-libration (its turning point is the caustic λ₁ = λc).
    // At a wall point the level-λc velocities are the caustic tangents through
    // that point — four of them, in reflection pairs that the bounce
    // identifies — and they all map to θ₁ = 0: the wall's preimage is one
    // circle on each of the two tori (upper arc → torus 0, lower → torus 1).
    //
    // (Using the velocity tangent to the *wall* instead gives a phase point
    // whose caustic is the wall itself, λc = λ_ell — not on this level at all;
    // `to_torus` then builds a zero-width libration and returns NaN.  Lean:
    // `tangent_iff`, `reflect_chart`, `turning_at_caustic`.)
    let ell_wall = crate::confocal::ConfocalStructure::of_domain(domain)
        .map(|s| s.lambda_ell)
        .unwrap_or(0.0);
    if lam < cf.b - 1e-4 {
        // Sample the outer-ellipse arcs directly (denser and exact).
        let mut samples = Vec::new();
        for seg in &domain.segments {
            if let crate::domain::Segment::Quad { curve, a, b } = seg {
                if (curve.lambda - ell_wall).abs() < 1e-4 {
                    samples.extend(crate::domain::sample_wall_arc(curve, *a, *b, 40));
                }
            }
        }
        for p in samples {
            for lp in fibre(p, lam, &cf).points() {
                map_velocity(lp, false);
            }
        }
    }

    // Caustic arcs Q_Λ = 0 inside the domain (the turning-point curves).  At
    // a caustic point the velocity is exactly tangent to the caustic, given
    // analytically by rotating the gradient (the two ± signs are the two
    // phase-space sheets meeting at the turning point).
    if !((lam - cf.b).abs() < 0.03 || (lam - cf.a).abs() < 0.03) {
        let quad = crate::quadratic::confocal(cf, lam);
        for p in quad.sample_boundary(60) {
            if domain.contains(p) {
                let lp = LevelPoint::caustic_tangent(p, lam, &cf, vec2(0.0, 1.0));
                map_velocity(&lp, true);
                map_velocity(&lp.reversed(), true);
            }
        }
    }

    out
}

/// Draw the boundary preimage points in distinct colours (cyan for the domain
/// wall, orange for the caustic), on top of the dimmed interior cloud.
pub fn draw_boundary_preimage(
    preimages: &[(PhasePoint, bool)],
    scale: &crate::torus_render::DomainScale,
    cam: &OrbitCamera3,
    win_w: f32,
    win_h: f32,
) {
    if preimages.is_empty() {
        return;
    }
    let basis = cam.basis();
    // Sort by camera depth so nearer boundary points draw on top.
    let mut pts: Vec<(Vec3, u32, bool)> = preimages
        .iter()
        .map(|(pt, is_ca)| {
            let (p, _n) = torus_embed(pt, scale, pt.torus_index);
            let s = basis.project(p, win_w, win_h);
            (s, pt.torus_index, *is_ca)
        })
        .collect();
    pts.sort_by(|a, b| a.0.z.total_cmp(&b.0.z));

    for (s, tidx, is_ca) in &pts {
        if s.z < -0.1 {
            continue;
        }
        // Keep boundary dots bright and opaque so they stand out against the
        // dimmed interior cloud.
        let alpha = (0.65 + 0.35 * depth_factor(s.z)).clamp(0.4, 1.0);
        // Separate the two torus lobes by alternating brightness.
        let dim = if *tidx % 2 == 0 { 1.0 } else { 0.6 };
        let (r, g, b) = if *is_ca {
            (255, 130, 20)
        } else {
            (70, 210, 255)
        };
        draw_circle(
            s.x,
            s.y,
            3.0,
            color_u8!(
                (r as f32 * dim) as u8,
                (g as f32 * dim) as u8,
                (b as f32 * dim) as u8,
                (alpha * 255.0) as u8
            ),
        );
    }
}

/// Draw phase-space trajectory lines on the torus with an explicit scale.
pub fn draw_phase_trajectories_scaled(
    trajectories: &[Vec<PhasePoint>],
    cam: &OrbitCamera3,
    win_w: f32,
    win_h: f32,
    scale: &crate::torus_render::DomainScale,
) {
    let basis = cam.basis();
    for traj in trajectories {
        if traj.len() < 2 {
            continue;
        }

        let projected = project_torus_pts(traj, scale, &basis, win_w, win_h);

        // Draw segments with depth-sorted hues
        let n = projected.len();
        for (i, chunk) in projected.windows(2).enumerate() {
            let a = chunk[0];
            let b = chunk[1];
            if a.z < -0.1 || b.z < -0.1 {
                continue;
            }
            let t = i as f32 / n as f32;
            let hue = 30.0 + t * 200.0;
            let mut c = crate::render::hsl_to_rgb(hue, 0.85, 0.55);
            c.a = (0.4 + 0.6 * depth_factor(a.z.min(b.z))).min(1.0);
            draw_line(a.x, a.y, b.x, b.y, 1.6, c);
        }
    }
}

/// Draw the closed 1D curves of a degenerate caustic level
/// (`Manifold::Curve1D`): one circle per collapsed torus, each an ordered loop
/// of torus-angle points.
pub fn draw_curve1d(
    circles: &[Vec<PhasePoint>],
    scale: &crate::torus_render::DomainScale,
    cam: &OrbitCamera3,
    win_w: f32,
    win_h: f32,
) {
    const POINT_BUDGET: usize = 18_000;
    let basis = cam.basis();

    for circle in circles {
        if circle.len() < 2 {
            continue;
        }
        let step = decimation_step(circle.len(), POINT_BUDGET);
        let projected = project_torus_pts(circle, scale, &basis, win_w, win_h);

        // Closed polyline (last segment wraps back to the first point).
        let n = projected.len();
        for i in 0..n {
            let a = projected[i];
            let b = projected[(i + 1) % n];
            if a.z < -0.1 || b.z < -0.1 {
                continue;
            }
            let t = i as f32 / n as f32;
            let hue = 30.0 + t * 200.0;
            let mut c = crate::render::hsl_to_rgb(hue, 0.85, 0.55);
            c.a = (0.4 + 0.6 * depth_factor(a.z.min(b.z))).min(1.0);
            draw_line(a.x, a.y, b.x, b.y, 2.0, c);
        }

        // Bright marker dots so the orbit is easy to spot.
        for (i, s) in projected.iter().enumerate() {
            if i % step != 0 || s.z < -0.1 {
                continue;
            }
            let df = depth_factor(s.z);
            let alpha = (0.5 + 0.3 * df).clamp(0.2, 0.9);
            let radius = 1.6 + 0.5 * df;
            let (r, g, b) = (210, 120, 240); // violet: critical/singular
            draw_circle(s.x, s.y, radius, color_u8!(r, g, b, (alpha * 255.0) as u8));
        }
    }
}

/// Draw a dense set of phase-space points as Lambert-shaded dots on the torus
/// surface, using the precomputed `(θ₁, θ₂)` angles via [`torus_embed`].
pub fn draw_phase_points_scaled(
    trajectories: &[Vec<PhasePoint>],
    cam: &OrbitCamera3,
    win_w: f32,
    win_h: f32,
    scale: &crate::torus_render::DomainScale,
) {
    const POINT_BUDGET: usize = 18_000;
    let total: usize = trajectories.iter().map(|t| t.len()).sum();
    let step = decimation_step(total, POINT_BUDGET);
    let basis = cam.basis();
    let light = vec3(0.4, 0.6, 0.7).normalize();

    for traj in trajectories {
        for (pt_idx, pt) in traj.iter().enumerate() {
            if pt_idx % step != 0 {
                continue;
            }
            let (p, normal) = torus_embed(pt, scale, pt.torus_index);
            let s = basis.project(p, win_w, win_h);
            if s.z < -0.1 {
                continue;
            }

            let lambert = (normal.dot(light)).max(0.0);
            let shade = 0.16 + 0.38 * lambert;

            let df = depth_factor(s.z);
            let alpha = (0.22 + 0.35 * df).clamp(0.05, 0.6);
            let radius = 1.4 + 0.6 * df;

            let r = (255.0 * shade) as u8;
            let g = (170.0 * shade) as u8;
            let b = (90.0 * shade) as u8;
            draw_circle(s.x, s.y, radius, color_u8!(r, g, b, (alpha * 255.0) as u8));
        }
    }
}

/// Draw the 3D axes and a bounding box to give spatial context.
pub fn draw_axes(cam: &OrbitCamera3, win_w: f32, win_h: f32, domain_extent: f32) {
    let basis = cam.basis();
    let scale = 1.0 / domain_extent.max(0.5);
    let axis_len = 1.3;

    // X axis (red)
    let x0 = basis.project(vec3(0.0, 0.0, 0.0), win_w, win_h);
    let x1 = basis.project(vec3(axis_len, 0.0, 0.0), win_w, win_h);
    if x0.z > -0.1 && x1.z > -0.1 {
        draw_line(x0.x, x0.y, x1.x, x1.y, 2.0, RED);
    }

    // Y axis (green)
    let y1 = basis.project(vec3(0.0, axis_len, 0.0), win_w, win_h);
    if x0.z > -0.1 && y1.z > -0.1 {
        draw_line(x0.x, x0.y, y1.x, y1.y, 2.0, GREEN);
    }

    // Z axis (blue) — velocity direction
    let z1 = basis.project(vec3(0.0, 0.0, axis_len), win_w, win_h);
    if x0.z > -0.1 && z1.z > -0.1 {
        draw_line(x0.x, x0.y, z1.x, z1.y, 2.0, BLUE);
    }

    // Axis labels
    draw_text("x", x1.x + 4.0, x1.y + 4.0, 14.0, RED);
    draw_text("y", y1.x + 4.0, y1.y + 4.0, 14.0, GREEN);
    draw_text("θ/π", z1.x + 4.0, z1.y + 4.0, 14.0, BLUE);

    // Draw a faint grid at θ = 0 (the billiard floor)
    let grid_n = 8;
    let grid_size = domain_extent * scale;
    for i in 0..=grid_n {
        let t = -grid_size + 2.0 * grid_size * i as f32 / grid_n as f32;
        let a = basis.project(vec3(t, -grid_size, 0.0), win_w, win_h);
        let b = basis.project(vec3(t, grid_size, 0.0), win_w, win_h);
        if a.z > -0.1 && b.z > -0.1 {
            draw_line(a.x, a.y, b.x, b.y, 0.5, color_u8!(80, 80, 120, 60));
        }
        let a = basis.project(vec3(-grid_size, t, 0.0), win_w, win_h);
        let b = basis.project(vec3(grid_size, t, 0.0), win_w, win_h);
        if a.z > -0.1 && b.z > -0.1 {
            draw_line(a.x, a.y, b.x, b.y, 0.5, color_u8!(80, 80, 120, 60));
        }
    }
}
