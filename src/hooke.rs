//! Billiards in a Hooke potential `V = ½k(x² + y²)`.
//!
//! Lean: `lean/BilliardSpec/Hooke.lean` (flow, integrals, wall hits) and
//! `HookeGenus.lean` (invariant surfaces on L-shapes). Between bounces the
//! ball obeys `ẍ = −kx`; a flight is
//!
//! ```text
//! x(t) = x·C(t) + u·S(t),   u(t) = −k·x·S(t) + u·C(t)
//! ```
//!
//! with the propagator `(C, S)` of [`Flight`] (`Propagator` in Lean). On a
//! confocal table `2h = |v|² + kr²` and `K = F + k(bx² + ay²)` are conserved
//! (`hooke_integrals_conserved`); on an axis-aligned polygon the two Cartesian
//! oscillator energies are.
//!
//! Wall hits are solved in closed form (`Q_along_hooke`): along a flight,
//! `Q_μ = (A − E)C² + 2B·CS + (D − kE)S²`. The whole trace runs in `f64`; only
//! the arcs handed to the renderer are `f32`.

use crate::domain::{Domain, Segment};
use crate::generated::spec;
use macroquad::prelude::*;
use std::f64::consts::{PI, TAU};

/// Below this `|k|` a flight is treated as straight (`k = 0`).
const K_EPS: f64 = 1e-9;

/// Roots closer than this to the start of a flight are the wall the ball is
/// leaving (the hit point is kept exactly on it, no nudge).
const T_MIN: f64 = 1e-9;

/// Kind of flight, by the sign of `k` (Lean `harmonic`, `hyperbolic`, `free`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Flight {
    /// `k = 0`: `C = 1, S = t`.
    Line,
    /// `k = ω² > 0`: `C = cos ωt, S = sin ωt / ω`.
    Harmonic { omega: f64 },
    /// `k = −ω² < 0`: `C = cosh ωt, S = sinh ωt / ω`.
    Hyperbolic { omega: f64 },
}

impl Flight {
    pub fn new(k: f64) -> Self {
        if k > K_EPS {
            Flight::Harmonic { omega: k.sqrt() }
        } else if k < -K_EPS {
            Flight::Hyperbolic { omega: (-k).sqrt() }
        } else {
            Flight::Line
        }
    }

    /// The spring constant `k`.
    pub fn k(&self) -> f64 {
        match *self {
            Flight::Line => 0.0,
            Flight::Harmonic { omega } => omega * omega,
            Flight::Hyperbolic { omega } => -omega * omega,
        }
    }

    /// `(C(t), S(t))`: `C' = −kS`, `S' = C`, `C(0) = 1`, `S(0) = 0`.
    pub fn propagator(&self, t: f64) -> (f64, f64) {
        match *self {
            Flight::Line => (1.0, t),
            Flight::Harmonic { omega } => ((omega * t).cos(), (omega * t).sin() / omega),
            Flight::Hyperbolic { omega } => ((omega * t).cosh(), (omega * t).sinh() / omega),
        }
    }

    /// State after flying for time `t` (`flowPos`, `flowVel`).
    pub fn advance(&self, p: (f64, f64), v: (f64, f64), t: f64) -> ((f64, f64), (f64, f64)) {
        let (c, s) = self.propagator(t);
        let k = self.k();
        (
            (
                spec::flow_pos(c, s, p.0, v.0),
                spec::flow_pos(c, s, p.1, v.1),
            ),
            (
                spec::flow_vel(k, c, s, p.0, v.0),
                spec::flow_vel(k, c, s, p.1, v.1),
            ),
        )
    }

    /// One full period of a bounded flight (`2π/ω`), `None` if unbounded.
    pub fn period(&self) -> Option<f64> {
        match *self {
            Flight::Harmonic { omega } => Some(TAU / omega),
            _ => None,
        }
    }

    /// Times `t > T_MIN` with `qa·C² + 2qb·CS + qc·S² = 0`, ascending. For a
    /// harmonic flight only one period is searched: the orbit repeats.
    pub fn quadratic_form_roots(&self, qa: f64, qb: f64, qc: f64) -> Vec<f64> {
        let mut ts = match *self {
            // qa + 2qb·t + qc·t² = 0
            Flight::Line => quadratic_roots(qc, 2.0 * qb, qa),
            Flight::Harmonic { omega } => {
                // α + β cos 2θ + γ sin 2θ = 0, θ = ωt  (`Q_along_harmonic`)
                let qs = qc / (omega * omega);
                let (alpha, beta, gamma) = ((qa + qs) / 2.0, (qa - qs) / 2.0, qb / omega);
                harmonic_roots(alpha, beta, gamma, 2.0)
                    .into_iter()
                    .map(|th| th / omega)
                    .collect()
            }
            Flight::Hyperbolic { omega } => {
                // w = e^{2ωt}:  c2·w² + c1·w + c0 = 0  (4·w·Q)
                let (b1, q2) = (qb / omega, qc / (omega * omega));
                let (c2, c1, c0) = (qa + 2.0 * b1 + q2, 2.0 * (qa - q2), qa - 2.0 * b1 + q2);
                quadratic_roots(c2, c1, c0)
                    .into_iter()
                    .filter(|&w| w > 0.0)
                    .map(|w| w.ln() / (2.0 * omega))
                    .collect()
            }
        };
        ts.retain(|&t| t > T_MIN && t.is_finite());
        ts.sort_by(f64::total_cmp);
        ts
    }

    /// Times `t > T_MIN` with `m·C + n·S = c` (a straight wall), ascending.
    pub fn linear_roots(&self, m: f64, n: f64, c: f64) -> Vec<f64> {
        let mut ts = match *self {
            Flight::Line => {
                if n.abs() < 1e-300 {
                    vec![]
                } else {
                    vec![(c - m) / n]
                }
            }
            Flight::Harmonic { omega } => {
                // R cos(θ − ψ) = c
                let (p, q) = (m, n / omega);
                let r = p.hypot(q);
                if r < 1e-300 || c.abs() > r {
                    vec![]
                } else {
                    let psi = q.atan2(p);
                    let d = (c / r).clamp(-1.0, 1.0).acos();
                    candidates_in_period([psi + d, psi - d], TAU)
                        .into_iter()
                        .map(|th| th / omega)
                        .collect()
                }
            }
            Flight::Hyperbolic { omega } => {
                // (m + n/ω) z² − 2c z + (m − n/ω) = 0,  z = e^{ωt}
                let no = n / omega;
                quadratic_roots(m + no, -2.0 * c, m - no)
                    .into_iter()
                    .filter(|&z| z > 0.0)
                    .map(|z| z.ln() / omega)
                    .collect()
            }
        };
        ts.retain(|&t| t > T_MIN && t.is_finite());
        ts.sort_by(f64::total_cmp);
        ts
    }
}

/// Real roots of `a x² + b x + c` (stable form; linear when `a ≈ 0`).
pub(crate) fn quadratic_roots(a: f64, b: f64, c: f64) -> Vec<f64> {
    let scale = a.abs().max(b.abs()).max(c.abs());
    if scale == 0.0 {
        return vec![];
    }
    if a.abs() <= 1e-14 * scale {
        return if b.abs() <= 1e-14 * scale {
            vec![]
        } else {
            vec![-c / b]
        };
    }
    let disc = b * b - 4.0 * a * c;
    if disc < 0.0 {
        return vec![];
    }
    let q = -0.5 * (b + b.signum() * disc.sqrt());
    if q == 0.0 {
        return vec![0.0];
    }
    vec![q / a, c / q]
}

/// Roots `θ ∈ (0, turns·π]` of `α + β cos 2θ + γ sin 2θ = 0`. A full orbit
/// needs `turns = 2`: `Q` has period `π` in `θ`, but `θ` and `θ + π` are
/// different points (`x(θ + π) = −x(θ)`), and only one may be on the arc.
fn harmonic_roots(alpha: f64, beta: f64, gamma: f64, turns: f64) -> Vec<f64> {
    let rho = beta.hypot(gamma);
    if rho < 1e-300 || alpha.abs() > rho {
        return vec![];
    }
    let phi = gamma.atan2(beta);
    let d = (-alpha / rho).clamp(-1.0, 1.0).acos();
    // 2θ = φ ± d + 2πn  ⇒  θ = (φ ± d)/2 + πn
    let mut out = Vec::new();
    for base in [(phi + d) / 2.0, (phi - d) / 2.0] {
        for n in -2..=(2.0 * turns) as i32 + 1 {
            let th = base + PI * n as f64;
            if th > 0.0 && th <= PI * turns {
                out.push(th);
            }
        }
    }
    out
}

/// Every `θ ≡ base (mod 2π)` in `(0, period]`.
fn candidates_in_period(bases: [f64; 2], period: f64) -> Vec<f64> {
    let mut out = Vec::new();
    for base in bases {
        for n in -2..=2 {
            let th = base + period * n as f64;
            if th > 0.0 && th <= period {
                out.push(th);
            }
        }
    }
    out
}

/// A wall hit: time of flight, and position and velocity on arrival.
#[derive(Clone, Copy, Debug)]
pub struct Hit {
    pub t: f64,
    pub p: (f64, f64),
    pub v: (f64, f64),
}

/// First hit of a flight with one boundary segment: `(t, position, velocity)`.
pub fn segment_hit(seg: &Segment, flight: Flight, p: (f64, f64), v: (f64, f64)) -> Option<Hit> {
    let k = flight.k();
    match seg {
        Segment::Quad { curve, a, b } => {
            let (ca, cb, mu) = (
                curve.a_param as f64,
                curve.b_param as f64,
                curve.lambda as f64,
            );
            let e = (ca - mu) * (cb - mu);
            let qa = spec::hit_a(ca, cb, mu, p.0, p.1) - e;
            let qb = spec::hit_b(ca, cb, mu, p.0, p.1, v.0, v.1);
            let qc = spec::hit_d(ca, cb, mu, v.0, v.1) - k * e;
            flight
                .quadratic_form_roots(qa, qb, qc)
                .into_iter()
                .find_map(|t| {
                    let (hp, hv) = flight.advance(p, v, t);
                    let hit = vec2(hp.0 as f32, hp.1 as f32);
                    crate::domain::on_arc(hit, *a, *b, curve).then_some(Hit { t, p: hp, v: hv })
                })
        }
        Segment::Line { a, b } => {
            let (ax, ay, bx, by) = (a.x as f64, a.y as f64, b.x as f64, b.y as f64);
            let (dx, dy) = (bx - ax, by - ay);
            let (nx, ny) = (-dy, dx);
            let m = nx * p.0 + ny * p.1;
            let n = nx * v.0 + ny * v.1;
            let c = nx * ax + ny * ay;
            let len2 = dx * dx + dy * dy;
            flight.linear_roots(m, n, c).into_iter().find_map(|t| {
                let (hp, hv) = flight.advance(p, v, t);
                let s = ((hp.0 - ax) * dx + (hp.1 - ay) * dy) / len2;
                (-1e-9..=1.0 + 1e-9)
                    .contains(&s)
                    .then_some(Hit { t, p: hp, v: hv })
            })
        }
    }
}

/// One flight of a Hooke trace: start state, duration, propagator.
#[derive(Clone, Copy, Debug)]
pub struct Arc {
    pub p: (f64, f64),
    pub v: (f64, f64),
    pub t: f64,
    pub flight: Flight,
}

impl Arc {
    pub fn end(&self) -> ((f64, f64), (f64, f64)) {
        self.flight.advance(self.p, self.v, self.t)
    }

    /// `n + 1` points along the arc, for drawing.
    pub fn sample(&self, n: usize) -> Vec<Vec2> {
        (0..=n)
            .map(|i| {
                let (q, _) = self
                    .flight
                    .advance(self.p, self.v, self.t * i as f64 / n as f64);
                vec2(q.0 as f32, q.1 as f32)
            })
            .collect()
    }
}

/// Mirror `v` in the wall `seg` at `p`, in `f64` (`reflectX/Y` with `∇Q`).
fn reflect64(seg: &Segment, p: (f64, f64), v: (f64, f64)) -> (f64, f64) {
    let (nx, ny) = match seg {
        Segment::Quad { curve, .. } => {
            let (ca, cb, mu) = (
                curve.a_param as f64,
                curve.b_param as f64,
                curve.lambda as f64,
            );
            (spec::grad_x(cb, mu, p.0), spec::grad_y(ca, mu, p.1))
        }
        Segment::Line { a, b } => (-(b.y - a.y) as f64, (b.x - a.x) as f64),
    };
    (
        spec::reflect_x(nx, ny, v.0, v.1),
        spec::reflect_y(nx, ny, v.0, v.1),
    )
}

/// Trace a ball in the potential `½k(x² + y²)` for up to `max_steps` bounces
/// (Lean `hrun`). A harmonic orbit that never reaches a wall is returned as
/// one closed arc of a full period.
pub fn trace(domain: &Domain, p: Vec2, v: Vec2, k: f32, max_steps: usize) -> Vec<Arc> {
    let flight = Flight::new(k as f64);
    let mut p = (p.x as f64, p.y as f64);
    let mut v = (v.x as f64, v.y as f64);
    let mut arcs = Vec::with_capacity(max_steps);
    for _ in 0..max_steps {
        if v.0 == 0.0 && v.1 == 0.0 && p.0 == 0.0 && p.1 == 0.0 {
            break; // at rest at the centre
        }
        let mut best: Option<(usize, Hit)> = None;
        for (i, seg) in domain.segments.iter().enumerate() {
            if let Some(hit) = segment_hit(seg, flight, p, v) {
                if best.is_none_or(|(_, b)| hit.t < b.t) {
                    best = Some((i, hit));
                }
            }
        }
        let Some((idx, Hit { t, p: hp, v: hv })) = best else {
            if let Some(period) = flight.period() {
                arcs.push(Arc {
                    p,
                    v,
                    t: period,
                    flight,
                });
            }
            break;
        };
        arcs.push(Arc { p, v, t, flight });
        let v2 = if domain.at_right_angle_corner(vec2(hp.0 as f32, hp.1 as f32)) {
            (-hv.0, -hv.1)
        } else {
            reflect64(&domain.segments[idx], hp, hv)
        };
        p = hp;
        v = v2;
    }
    arcs
}

/// A Hooke trace as one polyline per flight (`per_arc` chords each), the
/// form the 2D renderer draws: bounce markers go at the polyline ends only.
pub fn trace_polylines(
    domain: &Domain,
    p: Vec2,
    v: Vec2,
    k: f32,
    max_steps: usize,
    per_arc: usize,
) -> Vec<Vec<Vec2>> {
    trace(domain, p, v, k, max_steps)
        .iter()
        .map(|arc| {
            // Long harmonic arcs (a closed orbit is a whole period) need more
            // chords: at least 64 per turn of the oscillator.
            let turns = match arc.flight {
                Flight::Harmonic { omega } => omega * arc.t / TAU,
                _ => 0.0,
            };
            arc.sample(per_arc.max((turns * 64.0).ceil() as usize))
        })
        .collect()
}
