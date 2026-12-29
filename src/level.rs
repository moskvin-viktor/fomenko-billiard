//! Points of a level set `{(p, v) : |v| = 1, Λ(p, v) = Λ}`, built only by
//! solving for them.
//!
//! A [`LevelPoint`] can only be obtained from [`fibre`] (every unit velocity
//! at a position on the level) or [`LevelPoint::caustic_tangent`] (the one
//! tangent line on the caustic). Code that needs a velocity *on a given level*
//! — the boundary preimage, wall start points, the flat boundary sampler —
//! takes a `LevelPoint`, so it cannot be handed an arbitrary vector (such as a
//! velocity tangent to a wall, whose level is the wall itself: the bug that
//! once made `boundary_preimage_points` return NaN).
//!
//! The fibre is solved exactly. At `(x, y)` the level is the zero set of the
//! quadratic form (Lean: `Chart.level_quadratic`)
//!
//! ```text
//! F − Λ|v|² = (b − Λ − y²)·u² + 2xy·u·v + (a − Λ − x²)·v²
//! ```
//!
//! whose discriminant is the caustic quadric `Q_Λ(x, y)`
//! (`Chart.level_discriminant`). So the fibre has four points outside the
//! caustic, two on it (one tangent line, both orientations:
//! `Sheets.sheets_merge_at_caustic`), and none inside
//! (`Chart.fibre_empty_inside`). Off the axes the four points are the four
//! sheets, one per sign pair `(sign G₁, sign G₂)` (`Sheets.sheet_complete`,
//! `sheet_injective`), see [`LevelPoint::sheet`].

use crate::torus::{ConfocalParams, PhaseSample};
use macroquad::prelude::*;

/// Relative tolerance for "on the caustic" (`Q_Λ ≈ 0`) — a few f32 ulps of the
/// terms of `Q_Λ`.
const CAUSTIC_EPS: f32 = 1e-6;

/// The sign of `Gᵢ = ∇Q_λᵢ · v / 2`, i.e. of the chart velocity direction
/// (`λ̇ᵢ = 2Gᵢ / (λᵢ − λⱼ)`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Sign {
    Minus,
    Plus,
}

/// Which of the four sheets over a chart point a velocity lies on.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Sheet {
    pub g1: Sign,
    pub g2: Sign,
}

/// A unit velocity at a position, on the level `Λ` — by construction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LevelPoint {
    pos: Vec2,
    vel: Vec2,
    lambda: f32,
}

impl LevelPoint {
    fn new(pos: Vec2, dir: Vec2, lambda: f32, cf: &ConfocalParams) -> Self {
        let vel = dir.normalize();
        debug_assert!(
            (crate::torus::caustic(&PhaseSample::new(pos.x, pos.y, vel.x, vel.y), cf) - lambda)
                .abs()
                <= 1e-3 * (1.0 + pos.length_squared()),
            "LevelPoint off its level: pos={pos:?} vel={vel:?} Λ={lambda}"
        );
        Self { pos, vel, lambda }
    }

    /// The point of the caustic `Q_Λ = 0` at `pos`, moving along its tangent
    /// (`hint` picks the orientation). The tangent to the caustic carries
    /// exactly the level `Λ` (Lean: `Integral.tangent_iff`).
    pub fn caustic_tangent(pos: Vec2, lambda: f32, cf: &ConfocalParams, hint: Vec2) -> Self {
        let v = crate::quadratic::ConfocalQuadric::velocity_from_caustic(*cf, pos, lambda, hint);
        Self::new(pos, v, lambda, cf)
    }

    /// The same point moving the other way — still on the level (`F` is even
    /// in `v`).
    pub fn reversed(&self) -> Self {
        Self {
            vel: -self.vel,
            ..*self
        }
    }

    pub fn pos(&self) -> Vec2 {
        self.pos
    }
    pub fn vel(&self) -> Vec2 {
        self.vel
    }
    pub fn lambda(&self) -> f32 {
        self.lambda
    }
    pub fn sample(&self) -> PhaseSample {
        PhaseSample::new(self.pos.x, self.pos.y, self.vel.x, self.vel.y)
    }

    /// The sheet `(sign G₁, sign G₂)`, or `None` where one `Gᵢ` vanishes (on
    /// the caustic, where two sheets merge, or on an axis fold).
    pub fn sheet(&self, cf: &ConfocalParams) -> Option<Sheet> {
        let (l1, l2) = crate::torus::confocal(self.pos.x, self.pos.y, cf);
        let g =
            |l: f32| self.pos.x * (cf.b - l) * self.vel.x + self.pos.y * (cf.a - l) * self.vel.y;
        let sign = |v: f32| {
            if v > 1e-6 {
                Some(Sign::Plus)
            } else if v < -1e-6 {
                Some(Sign::Minus)
            } else {
                None
            }
        };
        Some(Sheet {
            g1: sign(g(l1))?,
            g2: sign(g(l2))?,
        })
    }
}

/// All unit velocities at one position on one level.
#[derive(Clone, Debug, PartialEq)]
pub enum Fibre {
    /// Outside the caustic: two lines, both orientations — the four sheets.
    Four([LevelPoint; 4]),
    /// On the caustic: its tangent line, both orientations.
    Two([LevelPoint; 2]),
    /// Inside the caustic: no velocity has this `Λ`.
    Empty,
    /// A focus on the separatrix `Λ = b`: *every* direction is on the level
    /// (every line through a focus is a separatrix line).
    Focus,
}

impl Fibre {
    pub fn points(&self) -> &[LevelPoint] {
        match self {
            Fibre::Four(p) => p,
            Fibre::Two(p) => p,
            Fibre::Empty | Fibre::Focus => &[],
        }
    }
}

/// Solve for the fibre of the level `Λ` over `pos`.
pub fn fibre(pos: Vec2, lambda: f32, cf: &ConfocalParams) -> Fibre {
    let (a, b) = (cf.a, cf.b);
    let (x, y) = (pos.x, pos.y);
    // A u² + 2B uv + C v² = 0, discriminant B² − AC = Q_Λ(x, y).
    let ca = b - lambda - y * y;
    let cc = a - lambda - x * x;
    let cb = x * y;
    let q = crate::geom::q(a, b, lambda, (x, y));
    let scale = ((b - lambda) * x * x).abs()
        + ((a - lambda) * y * y).abs()
        + ((a - lambda) * (b - lambda)).abs();
    let tol = CAUSTIC_EPS * scale.max(1e-12);
    if q < -tol {
        return Fibre::Empty;
    }
    if ca.abs().max(cc.abs()).max(cb.abs()) <= tol {
        return Fibre::Focus;
    }
    let sd = q.max(0.0).sqrt();
    // Two line directions, by the cancellation-free quadratic formula.
    let dirs: [Vec2; 2] = if ca.abs().max(cc.abs()) <= tol {
        // 2B·uv = 0: the two axes.
        [vec2(1.0, 0.0), vec2(0.0, 1.0)]
    } else if ca.abs() >= cc.abs() {
        // u/w = t, A t² + 2B t + C = 0.
        let qq = -(cb + cb.signum() * sd);
        if qq == 0.0 {
            [vec2(0.0, 1.0), vec2(0.0, 1.0)]
        } else {
            [vec2(qq / ca, 1.0), vec2(cc / qq, 1.0)]
        }
    } else {
        // w/u = s, C s² + 2B s + A = 0.
        let qq = -(cb + cb.signum() * sd);
        if qq == 0.0 {
            [vec2(1.0, 0.0), vec2(1.0, 0.0)]
        } else {
            [vec2(1.0, qq / cc), vec2(1.0, ca / qq)]
        }
    };
    let lp = |d: Vec2| LevelPoint::new(pos, d, lambda, cf);
    if q <= tol {
        let d = dirs[0];
        Fibre::Two([lp(d), lp(-d)])
    } else {
        Fibre::Four([lp(dirs[0]), lp(-dirs[0]), lp(dirs[1]), lp(-dirs[1])])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_follow_the_caustic() {
        let cf = ConfocalParams::standard();
        // Elliptic Λ = 0.5: origin is inside the caustic ellipse.
        assert_eq!(fibre(vec2(0.0, 0.0), 0.5, &cf), Fibre::Empty);
        // Near the outer ellipse, outside the caustic: four.
        assert!(matches!(fibre(vec2(0.2, 0.93), 0.5, &cf), Fibre::Four(_)));
        // On the caustic: two.
        let on = vec2((cf.a - 0.5).sqrt(), 0.0);
        assert!(matches!(fibre(on, 0.5, &cf), Fibre::Two(_)));
        // A focus on the separatrix: every direction.
        assert_eq!(
            fibre(vec2((cf.a - cf.b).sqrt(), 0.0), cf.b, &cf),
            Fibre::Focus
        );
    }

    #[test]
    fn four_points_are_four_sheets() {
        let cf = ConfocalParams::standard();
        let Fibre::Four(pts) = fibre(vec2(0.6, 0.7), 2.2, &cf) else {
            panic!("four")
        };
        let mut sheets: Vec<_> = pts.iter().map(|p| p.sheet(&cf).unwrap()).collect();
        sheets.sort();
        sheets.dedup();
        assert_eq!(sheets.len(), 4);
    }
}
