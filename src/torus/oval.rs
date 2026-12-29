//! The interval a confocal coordinate sweeps on one level, with *typed* ends.
//!
//! On a level `Λ` each confocal coordinate `λᵢ` librates over an interval
//! whose two ends are each one of three different things
//! (`docs/math/liouville_tori.md` §4):
//!
//! | end | where | what the orbit does |
//! |---|---|---|
//! | [`End::Wall`] | a table wall `λᵢ = const` | reflects (sheet flip) |
//! | [`End::Turn`] | the caustic `λᵢ = Λ` | turns back (sheets merge) |
//! | [`End::Fold`] | `λ₁ = b` (x-axis) or `λ₂ = a` (y-axis) | passes straight through |
//!
//! Every interval the torus map integrates over is built here, by
//! [`Oval::lambda1`] / [`Oval::lambda2`], from the level and the table walls —
//! nowhere else. Two invariants hold by construction:
//!
//! * the upper end is a root of `P(λ) = (a−λ)(b−λ)(Λ−λ)` (a turn or a fold) —
//!   what [`Libration`](super::Libration)'s quadrature assumes;
//! * the interval is non-degenerate (positive width, ends not at a double root
//!   of `P`). A collapsed interval — the caustic lying on a wall, or the
//!   separatrix `Λ = b` — is `None`, and every caller must decide what that
//!   means instead of dividing by a zero half-period.
//!
//! The wall-vs-turn choice is the one `to_torus` once got wrong (it used the
//! caustic `Λ` as λ₂'s lower end even when the wall `β > Λ` stops λ₂ first).
//! Lean: `Chart.accessible_elliptic` / `accessible_hyperbolic`,
//! `Rotation.slope_of_equal_rates` (the factor `k`).

use super::confocal::ConfocalParams;

/// Tolerance below which two roots of `P` (or an end and a root) coincide.
const ROOT_EPS: f32 = 1e-6;

/// What bounds a libration at one end.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum End {
    /// A table wall at this `λ` — not a root of `P`.
    Wall(f32),
    /// The caustic `λ = Λ` — a root of `P`.
    Turn(f32),
    /// A fold of the chart (`b` for λ₁, `a` for λ₂) — a root of `P`.
    Fold(f32),
}

impl End {
    pub fn lambda(self) -> f32 {
        match self {
            End::Wall(l) | End::Turn(l) | End::Fold(l) => l,
        }
    }

    /// Whether `P` vanishes here (turns and folds), i.e. the phase integrand
    /// has an inverse-square-root singularity at this end.
    pub fn is_root(self) -> bool {
        !matches!(self, End::Wall(_))
    }
}

/// A non-degenerate libration interval of one confocal coordinate on one level.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Oval {
    lo: End,
    hi: End,
    /// Roots `[a, b, Λ]` of `P`.
    roots: [f32; 3],
}

impl Oval {
    /// Validate and build. `hi` must be a root and the interval must not
    /// collapse or sit on a double root of `P`.
    fn new(lo: End, hi: End, roots: [f32; 3]) -> Option<Self> {
        debug_assert!(
            hi.is_root(),
            "an oval's upper end is always a turn or a fold"
        );
        let (l, h) = (lo.lambda(), hi.lambda());
        if h - l <= ROOT_EPS {
            return None;
        }
        // Each root end must be a *simple* root of P (a double root — the
        // separatrix Λ = b, or Λ = a — makes the half-period diverge), and P
        // must keep a third root away from both ends.
        let near = |x: f32| roots.iter().filter(|&&r| (r - x).abs() <= ROOT_EPS).count();
        if near(h) != 1 || (lo.is_root() && near(l) != 1) {
            return None;
        }
        let third = roots
            .iter()
            .any(|&r| (r - l).abs() > ROOT_EPS && (r - h).abs() > ROOT_EPS);
        if !third {
            return None;
        }
        // A wall must not coincide with a root either (then it is really a
        // turn or a fold, and the integrand's singularity sits on it).
        if !lo.is_root() && roots.iter().any(|&r| (r - l).abs() <= ROOT_EPS) {
            return None;
        }
        Some(Self { lo, hi, roots })
    }

    /// λ₁'s interval on level `Λ`, inside the outer ellipse wall `lam_wall`.
    ///
    /// * elliptic (`Λ < b`): wall → caustic, `[λ_wall, Λ]` — a simple libration;
    /// * hyperbolic (`Λ > b`): wall → fold at `b` (the focal segment).
    ///
    /// `None` when the interval collapses (e.g. the caustic on the wall,
    /// `Λ = λ_wall`, or `Λ ≤ λ_wall`: no motion), or at the separatrix.
    pub fn lambda1(cf: &ConfocalParams, lc: f32, lam_wall: f32) -> Option<Self> {
        let hi = if lc < cf.b {
            End::Turn(lc)
        } else {
            End::Fold(cf.b)
        };
        Self::new(End::Wall(lam_wall), hi, [cf.a, cf.b, lc])
    }

    /// λ₂'s interval on level `Λ`, with hyperbola walls at `β` (`None`: full
    /// ellipse, no hyperbola walls).
    ///
    /// * elliptic (`Λ < b`) with walls: wall `β` → fold at `a`;
    /// * hyperbolic (`Λ > b`): the lower end is whichever comes first — the
    ///   wall `β` if `β > Λ` (the caustic is outside the table), else the
    ///   caustic `Λ` — then the fold at `a`.
    ///
    /// Returns `None` for the full-ellipse elliptic case, where λ₂ does not
    /// librate at all (it *circulates*; the torus map uses the angle `ν`), and
    /// for collapsed intervals.
    pub fn lambda2(cf: &ConfocalParams, lc: f32, beta: Option<f32>) -> Option<Self> {
        let lo = match beta {
            Some(beta) if lc < cf.b || beta > lc => End::Wall(beta),
            Some(_) => End::Turn(lc),
            None if lc > cf.b => End::Turn(lc),
            None => return None, // circulation
        };
        Self::new(lo, End::Fold(cf.a), [cf.a, cf.b, lc])
    }

    pub fn lo(&self) -> End {
        self.lo
    }
    pub fn hi(&self) -> End {
        self.hi
    }
    pub fn roots(&self) -> [f32; 3] {
        self.roots
    }

    /// Whether the libration passes through a fold, i.e. the coordinate is
    /// 2:1 and the angle runs over the *unfolded* interval of length `2W`.
    pub fn through_fold(&self) -> bool {
        matches!(self.lo, End::Fold(_)) || matches!(self.hi, End::Fold(_))
    }

    /// The factor `k` in `θ = π·u/(k·W)`: 2 through a fold, 1 otherwise
    /// (Lean: `Rotation.slope_of_equal_rates`).
    pub fn k(&self) -> u32 {
        if self.through_fold() {
            2
        } else {
            1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cf() -> ConfocalParams {
        ConfocalParams::standard()
    }

    #[test]
    fn hyperbolic_lambda2_stops_at_the_wall_first() {
        // Λ = 1.6 < β = 2.5: the caustic is outside the table.
        let o = Oval::lambda2(&cf(), 1.6, Some(2.5)).unwrap();
        assert_eq!(o.lo(), End::Wall(2.5));
        // Λ = 3.0 > β: the caustic is reached first.
        let o = Oval::lambda2(&cf(), 3.0, Some(2.5)).unwrap();
        assert_eq!(o.lo(), End::Turn(3.0));
    }

    #[test]
    fn degenerate_intervals_are_none() {
        assert!(
            Oval::lambda1(&cf(), 0.5, 0.5).is_none(),
            "caustic on the wall"
        );
        assert!(
            Oval::lambda1(&cf(), 0.3, 0.5).is_none(),
            "caustic outside the wall"
        );
        assert!(Oval::lambda1(&cf(), 1.0, 0.0).is_none(), "separatrix");
        assert!(
            Oval::lambda2(&cf(), 0.5, None).is_none(),
            "full ellipse: λ₂ circulates"
        );
    }

    #[test]
    fn k_follows_the_ends() {
        assert_eq!(Oval::lambda1(&cf(), 0.5, 0.0).unwrap().k(), 1); // wall → turn
        assert_eq!(Oval::lambda1(&cf(), 2.0, 0.0).unwrap().k(), 2); // wall → fold
        assert_eq!(Oval::lambda2(&cf(), 3.0, None).unwrap().k(), 2); // turn → fold
    }
}
