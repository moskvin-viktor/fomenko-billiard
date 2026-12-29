//! The core confocal geometry, written once over any [`Real`].
//!
//! `quadratic::ConfocalQuadric` and `torus::confocal` call these with `f32`;
//! the operation order is exactly that of the original glam code (and of the
//! op sequences modelled in `lean/BilliardSpec/Rounding.lean`), which
//! `tests::matches_glam` checks bit for bit. The spec tests run the same
//! functions on intervals to check the Lean theorems exactly
//! (`tests/lean_spec.rs`, module `exact_spec`).

use crate::real::Real;

/// A 2-vector.
pub type V2<T> = (T, T);

#[inline]
pub fn dot<T: Real>(u: V2<T>, v: V2<T>) -> T {
    (u.0 * v.0) + (u.1 * v.1)
}

/// glam's `normalize`: `v · (1/√(v·v))`.
#[inline]
pub fn normalize<T: Real>(v: V2<T>) -> V2<T> {
    let r = T::lit(1.0) / dot(v, v).sqrt();
    (v.0 * r, v.1 * r)
}

/// `Q_λ(x, y) = (b − λ)x² + (a − λ)y² − (a − λ)(b − λ)`.
#[inline]
pub fn q<T: Real>(a: T, b: T, lam: T, p: V2<T>) -> T {
    (b - lam) * p.0 * p.0 + (a - lam) * p.1 * p.1 - (a - lam) * (b - lam)
}

/// `∇Q_λ = (2(b − λ)x, 2(a − λ)y)`.
#[inline]
pub fn grad<T: Real>(a: T, b: T, lam: T, p: V2<T>) -> V2<T> {
    (T::lit(2.0) * (b - lam) * p.0, T::lit(2.0) * (a - lam) * p.1)
}

/// `−∇Q/|∇Q|`.
#[inline]
pub fn inward_normal<T: Real>(a: T, b: T, lam: T, p: V2<T>) -> V2<T> {
    let n = normalize(grad(a, b, lam, p));
    (-n.0, -n.1)
}

/// Specular reflection `dir − 2(dir·n)n` in the inward unit normal.
#[inline]
pub fn reflect<T: Real>(a: T, b: T, lam: T, p: V2<T>, dir: V2<T>) -> V2<T> {
    let n = inward_normal(a, b, lam, p);
    let s = T::lit(2.0) * dot(dir, n);
    (dir.0 - s * n.0, dir.1 - s * n.1)
}

/// Both forward (`t > 1e-6`) roots of `Q(p + t·dir) = 0`, ascending, by the
/// cancellation-free quadratic formula.
pub fn intersect_roots<T: Real>(
    a: T,
    b: T,
    lam: T,
    p: V2<T>,
    dir: V2<T>,
) -> (Option<T>, Option<T>) {
    let bx = b - lam;
    let ay = a - lam;

    let qa = bx * dir.0 * dir.0 + ay * dir.1 * dir.1;
    let qb = T::lit(2.0) * (bx * p.0 * dir.0 + ay * p.1 * dir.1);
    let qc = bx * p.0 * p.0 + ay * p.1 * p.1 - ay * bx;

    let eps = T::lit(1e-6).val();
    let tiny = T::lit(1e-12).val();
    if qa.abs().val() < tiny {
        if qb.abs().val() < tiny {
            return (None, None);
        }
        let t = -qc / qb;
        return if t.val() > eps {
            (Some(t), None)
        } else {
            (None, None)
        };
    }

    let disc = qb * qb - T::lit(4.0) * qa * qc;
    if disc.val() < 0.0 {
        return (None, None);
    }
    let sd = disc.sqrt();
    let qq = T::lit(-0.5) * (qb + qb.signum() * sd);
    let (mut t1, mut t2) = if qq.val() != 0.0 {
        (qq / qa, qc / qq)
    } else {
        (-sd / (T::lit(2.0) * qa), sd / (T::lit(2.0) * qa))
    };
    if t1.val() > t2.val() {
        std::mem::swap(&mut t1, &mut t2);
    }
    let r1 = if t1.val() > eps { Some(t1) } else { None };
    let r2 = if t2.val() > eps { Some(t2) } else { None };
    (r1, r2)
}

/// The four intersection points `[tr, br, bl, tl]` of two confocal quadrics,
/// or `None` if they don't meet (`x² < 0` or `y² < 0`).
pub fn intersections<T: Real>(a: T, b: T, lam1: T, lam2: T) -> Option<[V2<T>; 4]> {
    let x2 = ((a - lam1) * (a - lam2)) / (a - b);
    let y2 = ((b - lam1) * (b - lam2)) / (b - a);
    if x2.val() < 0.0 || y2.val() < 0.0 {
        return None;
    }
    let x = x2.sqrt();
    let y = y2.sqrt();
    Some([(x, y), (x, -y), (-x, -y), (-x, y)])
}

/// Unit velocity tangent to the caustic `Q_Λ = 0` at `p`, oriented by `hint`.
pub fn velocity_from_caustic<T: Real>(a: T, b: T, p: V2<T>, lambda: T, hint: V2<T>) -> V2<T> {
    let t = normalize((-(a - lambda) * p.1, (b - lambda) * p.0));
    let hint = normalize(hint);
    if dot(t, hint).val() >= 0.0 {
        t
    } else {
        (-t.0, -t.1)
    }
}

/// Confocal coordinates `(λ₁, λ₂)`, `λ₁ ≤ λ₂`: the roots of
/// `λ² − (a + b − x² − y²)λ + (ab − bx² − ay²)`, sign-safe near the foci.
pub fn confocal_coords<T: Real>(a: T, b: T, x: T, y: T) -> V2<T> {
    let p = a + b - x * x - y * y; // λ₁ + λ₂
    let q = a * b - b * x * x - a * y * y; // λ₁ · λ₂
    let disc = (p * p - T::lit(4.0) * q).max0(); // (λ₂ − λ₁)²
    let big = if p.val() >= 0.0 {
        T::lit(0.5) * (p + disc.sqrt())
    } else {
        T::lit(0.5) * (p - disc.sqrt())
    };
    let small = if big.val() != 0.0 {
        q / big
    } else {
        T::lit(0.0)
    };
    if small.val() <= big.val() {
        (small, big)
    } else {
        (big, small)
    }
}

/// Caustic parameter `Λ = b − L² + (a − b)v̂_y²` of the normalized velocity.
pub fn caustic<T: Real>(a: T, b: T, p: V2<T>, v: V2<T>) -> T {
    let n = (v.0 * v.0 + v.1 * v.1).sqrt();
    let (vx, vy) = (v.0 / n, v.1 / n);
    let l = p.0 * vy - p.1 * vx;
    b - l * l + (a - b) * vy * vy
}

/// `(λ̇₁, λ̇₂)` by implicit differentiation: `λ̇ᵢ = 2Gᵢ/(λᵢ − λⱼ)`.
pub fn lam_dots<T: Real>(a: T, b: T, p: V2<T>, v: V2<T>, lam1: T, lam2: T) -> V2<T> {
    let d = lam1 - lam2;
    let d1 = T::lit(2.0) * (p.0 * (b - lam1) * v.0 + p.1 * (a - lam1) * v.1) / d;
    let d2 = T::lit(-2.0) * (p.0 * (b - lam2) * v.0 + p.1 * (a - lam2) * v.1) / d;
    (d1, d2)
}

#[cfg(test)]
mod tests {
    use super::*;
    use macroquad::prelude::*;

    /// xorshift, so the comparison covers many bit patterns reproducibly.
    fn rng(seed: &mut u64) -> f32 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        (*seed >> 40) as f32 / (1u64 << 24) as f32 * 4.0 - 2.0
    }

    /// The generic `f32` code is bit-identical to the original glam
    /// expressions (so the `Rounding.lean` op model still describes it).
    #[test]
    fn matches_glam() {
        let mut s = 0x9E37_79B9_7F4A_7C15u64;
        let (a, b) = (4.0f32, 1.0f32);
        for _ in 0..20000 {
            let lam = rng(&mut s) + 1.5;
            let p = vec2(rng(&mut s), rng(&mut s));
            let dir = vec2(rng(&mut s), rng(&mut s));
            // reflect
            let g = vec2(2.0 * (b - lam) * p.x, 2.0 * (a - lam) * p.y);
            let n = -g.normalize();
            let want = dir - 2.0 * dir.dot(n) * n;
            let got = reflect(a, b, lam, (p.x, p.y), (dir.x, dir.y));
            assert_eq!(
                (got.0.to_bits(), got.1.to_bits()),
                (want.x.to_bits(), want.y.to_bits())
            );
            // eval
            let want_q = (b - lam) * p.x * p.x + (a - lam) * p.y * p.y - (a - lam) * (b - lam);
            assert_eq!(q(a, b, lam, (p.x, p.y)).to_bits(), want_q.to_bits());
            // caustic tangent
            let t = vec2(-(a - lam) * p.y, (b - lam) * p.x).normalize();
            let h = dir.normalize();
            let want_t = if t.dot(h) >= 0.0 { t } else { -t };
            let got_t = velocity_from_caustic(a, b, (p.x, p.y), lam, (dir.x, dir.y));
            assert_eq!(
                (got_t.0.to_bits(), got_t.1.to_bits()),
                (want_t.x.to_bits(), want_t.y.to_bits())
            );
            // confocal coordinates (original `torus::confocal`)
            let (x, y) = (p.x, p.y);
            let pp = a + b - x * x - y * y;
            let qq = a * b - b * x * x - a * y * y;
            let disc = (pp * pp - 4.0 * qq).max(0.0);
            let big = if pp >= 0.0 {
                0.5 * (pp + disc.sqrt())
            } else {
                0.5 * (pp - disc.sqrt())
            };
            let small = if big != 0.0 { qq / big } else { 0.0 };
            let want_c = if small <= big {
                (small, big)
            } else {
                (big, small)
            };
            let got_c = confocal_coords(a, b, x, y);
            assert_eq!(
                (got_c.0.to_bits(), got_c.1.to_bits()),
                (want_c.0.to_bits(), want_c.1.to_bits())
            );
            // caustic (original `torus::caustic`)
            let nn = (dir.x * dir.x + dir.y * dir.y).sqrt();
            let (vx, vy) = (dir.x / nn, dir.y / nn);
            let l = x * vy - y * vx;
            let want_l = b - l * l + (a - b) * vy * vy;
            assert_eq!(
                caustic(a, b, (x, y), (dir.x, dir.y)).to_bits(),
                want_l.to_bits()
            );
            // lam_dots (original `torus::lam_dots`)
            let (l1, l2) = want_c;
            let d = l1 - l2;
            let w1 = 2.0 * (x * (b - l1) * dir.x + y * (a - l1) * dir.y) / d;
            let w2 = -2.0 * (x * (b - l2) * dir.x + y * (a - l2) * dir.y) / d;
            let got_d = lam_dots(a, b, (x, y), (dir.x, dir.y), l1, l2);
            assert_eq!(
                (got_d.0.to_bits(), got_d.1.to_bits()),
                (w1.to_bits(), w2.to_bits())
            );
        }
    }
}
