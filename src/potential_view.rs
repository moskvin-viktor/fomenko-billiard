//! Making the Hooke potential `V = ½k r²` visible in the 2D view.
//!
//! * [`PotentialImage`] — the table shaded by `V` (dark = low, warm = high),
//!   with equipotential rings, and the region the energy cannot reach
//!   (`2h < k r²`) tinted and hatched;
//! * [`draw_zero_speed_circle`] — the boundary `r² = 2h/k` of that region,
//!   where the ball stops;
//! * [`draw_trajectory_speed`] — trajectories coloured by speed
//!   `|v| = √(2h − k r²)` (blue slow → yellow fast), read off the position
//!   alone since `2h` is conserved (`hEnergy_flow`).

use crate::domain::Domain;
use crate::render::{hsl_to_rgb, Camera};
use macroquad::prelude::*;

/// `r²` range over the table: `(min, max)` (`min = 0` when the centre is inside).
pub fn r2_range(domain: &Domain) -> (f64, f64) {
    let pts = domain.sample_boundary(96);
    let r2 = |p: &Vec2| (p.x * p.x + p.y * p.y) as f64;
    let hi = pts.iter().map(r2).fold(0.0, f64::max);
    let lo = if domain.contains(vec2(0.0, 0.0)) {
        0.0
    } else {
        pts.iter().map(r2).fold(f64::MAX, f64::min)
    };
    (lo, hi)
}

/// Speed range `(min, max)` over the reachable part of the table.
pub fn speed_range(domain: &Domain, k: f64, h2: f64) -> (f32, f32) {
    let (lo, hi) = r2_range(domain);
    let v = |r2: f64| (h2 - k * r2).max(0.0).sqrt() as f32;
    let (a, b) = (v(lo), v(hi));
    (a.min(b), a.max(b))
}

/// Colour of a speed fraction `t ∈ [0, 1]`: blue (slow) → yellow (fast).
pub fn speed_color(t: f32) -> Color {
    hsl_to_rgb(230.0 - 180.0 * t.clamp(0.0, 1.0), 0.85, 0.55)
}

/// Colour of a potential fraction `t ∈ [0, 1]` (low → high).
fn potential_color(t: f32) -> Color {
    let t = t.clamp(0.0, 1.0);
    let mut c = hsl_to_rgb(225.0 - 195.0 * t, 0.55, 0.14 + 0.2 * t);
    c.a = 0.85;
    c
}

/// The shaded table, rasterised once per (table, `k`, `2h`).
pub struct PotentialImage {
    key: (usize, u32, u32),
    tex: Texture2D,
    /// World bounding box `(x0, y0, x1, y1)` the texture covers.
    bbox: (f32, f32, f32, f32),
    /// Speed range `(min, max)` over the reachable part of the table.
    vrange: (f32, f32),
}

impl PotentialImage {
    /// Rasterise the potential over `domain` (`key` identifies the table).
    pub fn new(domain: &Domain, idx: usize, k: f32, h2: f64) -> Self {
        let pts = domain.sample_boundary(96);
        let (mut x0, mut y0, mut x1, mut y1) = (f32::MAX, f32::MAX, f32::MIN, f32::MIN);
        let (mut r2_lo, mut r2_hi) = (f64::MAX, 0.0f64);
        for p in &pts {
            x0 = x0.min(p.x);
            y0 = y0.min(p.y);
            x1 = x1.max(p.x);
            y1 = y1.max(p.y);
            let r2 = (p.x * p.x + p.y * p.y) as f64;
            r2_lo = r2_lo.min(r2);
            r2_hi = r2_hi.max(r2);
        }
        if domain.contains(vec2(0.0, 0.0)) {
            r2_lo = 0.0;
        }
        let (dx, dy) = ((x1 - x0).max(1e-3), (y1 - y0).max(1e-3));
        let w = 240usize;
        let h = ((w as f32 * dy / dx) as usize).clamp(24, 480);
        let kf = k as f64;
        let (vlo, vhi) = {
            let (a, b) = (kf * r2_lo, kf * r2_hi);
            (a.min(b), a.max(b))
        };
        let speed = |r2: f64| (h2 - kf * r2).max(0.0).sqrt() as f32;
        let (va, vb) = (speed(r2_lo), speed(r2_hi));
        let vrange = (va.min(vb), va.max(vb));
        const RINGS: f64 = 6.0;
        let mut img = Image::gen_image_color(w as u16, h as u16, Color::new(0.0, 0.0, 0.0, 0.0));
        for j in 0..h {
            for i in 0..w {
                let p = vec2(
                    x0 + (i as f32 + 0.5) / w as f32 * dx,
                    y1 - (j as f32 + 0.5) / h as f32 * dy,
                );
                if !domain.contains(p) {
                    continue;
                }
                let r2 = (p.x * p.x + p.y * p.y) as f64;
                let v2 = kf * r2;
                let t = if vhi > vlo {
                    (v2 - vlo) / (vhi - vlo)
                } else {
                    0.0
                };
                let mut c = potential_color(t as f32);
                // Equipotential rings: circles at equal steps of V.
                let f = (t * RINGS).fract();
                if t > 1e-3 && t < 1.0 - 1e-3 && !(0.025..=0.975).contains(&f) {
                    c = Color::new(c.r + 0.25, c.g + 0.25, c.b + 0.3, 0.9);
                }
                // Out of reach: kinetic energy would be negative.
                if h2 - v2 < 0.0 {
                    let hatch = (i + j) % 7 < 2;
                    c = if hatch {
                        Color::new(0.75, 0.25, 0.2, 0.9)
                    } else {
                        Color::new(0.35, 0.08, 0.08, 0.9)
                    };
                }
                img.set_pixel(i as u32, j as u32, c);
            }
        }
        let tex = Texture2D::from_image(&img);
        tex.set_filter(FilterMode::Linear);
        Self {
            key: (idx, k.to_bits(), (h2 as f32).to_bits()),
            tex,
            bbox: (x0, y0, x1, y1),
            vrange,
        }
    }

    pub fn vrange(&self) -> (f32, f32) {
        self.vrange
    }

    pub fn matches(&self, idx: usize, k: f32, h2: f64) -> bool {
        self.key == (idx, k.to_bits(), (h2 as f32).to_bits())
    }

    pub fn draw(&self, cam: &Camera, w: f32, h: f32) {
        let (x0, y0, x1, y1) = self.bbox;
        let tl = cam.world_to_screen(vec2(x0, y1), w, h);
        let br = cam.world_to_screen(vec2(x1, y0), w, h);
        draw_texture_ex(
            &self.tex,
            tl.x,
            tl.y,
            WHITE,
            DrawTextureParams {
                dest_size: Some(br - tl),
                ..Default::default()
            },
        );
    }
}

/// The circle `r² = 2h/k` where the speed vanishes (`k > 0`): dashed, with a
/// `v = 0` label. Nothing for `k ≤ 0` (the energy reaches everywhere).
pub fn draw_zero_speed_circle(k: f32, h2: f64, cam: &Camera, w: f32, h: f32) {
    if k <= 0.0 || h2 <= 0.0 {
        return;
    }
    let r = (h2 / k as f64).sqrt() as f32;
    let col = color_u8!(255, 110, 80, 230);
    const N: usize = 180;
    for i in (0..N).step_by(2) {
        let a0 = i as f32 / N as f32 * std::f32::consts::TAU;
        let a1 = (i + 1) as f32 / N as f32 * std::f32::consts::TAU;
        let p0 = cam.world_to_screen(vec2(r * a0.cos(), r * a0.sin()), w, h);
        let p1 = cam.world_to_screen(vec2(r * a1.cos(), r * a1.sin()), w, h);
        draw_line(p0.x, p0.y, p1.x, p1.y, 2.0, col);
    }
    let at = cam.world_to_screen(vec2(r * 0.707, r * 0.707), w, h);
    draw_text("v = 0", at.x + 6.0, at.y - 6.0, 16.0, col);
}

/// Draw flights (one polyline per flight) coloured by speed
/// `|v| = √(2h − k r²)` at each chord, normalised to `vrange`; bounce markers
/// at every third flight end.
pub fn draw_trajectory_speed(
    flights: &[Vec<Vec2>],
    k: f32,
    h2: f64,
    vrange: (f32, f32),
    cam: &Camera,
    w: f32,
    h: f32,
) {
    let span = (vrange.1 - vrange.0).max(1e-6);
    let speed = |p: Vec2| (h2 as f32 - k * p.length_squared()).max(0.0).sqrt();
    for pts in flights {
        for seg in pts.windows(2) {
            let t = (speed(0.5 * (seg[0] + seg[1])) - vrange.0) / span;
            let a = cam.world_to_screen(seg[0], w, h);
            let b = cam.world_to_screen(seg[1], w, h);
            draw_line(a.x, a.y, b.x, b.y, 1.8, speed_color(t));
        }
    }
    for pts in flights.iter().step_by(3) {
        let Some(&q) = pts.last() else { continue };
        let s = cam.world_to_screen(q, w, h);
        draw_circle(s.x, s.y, 2.5, speed_color((speed(q) - vrange.0) / span));
    }
}

/// Two small colour bars: speed (slow → fast) and potential (low → high).
pub fn draw_legend(x: f32, y: f32) {
    let bar = |x: f32, label_lo: &str, label_hi: &str, col: &dyn Fn(f32) -> Color| {
        draw_text(label_lo, x, y + 10.0, 14.0, color_u8!(190, 190, 210, 220));
        let bx = x + 6.0 + 7.5 * label_lo.chars().count() as f32;
        for i in 0..40 {
            draw_rectangle(bx + i as f32 * 2.0, y, 2.0, 10.0, col(i as f32 / 39.0));
        }
        draw_text(
            label_hi,
            bx + 84.0,
            y + 10.0,
            14.0,
            color_u8!(190, 190, 210, 220),
        );
    };
    bar(x, "slow", "fast", &speed_color);
    bar(x + 200.0, "V low", "high", &|t| {
        let mut c = potential_color(t);
        c.a = 1.0;
        c
    });
}
