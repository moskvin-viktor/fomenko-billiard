//! The rotation axis: a vertical axis of `ω₁ : ω₂` beside the table.
//!
//! Drawn in `y = ρ/(1+ρ) = ω₁/(ω₁+ω₂)`, so the whole range `ρ ∈ (0, ∞)` fits:
//! `1:1` in the middle, `λ₁`-dominated at the top. Each tick is a ratio `p : q`
//! realised by some level of the current table (every orbit there is
//! periodic); the cursor is the current level's `ρ`. Clicking a tick, or
//! `;` / `'`, moves `Λ` onto a periodic level. Separate from the molecule
//! strip on purpose: the strip is the topology of the levels, this axis is
//! their dynamics.

use macroquad::prelude::*;

use crate::rotation::{PeriodicLevel, Rotation};

/// Ticks closer than this (px) share one label.
const LABEL_GAP: f32 = 13.0;

const AXIS: Color = color_u8!(120, 120, 150, 160);
const TICK: Color = color_u8!(150, 200, 255, 200);
const ACTIVE: Color = color_u8!(255, 90, 90, 255);
const TEXT: Color = color_u8!(200, 200, 225, 220);

/// Screen placement of the axis.
pub struct AxisLayout {
    /// The axis line's `x`.
    pub x: f32,
    /// Screen `y` of fraction 1 (`ρ → ∞`).
    pub top: f32,
    /// Screen `y` of fraction 0 (`ρ → 0`).
    pub bottom: f32,
}

impl AxisLayout {
    fn y_of(&self, fraction: f64) -> f32 {
        self.bottom + (self.top - self.bottom) * fraction as f32
    }
}

/// Draw the axis. `current` is the current level's rotation (if it is a
/// torus level), `on_level` the periodic level `Λ` sits on. Returns the `Λ` of
/// a clicked tick: of the levels with that ratio, the one nearest `lam`.
pub fn draw_axis(
    levels: &[PeriodicLevel],
    current: Option<Rotation>,
    on_level: Option<&PeriodicLevel>,
    lam: f32,
    lay: &AxisLayout,
) -> Option<f32> {
    draw_line(lay.x, lay.top, lay.x, lay.bottom, 2.0, AXIS);
    draw_text("ω₁ : ω₂", lay.x - 24.0, lay.top - 22.0, 15.0, TEXT);
    draw_text("λ₁ fast", lay.x - 20.0, lay.top - 8.0, 11.0, AXIS);
    draw_text("λ₂ fast", lay.x - 20.0, lay.bottom + 16.0, 11.0, AXIS);

    // One tick per ratio; levels come in Λ order, ratios may repeat (once per
    // regime), so collect the distinct ones, lowest order first for labels.
    let mut ratios: Vec<(u32, u32)> = Vec::new();
    for l in levels {
        if !ratios.contains(&(l.p, l.q)) {
            ratios.push((l.p, l.q));
        }
    }
    ratios.sort_by_key(|&(p, q)| (p + q, p));

    let mut labelled: Vec<f32> = Vec::new();
    for &(p, q) in &ratios {
        let sy = lay.y_of(p as f64 / (p + q) as f64);
        let active = on_level.is_some_and(|l| (l.p, l.q) == (p, q));
        let (len, col) = if active { (14.0, ACTIVE) } else { (8.0 - (p + q).min(8) as f32 * 0.5, TICK) };
        draw_line(lay.x - len, sy, lay.x + len, sy, if active { 2.5 } else { 1.0 }, col);
        if active || labelled.iter().all(|&y| (y - sy).abs() >= LABEL_GAP) {
            draw_text(format!("{p}:{q}"), lay.x + 12.0, sy + 4.0, 12.0, col);
            labelled.push(sy);
        }
    }

    // Cursor at the current level.
    match current {
        Some(r) => {
            let sy = lay.y_of(r.fraction());
            draw_triangle(
                vec2(lay.x - 4.0, sy),
                vec2(lay.x - 16.0, sy - 6.0),
                vec2(lay.x - 16.0, sy + 6.0),
                WHITE,
            );
            let text = match on_level {
                Some(l) => format!("periodic {}:{}  {} bounces", l.p, l.q, l.bounces),
                None => format!("ρ = {:.4}", r.rho()),
            };
            let col = if on_level.is_some() { ACTIVE } else { TEXT };
            draw_text(&text, centred(&text, 13, lay.x), lay.bottom + 32.0, 13.0, col);
        }
        None => {
            let text = "degenerate level";
            draw_text(text, centred(text, 13, lay.x), lay.bottom + 32.0, 13.0, AXIS);
        }
    }
    let help = "[;] ['] periodic  [R] hide";
    draw_text(help, centred(help, 11, lay.x), lay.bottom + 46.0, 11.0, AXIS);

    clicked(levels, &ratios, lam, lay)
}

/// Left edge of `text` centred on `x`, pushed in to stay on screen.
fn centred(text: &str, size: u16, x: f32) -> f32 {
    let tw = measure_text(text, None, size, 1.0).width;
    (x - tw * 0.5).min(screen_width() - tw - 8.0).max(8.0)
}

/// A left click on a tick: the nearest-to-`lam` level with that ratio.
fn clicked(levels: &[PeriodicLevel], ratios: &[(u32, u32)], lam: f32, lay: &AxisLayout) -> Option<f32> {
    if !is_mouse_button_pressed(MouseButton::Left) {
        return None;
    }
    let (mx, my) = mouse_position();
    if (mx - lay.x).abs() > 30.0 || my < lay.top - 6.0 || my > lay.bottom + 6.0 {
        return None;
    }
    let &(p, q) = ratios.iter().min_by(|a, b| {
        let d = |&(p, q): &(u32, u32)| (lay.y_of(p as f64 / (p + q) as f64) - my).abs();
        d(a).total_cmp(&d(b))
    })?;
    if (lay.y_of(p as f64 / (p + q) as f64) - my).abs() > 8.0 {
        return None;
    }
    levels
        .iter()
        .filter(|l| (l.p, l.q) == (p, q))
        .min_by(|a, b| (a.lam - lam).abs().total_cmp(&(b.lam - lam).abs()))
        .map(|l| l.lam)
}
