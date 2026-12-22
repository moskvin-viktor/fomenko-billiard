//! The app: input → state → draw loop.
//!
//! Extracted from the old `main.rs` monolith.  `main.rs` is now a thin shell
//! that constructs an [`App`] and runs it; the loop state, the rebuild-on-change
//! [`ViewState`], and the input/animation/draw logic all live here.

use crate::second_integral::{LambdaRange, SecondIntegralRange};
use crate::torus::ConfocalParams;
use crate::{
    phase3d, presets, render,
    ui::{self, Slider},
};
use macroquad::prelude::*;

// Λ change per arrow-key press.
const KEY_STEP: f32 = 0.05;

// Λ swept per second during animation.
const ANIM_SPEED: f32 = 0.4;

// Hooke spring constant `k` change per `=` / `-` press, and its range.
const HOOKE_STEP: f32 = 0.1;
const HOOKE_RANGE: (f32, f32) = (-1.0, 3.0);

// Periodic levels are listed up to this order `p + q` of `ρ = p/q`.
const PERIODIC_ORDER: u32 = 12;

// Energy scale factor per `,` / `.` press, and its range (1 = default `2h`).
const ENERGY_STEP: f32 = 1.25;
const ENERGY_RANGE: (f32, f32) = (0.05, 4.0);

// Rebuildable derived-view state
// ----------------------------------------------------------------
// ----------------------------------------------------------------

/// Everything that must be recomputed together whenever the domain, the second
/// integral, or the 3D toggle changes. Grouping them into one type makes the
/// "rebuild on change" invariant explicit instead of a 3-line copy-paste
/// repeated at every input handler.
struct ViewState {
    /// Start points used to draw the 2D billiard trajectories.
    start_points: Vec<(Vec2, Vec2)>,
    /// 2D billiard trajectories: one polyline per flight between bounces
    /// (two points for a straight flight, a sampled arc with a Hooke potential).
    trajectories: Vec<Vec<Vec<Vec2>>>,
    /// Dense phase-space trajectories filling the 3D Liouville torus.
    /// Empty unless the 3D view is active (or `--burn` forced it).
    phase_trajectories: Vec<Vec<phase3d::PhasePoint>>,
    /// Short (few-bounce) phase-space highlights drawn red on the torus.
    torus_highlights: Vec<Vec<phase3d::PhasePoint>>,
    /// π⁻¹(boundary): phase-space points on the domain walls / caustic,
    /// drawn in distinct colours on the torus so the billiard's own boundary is
    /// visible wrapped around the abstract torus.
    boundary_preimage: Vec<(phase3d::PhasePoint, bool)>,
    /// Flat-chart trajectories for a pseudo-integrable table (the L).  When
    /// non-empty, the 3D view renders these instead of the torus path.
    flat_trajectories: Vec<Vec<crate::pseudo::FlatPhasePoint>>,
    /// Short (few-bounce) example trajectories on the flat surface, drawn red
    /// (like the smooth case's `torus_highlights`).
    flat_highlights: Vec<Vec<crate::pseudo::FlatPhasePoint>>,
    /// π⁻¹(boundary) on the flat map: walls + caustic, drawn cyan/orange.
    flat_boundary: Vec<(crate::pseudo::FlatPhasePoint, bool)>,
    /// The classified level of the current flat view (torus vs genus-2).
    flat_level: Option<crate::pseudo::Level>,
    /// `Some` when the current flat level sits at a molecule critical value:
    /// the transition kind and exact λc, driving the singular rendering.
    flat_singular: Option<crate::bifurcation::SingularInfo>,
    /// At a degenerate critical level, the collapsed phase manifold: closed 1D
    /// curves (one circle per collapsed torus, two touching at the separatrix)
    /// instead of a 3D torus.  Empty on regular levels.
    curve1d: Vec<Vec<phase3d::PhasePoint>>,
    /// With a Hooke potential on a confocal table: the level's surfaces
    /// (`"2 tori"`, `"genus-2 surface"`), and its caustics `Φ(μ) = 0`.
    hooke_summary: Option<String>,
    hooke_caustics: Vec<f32>,
    /// In-quadrant Hooke tables (the L): the flat geometry of the drawn
    /// component; the surface itself goes in `flat_*`.
    hooke_flat_geo: Option<crate::pseudo::LevelGeometry>,
}

impl ViewState {
    /// An empty view, before the first rebuild against real configs.
    fn empty() -> Self {
        Self {
            start_points: Vec::new(),
            trajectories: Vec::new(),
            phase_trajectories: Vec::new(),
            torus_highlights: Vec::new(),
            boundary_preimage: Vec::new(),
            flat_trajectories: Vec::new(),
            flat_highlights: Vec::new(),
            flat_boundary: Vec::new(),
            flat_level: None,
            flat_singular: None,
            curve1d: Vec::new(),
            hooke_summary: None,
            hooke_caustics: Vec::new(),
            hooke_flat_geo: None,
        }
    }

    fn new(idx: usize, configs: &[presets::Preset], second_int: f32, show_3d: bool) -> Self {
        let mut s = Self::empty();
        s.rebuild(idx, configs, second_int, show_3d, 0.0, 1.0, None);
        s
    }

    /// Recompute the 2D trajectories *and* (if enabled) the 3D torus + red
    /// highlights for the given preset and second-integral value.  With a
    /// Hooke potential (`hooke_k ≠ 0`) the 2D trajectories are the curved
    /// flights of `hooke::trace`; the 3D view stays the free billiard's.
    fn rebuild(
        &mut self,
        idx: usize,
        configs: &[presets::Preset],
        second_int: f32,
        show_3d: bool,
        hooke_k: f32,
        hooke_h2: f64,
        hooke_collapse_to: Option<f32>,
    ) {
        let preset = &configs[idx];
        let domain = &preset.domain;

        // Hooke potential on a confocal table: start points, tori and the
        // level's surfaces come from the Hooke level `s = K/2h`
        // (`hooke_level`), not from the free caustic.
        let hooke_chart = if hooke_k != 0.0 && preset.is_confocal {
            crate::hooke_level::Chart::of_domain(domain)
        } else {
            None
        };
        let hooke_view = hooke_chart
            .as_ref()
            .map(|c| {
                crate::hooke_level::HookeView::build(
                    domain,
                    c,
                    hooke_k,
                    hooke_h2,
                    second_int,
                    show_3d,
                    hooke_collapse_to,
                )
            });
        self.hooke_summary = hooke_view.as_ref().map(|v| v.summary());
        self.hooke_caustics = match &hooke_chart {
            Some(c) => {
                crate::hooke_level::Level::new(c, hooke_k as f64, hooke_h2, second_int as f64)
                    .roots()
                    .into_iter()
                    .filter(|&r| r < c.a)
                    .map(|r| r as f32)
                    .collect()
            }
            None => Vec::new(),
        };

        // 2D billiard: one trajectory per start point on the caustic.  On a
        // degenerate critical layer the caustic collapses to a border piece and
        // the ball slides along it; use the dedicated critical sampler so the
        // 2D view still has start points (the phase sheet draws them).
        let start_points = if let Some(v) = &hooke_view {
            v.starts.clone()
        } else if preset.is_confocal {
            if let Some(structure) = crate::confocal::ConfocalStructure::of_domain(domain) {
                if let Some(crit) =
                    crate::confocal::critical_caustic_starts(&structure, domain, second_int, 64)
                {
                    crit
                } else {
                    crate::get_start_points(
                        second_int,
                        domain,
                        preset.is_confocal,
                        preset.start_center,
                    )
                }
            } else {
                crate::get_start_points(second_int, domain, preset.is_confocal, preset.start_center)
            }
        } else {
            crate::get_start_points(second_int, domain, preset.is_confocal, preset.start_center)
        };
        self.start_points = start_points.clone();
        self.trajectories = start_points
            .iter()
            .map(|&(p, v)| {
                if hooke_k == 0.0 {
                    return domain.trace(p, v, 300).into_iter().map(|(a, b)| vec![a, b]).collect();
                }
                // Polyline tables launch the free start direction at the
                // speed the energy allows there (`|v|² = 2h − k r²`).
                let v = if hooke_view.is_some() {
                    v
                } else {
                    let s2 = hooke_h2 as f32 - hooke_k * p.length_squared();
                    if s2 <= 0.0 {
                        return Vec::new();
                    }
                    v.normalize() * s2.sqrt()
                };
                crate::hooke::trace_polylines(domain, p, v, hooke_k, 300, 12)
            })
            .collect();

        if let Some(v) = hooke_view {
            if show_3d {
                self.clear_3d();
                if let Some(f) = v.flat {
                    self.flat_trajectories = f.trajectories;
                    self.flat_highlights = f.highlights;
                    self.flat_boundary = f.boundary;
                    self.hooke_flat_geo = Some(f.geo);
                } else {
                    self.phase_trajectories = v.trajectories;
                    self.torus_highlights = v.highlights;
                    self.boundary_preimage = v.boundary;
                }
            }
            return;
        }

        if show_3d {
            self.clear_3d();
            if preset.is_confocal {
                // Single source of truth: the level → manifold table.  Whatever
                // it returns is what the 3D view draws.
                let config = crate::manifold::SampleConfig::default();
                match crate::manifold::build_manifold(domain, second_int, &config) {
                    // Degenerate critical layer: the phase manifold collapsed
                    // to closed 1D curves (one circle per collapsed torus).
                    crate::manifold::Manifold::Curve1D { circles, .. } => {
                        self.curve1d = circles;
                    }

                    // Pseudo-integrable table (the L): flat-chart trajectories;
                    // torus levels render as a torus, genus-2 as the cross.
                    crate::manifold::Manifold::FlatSurface {
                        trajectories,
                        level,
                        singular,
                    } => {
                        self.flat_trajectories = trajectories;
                        // Example trajectories: short (few-bounce) flat traces
                        // from the *same* 2D start points, drawn red on top.
                        self.flat_highlights = start_points
                            .iter()
                            .map(|&(p, v)| {
                                crate::pseudo::sample_flat_trajectory(domain, p, v, 4, 8, &level)
                            })
                            .filter(|t| !t.is_empty())
                            .collect();
                        // π⁻¹(boundary): walls + caustic on the flat map.
                        self.flat_boundary =
                            crate::pseudo::sample_flat_boundary(domain, second_int, &level);
                        self.flat_level = Some(level);
                        self.flat_singular = singular;
                    }

                    // Generic integrable level: dense fill of the 3D Liouville
                    // torus, plus red highlights and the boundary preimage.
                    crate::manifold::Manifold::Torus2D { trajectories } => {
                        self.phase_trajectories = trajectories;
                        let bounds = crate::confocal::ConfocalStructure::of_domain(domain)
                            .map(|s| s.torus_bounds())
                            .unwrap_or((0.0, None));
                        // Red highlights on the torus: short (4-bounce) phase
                        // traces from the *same* start points the 2D view drew,
                        // so both views agree on where each torus lives.
                        self.torus_highlights = start_points
                            .iter()
                            .map(|&(p, v)| {
                                phase3d::sample_trajectory_phase_dense(domain, p, v, 4, 8, bounds)
                            })
                            .filter(|t| !t.is_empty())
                            .collect();
                        // π⁻¹(boundary): the walls + caustic curves of the
                        // billiard, mapped onto the torus in distinct colours.
                        self.boundary_preimage =
                            phase3d::boundary_preimage_points(domain, second_int, bounds);
                    }

                    // Forbidden level: nothing to draw.
                    crate::manifold::Manifold::Empty => {}
                }
            } else {
                // Polyline domain: no confocal structure, no manifold table —
                // dense-sample the single start point directly. Uses the raw
                // (position-angle, velocity-angle) embedding, not the
                // confocal action-angle map: that map is only valid for
                // points on the standard confocal ellipse family, and
                // extrapolating it for an unrelated polygon like the square
                // produces wild, unbounded θ₁/θ₂ (see
                // `sample_trajectory_phase_raw`'s doc comment).
                let dense_starts =
                    crate::get_start_points(second_int, domain, false, preset.start_center);
                self.phase_trajectories = dense_starts
                    .iter()
                    .map(|&(p, v)| phase3d::sample_trajectory_phase_raw(domain, p, v, 200, 8))
                    .collect();
                self.torus_highlights = start_points
                    .iter()
                    .map(|&(p, v)| phase3d::sample_trajectory_phase_raw(domain, p, v, 4, 8))
                    .filter(|t| !t.is_empty())
                    .collect();
            }
        } else {
            self.clear_3d();
        }
    }

    /// Clear all 3D-phase-space derived state.
    fn clear_3d(&mut self) {
        self.phase_trajectories.clear();
        self.torus_highlights.clear();
        self.boundary_preimage.clear();
        self.flat_trajectories.clear();
        self.flat_highlights.clear();
        self.flat_boundary.clear();
        self.flat_level = None;
        self.flat_singular = None;
        self.curve1d.clear();
        self.hooke_flat_geo = None;
    }
}

// ----------------------------------------------------------------
// App
// ----------------------------------------------------------------

/// The whole application: owns the loop state and wires input → state → draw.
pub struct App {
    configs: Vec<presets::Preset>,
    caches: Vec<render::CachedDomain>,
    idx: usize,
    second_int: f32,
    /// Spring constant `k` of the Hooke potential `½k(x² + y²)`; 0 = free.
    hooke_k: f32,
    /// Energy scale: `2h = scale · hooke_level::energy_for(domain, k)`.
    hooke_energy: f32,
    /// The shaded potential of the current table (2D view), and the speed
    /// range the trajectory colours are normalised to.
    potential_img: Option<crate::potential_view::PotentialImage>,
    hooke_vrange: (f32, f32),
    slider: Slider,
    show_3d: bool,
    animate: bool,
    anim_dir: f32,
    cam3d: phase3d::OrbitCamera3,
    view: ViewState,
    torus_render: crate::torus_render::TorusRender,
    flat_render: crate::pseudo::FlatRender,
    burn_frames: Option<u32>,
    show_molecule: bool,
    markers: Vec<crate::molecule_view::LayerMarker>,
    /// The rotation axis (`R`): periodic levels of each preset, `ρ = p/q`
    /// with `p + q ≤ PERIODIC_ORDER` (empty unless its levels are tori).
    show_rotation: bool,
    periodic: Vec<Vec<crate::rotation::PeriodicLevel>>,
}

impl App {
    pub fn new() -> Self {
        let configs = presets::all_presets();
        let caches: Vec<render::CachedDomain> = configs
            .iter()
            .map(|p| render::CachedDomain::new(&p.domain))
            .collect();

        let periodic = configs
            .iter()
            .map(|p| {
                crate::confocal::ConfocalStructure::of_domain(&p.domain)
                    .filter(|_| p.is_confocal)
                    .map_or_else(Vec::new, |s| crate::rotation::periodic_levels(&s, PERIODIC_ORDER))
            })
            .collect();
        let mut app = Self {
            configs,
            caches,
            idx: 0,
            second_int: 0.2, // Λ for confocal, θ/π for polyline
            hooke_k: 0.0,
            hooke_energy: 1.0,
            potential_img: None,
            hooke_vrange: (0.0, 1.0),
            slider: Slider::new(),
            show_3d: false,
            animate: false,
            anim_dir: 1.0,
            cam3d: phase3d::OrbitCamera3::new(),
            view: ViewState::empty(),
            torus_render: crate::torus_render::TorusRender::new(),
            flat_render: crate::pseudo::FlatRender::new(),
            burn_frames: None,
            show_molecule: true,
            markers: Vec::new(),
            show_rotation: true,
            periodic,
        };
        // Build the initial view against the real configs.
        app.view = ViewState::new(app.idx, &app.configs, app.second_int, app.show_3d);
        app.rebuild_markers();
        app
    }

    /// Parse the `--burn[=N]` profiling hook: force 3D mode, build the torus,
    /// run N frames, then exit — so `perf`/flamegraph get a bounded run.
    fn parse_burn(&mut self) {
        for arg in std::env::args().skip(1) {
            if let Some(n) = arg.strip_prefix("--burn=") {
                self.burn_frames = n.parse().ok();
            } else if arg == "--burn" {
                self.burn_frames = Some(300);
            }
        }
        if self.burn_frames.is_some() {
            self.show_3d = true;
            self.rebuild();
        }
    }

    fn rebuild(&mut self) {
        self.rebuild_markers();
        if let Some((lo, hi)) = self.hooke_range() {
            // Out of range (new preset, new k): jump to a regular level in the
            // middle of the strip rather than onto its degenerate end.
            if self.second_int < lo || self.second_int > hi {
                let mid = 0.5 * (lo + hi);
                self.second_int = self
                    .markers
                    .iter()
                    .filter(|m| m.label == "regular")
                    .map(|m| m.lam)
                    .min_by(|a, b| (a - mid).abs().total_cmp(&(b - mid).abs()))
                    .unwrap_or(mid);
            }
        }
        let hooke_h2 = self.hooke_h2();
        let collapse_to = self
            .hooke_range()
            .and_then(|_| crate::hooke_level::collapse(&self.markers, self.second_int).1);
        self.view.rebuild(
            self.idx,
            &self.configs,
            self.second_int,
            self.show_3d,
            self.hooke_k,
            hooke_h2,
            collapse_to,
        );
    }

    /// Recompute the special-layer markers for the current preset.
    fn rebuild_markers(&mut self) {
        let preset = &self.configs[self.idx];
        self.markers = match self.hooke_chart() {
            Some(chart) => crate::hooke_level::markers(&chart, self.hooke_k, self.hooke_h2()),
            None => crate::molecule_view::layer_markers(preset),
        };
    }

    /// The energy `2h` of the Hooke billiard on the current table.
    fn hooke_h2(&self) -> f64 {
        crate::hooke_level::energy_for(&self.configs[self.idx].domain, self.hooke_k)
            * self.hooke_energy as f64
    }

    /// Re-rasterise the shaded potential when the table, `k` or `2h` changed.
    fn update_potential_image(&mut self) {
        if self.hooke_k == 0.0 {
            return;
        }
        let h2 = self.hooke_h2();
        if self.potential_img.as_ref().is_some_and(|p| p.matches(self.idx, self.hooke_k, h2)) {
            return;
        }
        let domain = &self.configs[self.idx].domain;
        self.potential_img =
            Some(crate::potential_view::PotentialImage::new(domain, self.idx, self.hooke_k, h2));
        self.hooke_vrange = crate::potential_view::speed_range(domain, self.hooke_k as f64, h2);
    }

    /// The confocal chart when a Hooke potential is on (`k ≠ 0`, confocal table).
    fn hooke_chart(&self) -> Option<crate::hooke_level::Chart> {
        let preset = &self.configs[self.idx];
        if self.hooke_k == 0.0 || !preset.is_confocal {
            return None;
        }
        crate::hooke_level::Chart::of_domain(&preset.domain)
    }

    /// The slider range of `s = K/2h` on the Hooke strip: its outermost markers.
    fn hooke_range(&self) -> Option<(f32, f32)> {
        self.hooke_chart()?;
        Some((self.markers.first()?.lam, self.markers.last()?.lam))
    }

    /// Snap the second integral to the previous / next special layer.
    fn snap_special(&mut self, dir: i32) {
        if self.markers.is_empty() {
            return;
        }
        let current = self.second_int;
        if let Some(next) = crate::molecule_view::snap_nearest(&self.markers, current, dir) {
            self.second_int = next;
            self.rebuild();
        }
    }

    /// The rotation axis's periodic levels, when it applies: a free billiard
    /// on a table whose levels are tori.
    fn periodic_levels(&self) -> &[crate::rotation::PeriodicLevel] {
        if self.hooke_k != 0.0 {
            return &[];
        }
        &self.periodic[self.idx]
    }

    /// Snap Λ to the previous / next periodic level.
    fn snap_periodic(&mut self, dir: i32) {
        if let Some(next) = crate::rotation::snap(self.periodic_levels(), self.second_int, dir) {
            self.second_int = next;
            self.rebuild();
        }
    }

    fn handle_input(&mut self) {
        // Toggle animation
        if is_key_pressed(KeyCode::A) {
            self.animate = !self.animate;
        }

        // Toggle the molecule strip overlay
        if is_key_pressed(KeyCode::M) {
            self.show_molecule = !self.show_molecule;
        }

        // Snap to previous / next special layer
        if is_key_pressed(KeyCode::LeftBracket) {
            self.snap_special(-1);
        }
        if is_key_pressed(KeyCode::Semicolon) {
            self.snap_periodic(-1);
        }
        if is_key_pressed(KeyCode::Apostrophe) {
            self.snap_periodic(1);
        }
        if is_key_pressed(KeyCode::R) {
            self.show_rotation = !self.show_rotation;
        }

        if is_key_pressed(KeyCode::RightBracket) {
            self.snap_special(1);
        }

        // Hooke potential: `=` / `-` change k, `0` switches it off.
        let dk = if is_key_pressed(KeyCode::Equal) {
            HOOKE_STEP
        } else if is_key_pressed(KeyCode::Minus) {
            -HOOKE_STEP
        } else {
            0.0
        };
        if dk != 0.0 || is_key_pressed(KeyCode::Key0) {
            let k = if dk == 0.0 { 0.0 } else { self.hooke_k + dk };
            // Snap to exactly 0 so stepping back lands on the free billiard.
            let k = if k.abs() < HOOKE_STEP / 2.0 { 0.0 } else { k };
            self.hooke_k = k.clamp(HOOKE_RANGE.0, HOOKE_RANGE.1);
            // The strip changes with k: keep s inside the new range (the
            // Hooke range is clamped by `rebuild`).
            if self.hooke_k == 0.0 && self.configs[self.idx].is_confocal {
                let range = LambdaRange::of_domain(&self.configs[self.idx].domain);
                self.second_int = range.clamp(self.second_int, self.second_int);
            }
            self.rebuild();
        }

        // Energy: `.` raises, `,` lowers 2h (lower energy: the ball crawls
        // near the walls and the zero-speed circle cuts into the table).
        let de = if is_key_pressed(KeyCode::Period) {
            ENERGY_STEP
        } else if is_key_pressed(KeyCode::Comma) {
            1.0 / ENERGY_STEP
        } else {
            1.0
        };
        if de != 1.0 && self.hooke_k != 0.0 {
            self.hooke_energy = (self.hooke_energy * de).clamp(ENERGY_RANGE.0, ENERGY_RANGE.1);
            // The strip changes shape with the energy: re-centre on it
            // (`rebuild` moves an out-of-range value to a mid-strip level).
            self.second_int = f32::MAX;
            self.rebuild();
        }

        // Toggle 3D
        if is_key_pressed(KeyCode::P) {
            self.show_3d = !self.show_3d;
            self.rebuild();
        }

        // Tab / Space: next preset
        if is_key_pressed(KeyCode::Tab) || is_key_pressed(KeyCode::Space) {
            self.idx = (self.idx + 1) % self.configs.len();
            self.second_int = 0.2;
            self.rebuild();
        }

        let preset = &self.configs[self.idx];
        let mut changed = false;

        // Keyboard: adjust second integral (↑/→ step, ↓/← step back).
        let step = if is_key_pressed(KeyCode::Up) || is_key_pressed(KeyCode::Right) {
            KEY_STEP
        } else if is_key_pressed(KeyCode::Down) || is_key_pressed(KeyCode::Left) {
            -KEY_STEP
        } else {
            0.0
        };
        if step != 0.0 {
            if preset.is_confocal {
                // Step through the special layers (walls, separatrix, focal
                // axis, molecule critical values) so none can be skipped, and
                // fall back to the fixed step when the preset has no layers.
                let dir = step.signum() as i32;
                if let Some(next) =
                    crate::molecule_view::snap_nearest(&self.markers, self.second_int, dir)
                {
                    if (next - self.second_int).abs() > 1e-6 {
                        self.second_int = next;
                        changed = true;
                    }
                } else {
                    self.second_int = LambdaRange::of_domain(&preset.domain)
                        .clamp(self.second_int + step, self.second_int);
                    changed = true;
                }
            } else {
                self.second_int = (self.second_int + step).clamp(-1.0, 1.0);
                changed = true;
            }
        }

        // Slider input
        let slider_range = match self.hooke_range() {
            Some((lo, hi)) => SecondIntegralRange::Confocal {
                ell_min: lo,
                ell_max: hi,
                hyp_min: hi,
                hyp_max: hi,
                total_range: hi - lo,
            },
            None => SecondIntegralRange::for_domain(&preset.domain, preset.is_confocal),
        };
        if let Some(new_val) =
            self.slider
                .update(self.second_int, &slider_range, preset.second_integral_label)
        {
            if (new_val - self.second_int).abs() > ui::SLIDER_JITTER {
                self.second_int = new_val;
                changed = true;
            }
        }

        if changed {
            self.rebuild();
        }
    }

    fn update_animation(&mut self) {
        if !self.animate {
            return;
        }
        let speed = ANIM_SPEED; // units per second
        let dt = get_frame_time();
        let step = speed * dt;

        if let Some((lo, hi)) = self.hooke_range() {
            let mut next = self.second_int + self.anim_dir * step;
            if next >= hi {
                next = hi;
                self.anim_dir = -1.0;
            }
            if next <= lo {
                next = lo;
                self.anim_dir = 1.0;
            }
            self.second_int = next;
        } else if self.configs[self.idx].is_confocal {
            let range = LambdaRange::of_domain(&self.configs[self.idx].domain);
            let (ell_min, ell_max, hyp_min, hyp_max) = range.animation_bounds();

            let mut next = self.second_int + self.anim_dir * step;
            // Bounce off the ends of the valid range.
            if next >= ell_max && next <= hyp_min {
                // Crossing the gap: jump to the other side.
                if self.anim_dir > 0.0 {
                    next = hyp_min;
                } else {
                    next = ell_max;
                }
            }
            if next >= hyp_max {
                next = hyp_max;
                self.anim_dir = -1.0;
            }
            if next <= ell_min {
                next = ell_min;
                self.anim_dir = 1.0;
            }
            self.second_int = next;
        } else {
            let mut next = self.second_int + self.anim_dir * step;
            if next >= 1.0 {
                next = 1.0;
                self.anim_dir = -1.0;
            }
            if next <= -1.0 {
                next = -1.0;
                self.anim_dir = 1.0;
            }
            self.second_int = next;
        }

        self.rebuild();
    }

    /// Name of the slider value: `K/2h` on a Hooke level, else the preset's.
    fn value_label(&self) -> &'static str {
        if self.view.hooke_summary.is_some() {
            "K/2h"
        } else {
            self.configs[self.idx].second_integral_label
        }
    }

    /// The Hooke status line.
    fn hooke_line(&self) -> String {
        if self.hooke_k == 0.0 {
            return "Hooke potential off  |  [=] [-] spring k".to_string();
        }
        let energy = format!("2h = {:.2} [,] [.]", self.hooke_h2());
        match &self.view.hooke_summary {
            Some(summary) => format!(
                "Hooke ½k r², k = {:+.1} [=] [-] [0]  |  {energy}  |  level: {summary}",
                self.hooke_k
            ),
            None => format!(
                "Hooke ½k r², k = {:+.1} [=] [-] [0]  |  {energy}  |  3D: free billiard",
                self.hooke_k
            ),
        }
    }

    fn draw(&mut self, w: f32, h: f32) {
        self.update_potential_image();
        let cache = &self.caches[self.idx];
        let cam = &cache.camera;
        let preset = &self.configs[self.idx];

        clear_background(render::BG);

        if self.show_3d {
            // ---- 3D phase space view ----
            self.cam3d.handle_input();
            phase3d::draw_axes(&self.cam3d, w, h, cache.domain_extent);

            // One torus scale for every 3D branch: sized by the accessible
            // region at the current Λ, then *morphed toward the degenerate
            // limit* of the level — near a critical λ the radii/gap collapse
            // continuously, so the tori shrink smoothly onto the 1D curves of
            // the degenerate layers instead of jumping (see
            // `DomainScale::morph_to_level`).
            let scale = crate::torus_render::DomainScale::of_extent(
                phase3d::accessible_region_scale(&preset.domain, self.second_int),
            );
            let scale = match crate::confocal::ConfocalStructure::of_domain(&preset.domain) {
                // The morph follows the free caustic; a Hooke level has its own.
                // A Hooke level thins its tubes toward the strip's degenerate
                // levels (`hooke_level::collapse`), like `morph_to_level`.
                _ if self.view.hooke_summary.is_some() => {
                    let mut sc = crate::torus_render::DomainScale::of_extent(1.0);
                    sc.r_minor *= crate::hooke_level::collapse(&self.markers, self.second_int).0;
                    sc
                }
                Some(s) => scale.morph_to_level(&s, self.second_int),
                None => scale,
            };

            // Pseudo-integrable table (the L): draw the flat surface (torus for
            // torus levels, unfolded cross for genus-2).  Otherwise fall back to
            // the cached torus render.
            if !self.view.curve1d.is_empty() {
                // Degenerate layer: closed 1D curves (circles / figure-eight)
                // embedded at the fully-collapsed limit of the same morphed
                // scale/offset the regular torus render uses.
                phase3d::draw_curve1d(&self.view.curve1d, &scale, &self.cam3d, w, h);
            } else if let Some(geo) = &self.view.hooke_flat_geo {
                // Hooke level on an in-quadrant table: the same flat-surface
                // renderer, fed with Hooke flat coordinates.
                let collapse = crate::hooke_level::collapse(&self.markers, self.second_int).0;
                let morph = crate::hooke_level::flat_morph(geo, collapse);
                let flat_ctx = crate::pseudo::FlatDrawContext {
                    cam: &self.cam3d,
                    win_w: w,
                    win_h: h,
                    geo,
                    morph: &morph,
                };
                self.flat_render.draw(
                    &self.view.flat_trajectories,
                    &self.view.flat_highlights,
                    &self.view.flat_boundary,
                    &flat_ctx,
                );
            } else if let Some(level) = &self.view.flat_level {
                // Unified morph embedding: geometry from the classified level,
                // morph state from the current Λ (recomputed per frame, like
                // the morphed `DomainScale` above), so sweeping Λ pinches the
                // handle / collapses the tube continuously across the
                // molecule's critical values.
                let cf = crate::torus::ConfocalParams::standard();
                let geo = crate::pseudo::level_geometry(level);
                let morph = match crate::table::Table::from_domain(&preset.domain, &cf) {
                    Some(tab) => crate::pseudo::flat_morph(&geo, &tab, &cf, self.second_int),
                    None => crate::pseudo::FlatMorph {
                        handle_t: 1.0,
                        tube_collapse: 1.0,
                    },
                };
                // Cached render-to-texture, same as the smooth torus path
                // (`TorusRender`): re-rasterizes only on camera move or
                // geometry/morph change, otherwise blits.  Highlights (red
                // example trajectories) are drawn uncached on top each frame.
                let flat_ctx = crate::pseudo::FlatDrawContext {
                    cam: &self.cam3d,
                    win_w: w,
                    win_h: h,
                    geo: &geo,
                    morph: &morph,
                };
                self.flat_render.draw(
                    &self.view.flat_trajectories,
                    &self.view.flat_highlights,
                    &self.view.flat_boundary,
                    &flat_ctx,
                );
            } else {
                // Dense points fill the 2D Liouville torus surface.  Rasterized
                // into an offscreen target and blitted; re-rasterized only when
                // the camera or geometry changes.  The torus size is driven by
                // how much of the domain the trajectory is allowed to reach
                // at the current Λ (see `accessible_region_scale`), so as Λ is
                // animated the torus grows/shrinks with the accessible region.
                // The billiard's boundary (walls + caustic) is drawn on the
                // surface in distinct colours.
                let ctx = crate::torus_render::DrawContext {
                    cam: &self.cam3d,
                    win_w: w,
                    win_h: h,
                    scale: &scale,
                };
                self.torus_render.draw_scaled(
                    &self.view.phase_trajectories,
                    &self.view.torus_highlights,
                    &self.view.boundary_preimage,
                    &ctx,
                );
            }

            let info =
                format!(
                "{}  |  {} = {:.3}  |  {} trajs  |  [P] 2D  |  [A] anim {}  |  right-drag orbit",
                preset.label,
                self.value_label(),
                self.second_int,
                self.view.flat_trajectories.len().max(self.view.phase_trajectories.len()),
                if self.animate { "on" } else { "off" },
            );
            draw_text(&info, 12.0, 28.0, 18.0, color_u8!(200, 200, 220, 220));
            if self.hooke_k != 0.0 {
                draw_text(&self.hooke_line()[..], 12.0, 50.0, 18.0, color_u8!(200, 200, 220, 220));
                // Higher-genus surfaces have no torus angles: say so.
                if let Some(summary) = &self.view.hooke_summary {
                    if self.view.phase_trajectories.is_empty() && self.view.hooke_flat_geo.is_none() {
                        let msg = format!("{summary}: not a torus, no 3D picture");
                        let tw = measure_text(&msg, None, 20, 1.0).width;
                        draw_text(&msg, (w - tw) * 0.5, h * 0.5, 20.0, color_u8!(255, 160, 80, 230));
                    }
                }
            }
            draw_text(
                "3D phase space: (x, y, θ/π)  —  Liouville torus at fixed second integral",
                12.0,
                h - 12.0,
                14.0,
                color_u8!(150, 150, 170, 140),
            );
        } else {
            // ---- 2D billiard view ----
            let hooke_on = self.hooke_k != 0.0;
            let hooke_h2 = self.hooke_h2();
            if hooke_on {
                if let Some(img) = &self.potential_img {
                    img.draw(cam, w, h);
                }
            }
            render::draw_boundary(cache, w, h);

            if self.view.hooke_summary.is_some() {
                for &mu in &self.view.hooke_caustics {
                    render::draw_caustic(ConfocalParams::standard(), mu, &preset.domain, cam, w, h);
                }
            } else if preset.is_confocal {
                render::draw_caustic(
                    ConfocalParams::standard(),
                    self.second_int,
                    &preset.domain,
                    cam,
                    w,
                    h,
                );
            } else {
                // Draw the starting direction arrow
                let angle = self.second_int * std::f32::consts::PI;
                render::draw_start_arrow(preset.start_center, angle, cam, w, h);
            }

            for traj in &self.view.trajectories {
                if hooke_on {
                    crate::potential_view::draw_trajectory_speed(
                        traj,
                        self.hooke_k,
                        hooke_h2,
                        self.hooke_vrange,
                        cam,
                        w,
                        h,
                    );
                } else {
                    render::draw_trajectory(traj, cam, w, h);
                }
            }
            if hooke_on {
                crate::potential_view::draw_zero_speed_circle(self.hooke_k, hooke_h2, cam, w, h);
            }
            // Highlight one short (few-bounce) red trajectory per torus so one
            // can see exactly where each torus's orbit lives on the billiard.
            let regime = crate::confocal::ConfocalStructure::of_domain(&preset.domain)
                .map(|s| s.regime(self.second_int))
                .unwrap_or(crate::confocal::TorusRegime::Single);
            // With a Hooke potential the start points are already one per surface.
            let picks = if self.view.hooke_summary.is_some() {
                (0..self.view.start_points.len()).collect()
            } else {
                render::one_per_torus(&self.view.start_points, regime)
            };
            // On a periodic level the red orbit is one full period.
            let red_bounces = crate::rotation::at(self.periodic_levels(), self.second_int)
                .map_or(4, |l| l.bounces as usize);
            for &i in &picks {
                // A closed orbit that never reaches a wall is one flight: red
                // would cover it (and its speed colours) completely.
                if hooke_on && self.view.trajectories[i].len() <= 4 {
                    continue;
                }
                render::draw_trajectory_red(&self.view.trajectories[i], red_bounces, cam, w, h);
            }
            for &(p, _) in &self.view.start_points {
                render::draw_start_marker(p, cam, w, h);
            }

            let total: usize = self.view.trajectories.iter().map(|t| t.len()).sum();
            let info = format!(
                "{}  |  {} = {:.3}  |  {} trajs, {} bounces  |  {} bounce/torus red  |  ↑↓  |  [A] anim {}  |  [P] 3D  |  Tab next",
                preset.label, self.value_label(), self.second_int, self.view.start_points.len(), total, red_bounces,
                if self.animate { "on" } else { "off" },
            );
            draw_text(&info, 12.0, 28.0, 18.0, color_u8!(200, 200, 220, 220));
            let hooke = self.hooke_line();
            draw_text(&hooke, 12.0, 50.0, 18.0, color_u8!(200, 200, 220, 220));
            if hooke_on {
                crate::potential_view::draw_legend(12.0, 60.0);
            }

            // Molecule strip: the Reeb graph over λ, with a marker per special
            // layer and a cursor at the current Λ.  `[` / `]` snap Λ to the
            // previous / next special layer, so every one is reachable.
            if self.show_molecule && preset.is_confocal {
                let n = crate::molecule_view::draw_strip(
                    &self.markers,
                    self.second_int,
                    self.value_label(),
                    w * 0.1,
                    h * 0.82,
                    w * 0.8,
                );
                draw_text(
                    &format!("{n} special layers  |  [ ] snap  |  [M] hide"),
                    w * 0.1,
                    h * 0.82 + 30.0,
                    14.0,
                    color_u8!(150, 150, 190, 200),
                );
            }

            if self.hooke_k != 0.0 {
                let text = if preset.is_confocal {
                    "H = ½|v|² + ½k r²  |  K = b·vx² + a·vy² − L² + k(b x² + a y²)  |  caustics: roots of K − 2Hλ − k(a−λ)(b−λ)"
                } else {
                    "H = ½|v|² + ½k r²  |  only on axis-aligned walls: ½vx² + ½k x² and ½vy² + ½k y² conserved"
                };
                draw_text(text, 12.0, h - 12.0, 14.0, color_u8!(150, 150, 170, 140));
            } else if preset.is_confocal {
                draw_text(
                    "H = ½|v|²  |  Λ = vx²/a + vy²/b − (x·vy − y·vx)²/(ab)  |  v ⊥ ∇Q_Λ",
                    12.0,
                    h - 12.0,
                    14.0,
                    color_u8!(150, 150, 170, 140),
                );
            } else {
                draw_text(
                    "H = ½|v|²  |  second integral = velocity angle θ = atan2(vy, vx)",
                    12.0,
                    h - 12.0,
                    14.0,
                    color_u8!(150, 150, 170, 140),
                );
            }
        }
    }

    /// The rotation axis at the right edge, in both views. A click on a tick
    /// moves Λ onto that periodic level.
    fn draw_rotation_axis(&mut self, w: f32, h: f32) {
        if !self.show_rotation || self.periodic_levels().is_empty() {
            return;
        }
        let Some(s) = crate::confocal::ConfocalStructure::of_domain(&self.configs[self.idx].domain) else {
            return;
        };
        let levels = self.periodic_levels();
        let current = crate::rotation::rotation(&s, self.second_int as f64);
        let on_level = crate::rotation::at(levels, self.second_int);
        let lay = crate::rotation_view::AxisLayout {
            x: w - 70.0,
            top: h * 0.17,
            bottom: h * 0.66,
        };
        if let Some(lam) = crate::rotation_view::draw_axis(levels, current, on_level, self.second_int, &lay) {
            self.second_int = lam;
            self.rebuild();
        }
    }

    /// Run the main loop until the window closes (or `--burn` exhausts).
    pub async fn run(mut self) {
        self.parse_burn();

        loop {
            let (w, h) = (screen_width(), screen_height());

            // Position slider
            self.slider.x = w * 0.15;
            self.slider.y = h - 50.0;
            self.slider.width = w * 0.7;

            self.handle_input();
            self.update_animation();
            self.draw(w, h);
            self.draw_rotation_axis(w, h);

            next_frame().await;

            if let Some(n) = self.burn_frames {
                if n <= 1 {
                    break;
                }
                self.burn_frames = Some(n - 1);
            }
        }
    }
}
