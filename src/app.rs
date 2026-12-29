//! The app: input → state → draw loop.
//!
//! Extracted from the old `main.rs` monolith.  `main.rs` is now a thin shell
//! that constructs an [`App`] and runs it; the loop state, the rebuild-on-change
//! [`ViewState`], and the input/animation/draw logic all live here.

use crate::confocal::{ConfocalStructure, TorusRegime};
use crate::second_integral::{LambdaRange, SecondIntegralRange};
use crate::torus::ConfocalParams;
use crate::torus_render::DomainScale;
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

// Energy scale factor per `,` / `.` press, and its range (1 = default `2h`).
const ENERGY_STEP: f32 = 1.25;
const ENERGY_RANGE: (f32, f32) = (0.05, 4.0);

// ----------------------------------------------------------------
// Rebuildable derived-view state
// ----------------------------------------------------------------

/// The 3D phase-space scene for the current level, mutually exclusive by mode.
enum Scene3D {
    None,
    /// Degenerate critical layer: closed 1D curves (circles / figure-eight)
    /// embedded at the collapsed limit of the morphed torus scale.
    Curve1D {
        circles: Vec<Vec<phase3d::PhasePoint>>,
        scale: DomainScale,
    },
    /// Pseudo-integrable table (L/T/Z) or in-quadrant Hooke level: flat surface
    /// rendered via the unified morph embedding.
    Flat {
        trajectories: Vec<Vec<crate::pseudo::FlatPhasePoint>>,
        highlights: Vec<Vec<crate::pseudo::FlatPhasePoint>>,
        boundary: Vec<(crate::pseudo::FlatPhasePoint, bool)>,
        geo: crate::pseudo::LevelGeometry,
        morph: crate::pseudo::FlatMorph,
    },
    /// Generic integrable level (or polyline raw-angle embedding): 2D Liouville
    /// torus surface with red highlights and boundary preimage.
    Torus {
        trajectories: Vec<Vec<phase3d::PhasePoint>>,
        highlights: Vec<Vec<phase3d::PhasePoint>>,
        boundary: Vec<(phase3d::PhasePoint, bool)>,
        scale: DomainScale,
    },
}

impl Scene3D {
    fn trajectory_count(&self) -> usize {
        match self {
            Self::None => 0,
            Self::Curve1D { circles, .. } => circles.len(),
            Self::Flat { trajectories, .. } => trajectories.len(),
            Self::Torus { trajectories, .. } => trajectories.len(),
        }
    }

    fn is_empty_surface(&self) -> bool {
        match self {
            Self::None => true,
            Self::Curve1D { circles, .. } => circles.is_empty(),
            Self::Flat { .. } => false,
            Self::Torus { trajectories, .. } => trajectories.is_empty(),
        }
    }
}

/// Parameters for [`ViewState::rebuild`].
struct RebuildParams {
    second_int: f32,
    show_3d: bool,
    hooke_k: f32,
    hooke_h2: f64,
    /// `(factor, nearest_crit)` from [`crate::hooke_level::collapse`] when Hooke
    /// mode is active on a confocal table.
    hooke_collapse: Option<(f32, Option<f32>)>,
}

/// Everything that must be recomputed together whenever the domain, the second
/// integral, or the 3D toggle changes. Grouping them into one type makes the
/// "rebuild on change" invariant explicit instead of a copy-paste repeated at
/// every input handler.
struct ViewState {
    /// Start points used to draw the 2D billiard trajectories.
    start_points: Vec<(Vec2, Vec2)>,
    /// 2D billiard trajectories: one polyline per flight between bounces
    /// (two points for a straight flight, a sampled arc with a Hooke potential).
    trajectories: Vec<Vec<Vec<Vec2>>>,
    /// Cached torus regime for the 2D per-torus highlight picker.
    regime: TorusRegime,
    /// Current 3D scene (only populated when `show_3d` is true).
    scene_3d: Scene3D,
    /// With a Hooke potential on a confocal table: the level's surfaces
    /// (`"2 tori"`, `"genus-2 surface"`), and its caustics `Φ(μ) = 0`.
    hooke_summary: Option<String>,
    hooke_caustics: Vec<f32>,
}

impl ViewState {
    fn empty() -> Self {
        Self {
            start_points: Vec::new(),
            trajectories: Vec::new(),
            regime: TorusRegime::Single,
            scene_3d: Scene3D::None,
            hooke_summary: None,
            hooke_caustics: Vec::new(),
        }
    }

    /// Recompute the 2D trajectories and (if enabled) the 3D scene for `preset`.
    fn rebuild(&mut self, preset: &presets::Preset, domain_extent: f32, params: RebuildParams) {
        let domain = &preset.domain;
        let second_int = params.second_int;
        let hooke_k = params.hooke_k;
        let hooke_h2 = params.hooke_h2;
        let structure = if preset.is_confocal {
            ConfocalStructure::of_domain(domain)
        } else {
            None
        };
        self.regime = structure
            .as_ref()
            .map(|s| s.regime(second_int))
            .unwrap_or(TorusRegime::Single);

        // Hooke potential on a confocal table: start points, tori and the
        // level's surfaces come from the Hooke level `s = K/2h`
        // (`hooke_level`), not from the free caustic.
        let hooke_chart = if hooke_k != 0.0 && preset.is_confocal {
            crate::hooke_level::Chart::of_domain(domain)
        } else {
            None
        };
        let hooke_collapse_to = params.hooke_collapse.and_then(|(_, nearest)| nearest);
        let hooke_view = hooke_chart.as_ref().map(|c| {
            crate::hooke_level::HookeView::build(
                domain,
                c,
                hooke_k,
                hooke_h2,
                second_int,
                params.show_3d,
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
        // 2D view still has start points.
        let start_points = if let Some(v) = &hooke_view {
            v.starts.clone()
        } else if let Some(s) = &structure {
            crate::confocal::critical_caustic_starts(s, domain, second_int, 64).unwrap_or_else(
                || crate::get_start_points(second_int, domain, true, preset.start_center),
            )
        } else {
            crate::get_start_points(second_int, domain, preset.is_confocal, preset.start_center)
        };
        self.start_points = start_points.clone();
        self.trajectories = start_points
            .iter()
            .map(|&(p, v)| {
                if hooke_k == 0.0 {
                    return domain
                        .trace(p, v, 300)
                        .into_iter()
                        .map(|(a, b)| vec![a, b])
                        .collect();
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

        if !params.show_3d {
            self.scene_3d = Scene3D::None;
            return;
        }

        if let Some(v) = hooke_view {
            let collapse_factor = params.hooke_collapse.map_or(1.0, |(f, _)| f);
            self.scene_3d = if let Some(f) = v.flat {
                let morph = crate::hooke_level::flat_morph(&f.geo, collapse_factor);
                Scene3D::Flat {
                    trajectories: f.trajectories,
                    highlights: f.highlights,
                    boundary: f.boundary,
                    geo: f.geo,
                    morph,
                }
            } else {
                let mut scale = DomainScale::of_extent(1.0);
                scale.r_minor *= collapse_factor;
                Scene3D::Torus {
                    trajectories: v.trajectories,
                    highlights: v.highlights,
                    boundary: v.boundary,
                    scale,
                }
            };
            return;
        }

        // Compute the free-billiard torus scale once per rebuild (not per frame).
        let base_scale = DomainScale::of_extent(phase3d::accessible_region_scale(
            domain,
            second_int,
            domain_extent,
        ));
        let torus_scale = match &structure {
            Some(s) => base_scale.morph_to_level(s, second_int),
            None => base_scale,
        };

        if preset.is_confocal {
            let config = crate::manifold::SampleConfig::default();
            self.scene_3d = match crate::manifold::build_manifold(domain, second_int, &config) {
                crate::manifold::Manifold::Curve1D { circles, .. } => Scene3D::Curve1D {
                    circles,
                    scale: torus_scale,
                },

                crate::manifold::Manifold::FlatSurface {
                    trajectories,
                    level,
                    ..
                } => {
                    let highlights = start_points
                        .iter()
                        .map(|&(p, v)| {
                            crate::pseudo::sample_flat_trajectory(domain, p, v, 4, 8, &level)
                        })
                        .filter(|t| !t.is_empty())
                        .collect();
                    let boundary = crate::pseudo::sample_flat_boundary(domain, second_int, &level);
                    let cf = ConfocalParams::standard();
                    let geo = crate::pseudo::level_geometry(&level);
                    let morph = match crate::table::Table::from_domain(domain, &cf) {
                        Some(tab) => crate::pseudo::flat_morph(&geo, &tab, &cf, second_int),
                        None => crate::pseudo::FlatMorph {
                            handle_t: 1.0,
                            tube_collapse: 1.0,
                        },
                    };
                    Scene3D::Flat {
                        trajectories,
                        highlights,
                        boundary,
                        geo,
                        morph,
                    }
                }

                crate::manifold::Manifold::Torus2D { trajectories } => {
                    let bounds = structure.map(|s| s.torus_bounds()).unwrap_or((0.0, None));
                    let highlights = start_points
                        .iter()
                        .map(|&(p, v)| {
                            phase3d::sample_trajectory_phase_dense(domain, p, v, 4, 8, bounds)
                        })
                        .filter(|t| !t.is_empty())
                        .collect();
                    let boundary = phase3d::boundary_preimage_points(domain, second_int, bounds);
                    Scene3D::Torus {
                        trajectories,
                        highlights,
                        boundary,
                        scale: torus_scale,
                    }
                }

                crate::manifold::Manifold::Empty => Scene3D::None,
            };
        } else {
            // Polyline domain: raw (position-angle, velocity-angle) embedding.
            let dense_starts =
                crate::get_start_points(second_int, domain, false, preset.start_center);
            let trajectories = dense_starts
                .iter()
                .map(|&(p, v)| phase3d::sample_trajectory_phase_raw(domain, p, v, 200, 8))
                .collect();
            let highlights = start_points
                .iter()
                .map(|&(p, v)| phase3d::sample_trajectory_phase_raw(domain, p, v, 4, 8))
                .filter(|t| !t.is_empty())
                .collect();
            self.scene_3d = Scene3D::Torus {
                trajectories,
                highlights,
                boundary: Vec::new(),
                scale: torus_scale,
            };
        }
    }
}

/// Step `val` by `dir * step` and bounce off `[lo, hi]`.
fn bounce_step(val: f32, mut dir: f32, step: f32, lo: f32, hi: f32) -> (f32, f32) {
    let mut next = val + dir * step;
    if next >= hi {
        next = hi;
        dir = -1.0;
    }
    if next <= lo {
        next = lo;
        dir = 1.0;
    }
    (next, dir)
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
}

impl Default for App {
    fn default() -> Self {
        Self::new()
    }
}

impl App {
    pub fn new() -> Self {
        let configs = presets::all_presets();
        let caches: Vec<render::CachedDomain> = configs
            .iter()
            .map(|p| render::CachedDomain::new(&p.domain))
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
        };
        app.rebuild();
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
            if self.second_int < lo || self.second_int > hi {
                self.recenter_hooke(lo, hi);
            }
        }
        let hooke_h2 = self.hooke_h2();
        let hooke_collapse = self
            .hooke_range()
            .map(|_| crate::hooke_level::collapse(&self.markers, self.second_int));
        let preset = &self.configs[self.idx];
        let domain_extent = self.caches[self.idx].domain_extent;
        self.view.rebuild(
            preset,
            domain_extent,
            RebuildParams {
                second_int: self.second_int,
                show_3d: self.show_3d,
                hooke_k: self.hooke_k,
                hooke_h2,
                hooke_collapse,
            },
        );
    }

    /// Jump `second_int` to a regular level near the middle of `[lo, hi]`.
    fn recenter_hooke(&mut self, lo: f32, hi: f32) {
        let mid = 0.5 * (lo + hi);
        self.second_int = self
            .markers
            .iter()
            .filter(|m| m.label == "regular")
            .map(|m| m.lam)
            .min_by(|a, b| (a - mid).abs().total_cmp(&(b - mid).abs()))
            .unwrap_or(mid);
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
        if self
            .potential_img
            .as_ref()
            .is_some_and(|p| p.matches(self.idx, self.hooke_k, h2))
        {
            return;
        }
        let domain = &self.configs[self.idx].domain;
        let img = crate::potential_view::PotentialImage::new(domain, self.idx, self.hooke_k, h2);
        self.hooke_vrange = img.vrange();
        self.potential_img = Some(img);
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

    fn slider_range(&self) -> SecondIntegralRange {
        match self.hooke_range() {
            Some((min, max)) => SecondIntegralRange::Hooke { min, max },
            None => {
                let preset = &self.configs[self.idx];
                SecondIntegralRange::for_domain(&preset.domain, preset.is_confocal)
            }
        }
    }

    /// Snap the second integral to the previous / next special layer.
    fn snap_special(&mut self, dir: i32) {
        if let Some(next) = crate::molecule_view::snap_nearest(&self.markers, self.second_int, dir)
        {
            self.second_int = next;
            self.rebuild();
        }
    }

    fn handle_hooke_keys(&mut self) {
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
            if self.hooke_k == 0.0 && self.configs[self.idx].is_confocal {
                let range = LambdaRange::of_domain(&self.configs[self.idx].domain);
                self.second_int = range.clamp(self.second_int, self.second_int);
            }
            self.rebuild();
        }

        // Energy: `.` raises, `,` lowers 2h.
        let de = if is_key_pressed(KeyCode::Period) {
            ENERGY_STEP
        } else if is_key_pressed(KeyCode::Comma) {
            1.0 / ENERGY_STEP
        } else {
            1.0
        };
        if de != 1.0 && self.hooke_k != 0.0 {
            self.hooke_energy = (self.hooke_energy * de).clamp(ENERGY_RANGE.0, ENERGY_RANGE.1);
            self.rebuild_markers();
            if let Some((lo, hi)) = self.hooke_range() {
                self.recenter_hooke(lo, hi);
            }
            self.rebuild();
        }
    }

    fn handle_nav_keys(&mut self) -> bool {
        if is_key_pressed(KeyCode::A) {
            self.animate = !self.animate;
        }
        if is_key_pressed(KeyCode::M) {
            self.show_molecule = !self.show_molecule;
        }
        if is_key_pressed(KeyCode::LeftBracket) {
            self.snap_special(-1);
        }
        if is_key_pressed(KeyCode::RightBracket) {
            self.snap_special(1);
        }
        if is_key_pressed(KeyCode::P) {
            self.show_3d = !self.show_3d;
            self.rebuild();
        }
        if is_key_pressed(KeyCode::Tab) || is_key_pressed(KeyCode::Space) {
            self.idx = (self.idx + 1) % self.configs.len();
            self.second_int = 0.2;
            self.rebuild();
        }

        let step = if is_key_pressed(KeyCode::Up) || is_key_pressed(KeyCode::Right) {
            KEY_STEP
        } else if is_key_pressed(KeyCode::Down) || is_key_pressed(KeyCode::Left) {
            -KEY_STEP
        } else {
            0.0
        };
        if step == 0.0 {
            return false;
        }

        let preset = &self.configs[self.idx];
        if preset.is_confocal {
            let dir = step.signum() as i32;
            if let Some(next) =
                crate::molecule_view::snap_nearest(&self.markers, self.second_int, dir)
            {
                if (next - self.second_int).abs() > 1e-6 {
                    self.second_int = next;
                    return true;
                }
                return false;
            }
            self.second_int = LambdaRange::of_domain(&preset.domain)
                .clamp(self.second_int + step, self.second_int);
            true
        } else {
            self.second_int = (self.second_int + step).clamp(-1.0, 1.0);
            true
        }
    }

    fn handle_input(&mut self) {
        self.handle_hooke_keys();
        let mut changed = self.handle_nav_keys();

        let slider_range = self.slider_range();
        if let Some(new_val) = self.slider.handle_input(self.second_int, &slider_range) {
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
        let step = ANIM_SPEED * get_frame_time();

        if let Some((lo, hi)) = self.hooke_range() {
            (self.second_int, self.anim_dir) = bounce_step(self.second_int, self.anim_dir, step, lo, hi);
        } else if self.configs[self.idx].is_confocal {
            let range = LambdaRange::of_domain(&self.configs[self.idx].domain);
            let (ell_min, ell_max, hyp_min, hyp_max) = range.animation_bounds();
            let (mut next, dir) = bounce_step(self.second_int, self.anim_dir, step, ell_min, hyp_max);
            if next >= ell_max && next <= hyp_min {
                next = if dir > 0.0 { hyp_min } else { ell_max };
            }
            self.second_int = next;
            self.anim_dir = dir;
        } else {
            (self.second_int, self.anim_dir) =
                bounce_step(self.second_int, self.anim_dir, step, -1.0, 1.0);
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

    fn draw_3d(&mut self, w: f32, h: f32) {
        let cache = &self.caches[self.idx];
        let preset = &self.configs[self.idx];

        self.cam3d.handle_input();
        phase3d::draw_axes(&self.cam3d, w, h, cache.domain_extent);

        match &self.view.scene_3d {
            Scene3D::None => {}
            Scene3D::Curve1D { circles, scale } => {
                phase3d::draw_curve1d(circles, scale, &self.cam3d, w, h);
            }
            Scene3D::Flat {
                trajectories,
                highlights,
                boundary,
                geo,
                morph,
            } => {
                let flat_ctx = crate::pseudo::FlatDrawContext {
                    cam: &self.cam3d,
                    win_w: w,
                    win_h: h,
                    geo,
                    morph,
                };
                self.flat_render
                    .draw(trajectories, highlights, boundary, &flat_ctx);
            }
            Scene3D::Torus {
                trajectories,
                highlights,
                boundary,
                scale,
            } => {
                let ctx = crate::torus_render::DrawContext {
                    cam: &self.cam3d,
                    win_w: w,
                    win_h: h,
                    scale,
                };
                self.torus_render
                    .draw_scaled(trajectories, highlights, boundary, &ctx);
            }
        }

        let info = format!(
            "{}  |  {} = {:.3}  |  {} trajs  |  [P] 2D  |  [A] anim {}  |  right-drag orbit",
            preset.label,
            self.value_label(),
            self.second_int,
            self.view.scene_3d.trajectory_count(),
            if self.animate { "on" } else { "off" },
        );
        draw_text(&info, 12.0, 28.0, 18.0, color_u8!(200, 200, 220, 220));
        if self.hooke_k != 0.0 {
            draw_text(
                &self.hooke_line(),
                12.0,
                50.0,
                18.0,
                color_u8!(200, 200, 220, 220),
            );
            // Higher-genus surfaces have no torus angles: say so.
            if let Some(summary) = &self.view.hooke_summary {
                if self.view.scene_3d.is_empty_surface() {
                    let msg = format!("{summary}: not a torus, no 3D picture");
                    let tw = measure_text(&msg, None, 20, 1.0).width;
                    draw_text(
                        &msg,
                        (w - tw) * 0.5,
                        h * 0.5,
                        20.0,
                        color_u8!(255, 160, 80, 230),
                    );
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
    }

    fn draw_2d(&self, w: f32, h: f32) {
        let cache = &self.caches[self.idx];
        let cam = &cache.camera;
        let preset = &self.configs[self.idx];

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
        // Highlight one short (few-bounce) red trajectory per torus.
        let picks = if self.view.hooke_summary.is_some() {
            (0..self.view.start_points.len()).collect()
        } else {
            render::one_per_torus(&self.view.start_points, self.view.regime)
        };
        for &i in &picks {
            if hooke_on && self.view.trajectories[i].len() <= 4 {
                continue;
            }
            render::draw_trajectory_red(&self.view.trajectories[i], 4, cam, w, h);
        }
        for &(p, _) in &self.view.start_points {
            render::draw_start_marker(p, cam, w, h);
        }

        let total: usize = self.view.trajectories.iter().map(|t| t.len()).sum();
        let info = format!(
            "{}  |  {} = {:.3}  |  {} trajs, {} bounces  |  4 bounce/torus red  |  ↑↓  |  [A] anim {}  |  [P] 3D  |  Tab next",
            preset.label,
            self.value_label(),
            self.second_int,
            self.view.start_points.len(),
            total,
            if self.animate { "on" } else { "off" },
        );
        draw_text(&info, 12.0, 28.0, 18.0, color_u8!(200, 200, 220, 220));
        let hooke = self.hooke_line();
        draw_text(&hooke, 12.0, 50.0, 18.0, color_u8!(200, 200, 220, 220));
        if hooke_on {
            crate::potential_view::draw_legend(12.0, 60.0);
        }

        if self.show_molecule && preset.is_confocal {
            let n = crate::molecule_view::draw_strip(
                &self.markers,
                self.second_int,
                self.value_label(),
                w * 0.1,
                h * 0.82,
                w * 0.8,
            );
            let strip_info = format!("{n} special layers  |  [ ] snap  |  [M] hide");
            draw_text(
                &strip_info,
                w * 0.1,
                h * 0.82 + 30.0,
                14.0,
                color_u8!(150, 150, 190, 200),
            );
        }

        let footer = if self.hooke_k != 0.0 {
            if preset.is_confocal {
                "H = ½|v|² + ½k r²  |  K = b·vx² + a·vy² − L² + k(b x² + a y²)  |  caustics: roots of K − 2Hλ − k(a−λ)(b−λ)"
            } else {
                "H = ½|v|² + ½k r²  |  only on axis-aligned walls: ½vx² + ½k x² and ½vy² + ½k y² conserved"
            }
        } else if preset.is_confocal {
            "H = ½|v|²  |  Λ = vx²/a + vy²/b − (x·vy − y·vx)²/(ab)  |  v ⊥ ∇Q_Λ"
        } else {
            "H = ½|v|²  |  second integral = velocity angle θ = atan2(vy, vx)"
        };
        draw_text(footer, 12.0, h - 12.0, 14.0, color_u8!(150, 150, 170, 140));
    }

    fn draw(&mut self, w: f32, h: f32) {
        self.update_potential_image();
        clear_background(render::BG);

        if self.show_3d {
            self.draw_3d(w, h);
        } else {
            self.draw_2d(w, h);
        }

        let slider_range = self.slider_range();
        self.slider
            .draw(self.second_int, &slider_range, self.value_label());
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
