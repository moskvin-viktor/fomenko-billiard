# BilliardSpec — Lean specification of the billiard mathematics

Machine-checked statements of the mathematics in [`docs/math/`](../docs/math/README.md),
over ℝ with Mathlib. Every theorem has a matching test in
[`tests/lean_spec.rs`](../tests/lean_spec.rs) that checks the real Rust code
obeys the same statement (on pseudo-random inputs in `f32`, or — for the genus —
against vectors the Lean code computes).

## Confocal geometry (`BilliardSpec/Confocal.lean`)

| Lean theorem | Meaning | Rust code | Rust test (`confocal_spec::`) |
|---|---|---|---|
| `Q_along_ray` | `Q(p + t·d) = qa t² + qb t + qc` | `ConfocalQuadric::intersect_roots` | `q_along_ray_roots_lie_on_quadric` |
| `corner_exists`, `corner_on_both` | an ellipse and a hyperbola meet; Cramer corners lie on both | `ConfocalQuadric::intersections` | `corners_lie_on_both_quadrics` |
| `caustic_tangent_orth` | `(−(a−Λ)y, (b−Λ)x) ⟂ ∇Q_Λ` | `ConfocalQuadric::velocity_from_caustic` | `caustic_velocity_is_tangent` |
| `Q_eq_neg_charPoly`, `charPoly_factor`, `interlacing` | confocal coordinates are the roots of the characteristic polynomial; `λ₁ ≤ b ≤ λ₂ ≤ a` | `torus::confocal::confocal` | `confocal_coordinates_are_interlaced_roots` |

## Integrals of motion (`BilliardSpec/Integral.lean`)

| Lean theorem | Meaning | Rust code | Rust test (`integral_spec::`) |
|---|---|---|---|
| `caustic_rust_form`, `caustic_scale` | `Λ = F/|v|²` equals the unit-speed form `b − L² + (a−b)v_y²` | `torus::confocal::caustic` | `rust_caustic_is_spec_caustic` |
| `doc_formula_eq` | the old doc formula `v_x²/a + v_y²/b − L²/(ab)` is `F/(ab)`, not `Λ` | (docs) | `doc_formula_is_f_over_ab` |
| `energy_reflect`, `F_reflect_identity`, `F_reflect`, `caustic_reflect` | reflecting off **any** quadric of the family preserves `|v|` and `Λ` | `ConfocalQuadric::reflect` | `reflection_preserves_integrals` |
| `ray_discriminant`, `tangent_iff` | a segment touches `Q_μ` iff `μ = Λ` | `intersect_roots` discriminant | `segments_are_tangent_to_caustic` |
| `F_flight`, `integrals_conserved`, `caustic_conserved` | `|v|` and `Λ` are constant along any run of bounces | `Domain::trace` | `trace_conserves_caustic_on_every_confocal_preset`, `long_ellipse_trace_conserves_energy_and_caustic` |

The key identity (found with sympy, proved by `ring`):

```
F(p, v') − F(p, v) = 64·xy(a−b)·A·B·Q_λ(p) / |∇Q_λ(p)|⁴
```

so reflection at a point *on* `Q_λ = 0` leaves `F` unchanged.

## Chart ↔ grid model (`BilliardSpec/Chart.lean`)

Why the four-sheet grid model of `Genus.lean` is the right one for confocal tables.

| Lean theorem | Meaning | Rust code | Rust test (`chart_spec::`) |
|---|---|---|---|
| `vieta_of_on_both`, `confocal_orthogonal` | confocal quadrics cross at right angles | `quadratic::ConfocalQuadric::grad` | `confocal_quadrics_cross_at_right_angles` |
| `reflect_chart` | a wall `λᵢ = const` flips `λ̇ᵢ`, keeps `λ̇ⱼ` — the sheet gluing | `ConfocalQuadric::reflect`, `torus::lam_dots` | `wall_reflection_flips_one_chart_velocity` |
| `lamDot`, `G_sq_identity`, `chart_speed_sq` | `λ̇ᵢ = 2Gᵢ/(λᵢ−λⱼ)`, `λ̇ᵢ²(λ₁−λ₂)² = 4P(λᵢ)\|v\|²` | `torus::lam_dots` | `lam_dots_obey_chart_speed_law` |
| `accessible_elliptic`, `accessible_hyperbolic`, `turning_at_caustic` | accessible region `λ₁ ≤ Λ` / `λ₂ ≥ Λ`; caustic is a turning point | `molecule::accessible_grid` | `trace_stays_in_accessible_region` |
| `fiber_signs`, `velocity_determined` | exactly four velocities over a chart point, one per `(sign G₁, sign G₂)` | `level::fibre` | `four_velocities_per_point` |
| `fold_b`, `fold_a` | the chart is 2:1 across the axes (`λ₁ = b`, `λ₂ = a`) | `table::Quadrant` | — |

## The four sheets are the level set (`BilliardSpec/Sheets.lean`)

Explicit sheet map `Φ(λ₁, λ₂, σ₁, σ₂) = (x, y, σ₁√P(λ₁)·g₁/|g₁|² + σ₂√P(λ₂)·g₂/|g₂|²)`.

| Lean theorem | Meaning | Rust code | Rust test (`sheets_spec::`) |
|---|---|---|---|
| `g_normsq`, `sheet_G`, `sheet_on_level` | sheets are unit speed on the level `Λ` (`P(λ₁)/\|g₁\|² + P(λ₂)/\|g₂\|² = 1`) | — | `sheets_are_the_level_set` |
| `sheet_complete`, `sheet_injective` | the fibre over a chart point is exactly the four sheets | `level::fibre` | same |
| `wall_glues_sheets`, `wall_glues_sheets₂` | reflection maps sheet `(σ₁,σ₂)` to `(−σ₁,σ₂)` / `(σ₁,−σ₂)` | `ConfocalQuadric::reflect` | same |
| `sheets_merge_at_caustic`, `…₂` | on the caustic the two sheets coincide | — | — |
| `continuousOn_sheet`, `continuous_chart`, `chart_sheet` | Φ is continuous on the open stratum, with a continuous inverse chart | `torus::confocal::confocal` | — |

## Unfolding the folds (`BilliardSpec/Unfold.lean`)

| Lean theorem | Meaning | Rust code | Rust test (`unfold_spec::`) |
|---|---|---|---|
| `chart_even`, `point_of_chart`, `unfold_injective` | chart + quadrant signs determine the point | `torus::confocal`, `table::Quadrant` | `chart_and_quadrant_determine_point` |
| `unfold_b`, `unfold_a`, `unfold_sign` | `ũ₁ = y√((a−b)/(λ₂−b))` has `ũ₁² = b − λ₁`, sign of `y` — smooth through the fold | `torus::map` (`sign(y)`, `sign(x)` labels) | `focal_fold_unfolds_smoothly` |

## Rotation number (`BilliardSpec/Rotation.lean`)

| Lean theorem | Meaning | Rust code | Rust test (`rotation_spec::`) |
|---|---|---|---|
| `orbit_is_straight`, `slope_of_equal_rates` | the orbit is a straight line in `(θ₁, θ₂)`, slope `k₂W₂/(k₁W₁)` | `torus::to_torus` | `torus_orbit_is_a_straight_line` |
| `hit_ratio` | ellipse-wall / hyperbola-wall hits → `W₂/W₁` | `Domain::trace` | `wall_hit_ratio_is_the_rotation_number` |
| `closes_of_rational` | slope `p/q`: after `q` turns of `θ₂`, `θ₁` has made `p` — every orbit of the level closes (Poncelet) | `rotation::periodic_levels` | `tests/periodic_orbits.rs` (`periodic_levels_close`) |

The straight-line test found that `to_torus` (hyperbolic case) built the `λ₂`
libration on `[Λ, a]` even when the caustic lies outside the table
(`b < Λ < β`), where `λ₂` is stopped by the wall `β` first: θ₁ jumped at every
wall hit. Fixed (oval `[max(Λ, β), a]`).

## Abelian phase (`BilliardSpec/Phase.lean`)

| Lean theorem | Meaning | Rust code | Rust test (`phase_spec::`) |
|---|---|---|---|
| `hasDerivAt_phase` | FTC: `w(λ) = ∫ dλ/√P` has `w' = 1/√P` inside an oval | `torus::Libration::w` | `libration_is_antiderivative_of_density` |
| `chart_rate_sq`, `abs_rate`, `phase_rates` | separation of variables: both phases advance at `2\|v\|/\|λ₁−λ₂\|` | `torus::to_torus` angles | `phases_advance_equally_along_trace` |

## Floating-point budget (`BilliardSpec/Perturbation.lean`)

The `f32` drift of `Λ` per bounce splits *exactly* into four terms; the test
measures each on the real `Domain::intersect` / `Domain::reflect` loop.

| Lean theorem | Term | Rust test (`float_spec::`) |
|---|---|---|
| `F_shift`, `F_shift_along` | hit off the ray; nudge off the wall | `caustic_drift_within_float_budget` |
| `F_reflect_off_wall` | hit off the wall: `ΔF ∝ Q(hit)` | same |
| `F_dir_identity`, `F_dir_bound` | rounded reflection: `\|ΔF\| ≤ δ(2a + 2b + 2(\|x\|+\|y\|)²)` | same |
| `drift_le_budget` | total drift ≤ Σ per-bounce budgets | same |

The test also holds each residual to a few ulps (off-ray < 64, off-wall < 32,
direction < 16). It found that `intersect_roots` used the cancelling textbook
root formula: hits landed ~970 ulps off the wall. With the stable form
(`t₁ = −(qb + sign(qb)√disc)/2qa`, `t₂ = qc/(qa·t₁)`) the worst is ~7 ulps.

### Rounding model (`BilliardSpec/Rounding.lean`)

Every `f32` op returns `exact · f`, `f ∈ [1−u, 1+u]` (`Fac`); FMA is covered
(factor 1 allowed).

| Lean theorem | Meaning | Rust test (`rounding_spec::`) |
|---|---|---|
| `Fac.mul`, `Fac.sqrt`, `Fac.avg`, `Fac.ratio` | factor calculus | — |
| `normalize_error` | glam `normalize` is relative-accurate to `e₄ = ((1+u)/(1−u))⁴ − 1 ≈ 8u` | (used below) |
| `reflect_error` | `reflect` within `reflectBound u e₄ V ≈ 78u·V` of the exact mirror | `reflect_and_flight_within_proved_bounds` |
| `offline_error` | hit `p + dir·t` within `2\|t\|\|v̂₁v̂₂\|c + u(\|p₁\|+\|p₂\|)` of the ray, whatever `t` | same |

Measured worst over ~22k real bounces: 15% of the `reflect` bound, 58% of the
off-ray bound.

## Slider and clamp (`BilliardSpec/Slider.lean`)

| Lean theorem | Meaning | Rust code | Rust test (`slider_spec::`) |
|---|---|---|---|
| `valueAt_valid` | every slider position is an admissible `Λ` (gap skipped) | `SecondIntegralRange::value_at_fraction` | `slider_round_trip` |
| `fracOf_mem`, `fracOf_mono` | fractions stay in `[0, 1]`, monotone in `Λ` | `SecondIntegralRange::fraction_of_value` | `slider_round_trip` |
| `valueAt_fracOf`, `seam_reads_e₁` | round trip is the identity, except `h₀` reads back as `e₁` (shared seam) | both | `slider_round_trip` |
| `clampΛ_valid`, `clampΛ_of_valid` | clamp never lands in the separatrix gap; fixes admissible values | `LambdaRange::clamp` | `clamp_never_lands_in_gap` |

## Genus of the invariant surface (`BilliardSpec/Genus.lean`, core Lean only)

The surface is modelled as four velocity sheets of every accessible grid cell,
glued across shared edges (same sheet) and across walls (sheet flipped). Nothing
in the model mentions "reflex".

| Lean | Meaning | Rust code | Rust test (`genus_spec::`) |
|---|---|---|---|
| `points_table` | surface points over a vertex, derived by union–find of corner copies | — | — |
| `local_gauss_bonnet` | local Euler contribution is `−2` at a 3-cell vertex, `0` elsewhere ⇒ `g = 1 + n_reflex` | `molecule::grid::topology` | — |
| `pinch_flat` | a diagonal pinch carries no genus | `VertexType::Pinch` | — |
| `surfaceGenera` (executable, global `V − E + F`) | genus per 4-connected component | `molecule::grid::topology` | `topology_matches_lean_vectors` |


### Global count (`BilliardSpec/GenusTheory.lean`, Mathlib)

| Lean theorem | Meaning |
|---|---|
| `sum_ind_shift` | each cell is counted once from each of its 4 corners |
| `Nbhd.edgeCopies_eq`, `edges_eq` | edge copies: `E = 8·\|S\|` |
| `two_euler_eq_sum_local` | **double counting:** `2χ = Σ_v χ_v` for any finite cell set |
| `euler_eq`, `genus_eq` | `χ = −2·n_reflex`, `g = 1 + n_reflex` |
| `reflex_iff_of_component` | a component's reflex corners = the mask's reflex corners touching it (how `topology()` attributes them) |

`lake exe genvectors` evaluates `surfaceGenera` and the corner counts on 405
pseudo-random masks (with holes, pinches, multiple components) and writes
[`vectors/genus.txt`](vectors/genus.txt), which the Rust test reads.

## Hooke potential (`BilliardSpec/Hooke.lean`, `BilliardSpec/HookeGenus.lean`)

`V = ½k(x²+y²)` on any confocal table (ellipse, quadrilateral, L-shape). Rust:
`src/hooke.rs` (`Flight`, `segment_hit`, `trace`), in `f64` throughout; the
formulas `hEnergy`, `Kh`, `Phi`, `Rq`, `flowPos`, `flowVel`, `hitA/B/D` are
generated into `src/generated/spec.rs`.

Levels (`src/hooke_level.rs`): the energy `2h` is a parameter (default
`hooke_level::energy_for`, scaled by the app's `,` / `.` keys) and the slider is
`s = K/2h` (= `Λ` at `k = 0`). The 2D view (`src/potential_view.rs`) shades the
potential, hatches `2h < kr²`, and colours trajectories by `|v| = √(2h − kr²)`
(`hEnergy_flow`: the speed is a function of position). Start points solve the pointwise free level
(`hooke_level_iff`); the accessible chart grid (walls + roots of `Φ`) goes
through `molecule::grid::topology` (`genus_inter_box`); torus angles are the
normalised abelian integrals `∫dλ/√R` continued through the chart folds; the
strip's critical values are the lines `Phi_zero_iff_line` and the double root
`Phi_complete_square`.

The 3D view: on symmetric tables the tori, with the walls and caustics as the
circles where one phase is `0` or `π` (the libration's ends); the tube thins
toward the strip's degenerate levels (birth, death, split/merge), with the
collapsing libration on the tube angle. On the L the flat surface of
`pseudo` (torus or genus-2), fed with `uᵢ = √H ∫ dλᵢ/√R`, its spine/handle
geometry taken from the Hooke grid; the handle shrinks to the pinch at a
genus jump (`reflex_inter_box`).

Tests: `hooke_level_spec::` (`starts_are_on_the_level`,
`torus_angles_are_straight_lines`, `small_k_counts_match_the_free_billiard`,
`l_shape_has_genus_jumps_with_a_potential`, `boundary_points_lie_on_end_circles`,
`l_flat_surface_has_spine_and_handle`, `collapse_factor_vanishes_at_degenerations`).

| Lean theorem | Meaning | Rust code | Rust test (`hooke_spec::`) |
|---|---|---|---|
| `hEnergy`, `Kh`, `Phi`, `Rq` | `2h = \|v\|² + kr²`, `K = F + k(bx² + ay²)`, `Φ(λ) = K − 2hλ − k(a−λ)(b−λ)`, `R = (a−λ)(b−λ)Φ` | generated | — |
| `hooke_k_zero`, `hooke_level_iff` | `k = 0` is the free billiard; pointwise the Hooke level is a free level | `Flight::Line` | `k_zero_is_the_free_trace` |
| `Propagator`, `wronskian`, `hasDerivAt_pos/vel`, `harmonic`, `hyperbolic`, `free` | flights `x·C + u·S` solve `ẍ = −kx`; `C² + kS² = 1` | `Flight::{propagator, advance}` | `flights_solve_newton` |
| `hEnergy_flow`, `Kh_flow` | a flight keeps `2h` and `K` | `Flight::advance` | `flight_conserves_integrals` |
| `hEnergy_reflect`, `Kh_reflect`, `hooke_integrals_conserved` | `2h` and `K` constant along any run of flights and bounces off confocal walls | `hooke::trace` | `trace_conserves_h_and_k_on_every_confocal_preset` |
| `Q_along_hooke`, `Q_along_harmonic` | wall hit is `α + β cos 2ωt + γ sin 2ωt = 0` (closed form) | `Flight::quadratic_form_roots`, `segment_hit` | `wall_hits_are_on_the_wall_and_first` |
| `hooke_discriminant`, `hooke_tangent_iff` | a flight touches `Q_μ` iff `Φ(μ) = 0`: caustics are the roots of `Φ` | — | `caustics_are_roots_of_phi` |
| `G_sq_identity_hooke`, `chart_speed_sq_hooke`, `lamDot_sq_hooke` | separated equation `(λ₁−λ₂)²λ̇ᵢ² = 4R(λᵢ)` | — | `separated_equation_along_flights` |
| `accessible_hooke_elliptic/hyperbolic`, `turning_hooke`, `fiber_signs_hooke` | `Φ(λ₁) ≥ 0`, `Φ(λ₂) ≤ 0`; roots are folds; four sheets | — | `trace_stays_in_accessible_region` |
| `Phi_interp`, `Phi_nonneg_between`, `Phi_pos_between`, `Phi_nonpos_between` | per coordinate: one libration interval, or two (`k ≥ 0`: `λ₂`; `k ≤ 0`: `λ₁`) | — | — |
| `reflex_inter_box`, `genus_inter_box`, `box_component` | accessible mask = table ∩ box; `g = 1 + #`reflex corners strictly inside the box; two `λ₂` librations give two surfaces | `molecule::grid::topology` | `genus_of_table_cut_by_box` |
| `Phi_zero_iff_line`, `Phi_complete_square` | critical levels: lines `K = 2hλ* + k(a−λ*)(b−λ*)` and the double-root parabola | — | — |
| L-shape examples | `genus (lCells ∩ box …)` = 2 with the corner inside, 1 with a caustic through it | — | — |

## Enforced in the Rust code

Some invariants are not just tested but built into the types and checked at
runtime in debug builds:

| Invariant | Lean | Rust |
|---|---|---|
| A libration's ends are a wall, a turn or a fold; the upper end is a simple root of `P`; collapsed intervals don't exist | `accessible_*`, `slope_of_equal_rates` | `torus::Oval` (only built by `Oval::lambda1/2`; `None` when degenerate); `Libration::new` takes an `Oval` |
| A velocity "on level Λ" really is on it; the fibre is 4 / 2 / 0 points by the sign of `Q_Λ` | `level_quadratic`, `level_discriminant`, `fibre_empty_inside`, `sheet_complete` | `level::LevelPoint` (only from `level::fibre` or `LevelPoint::caustic_tangent`), `level::Fibre` |
| Each bounce keeps `Λ` within its f32 budget, and `reflect` / the hit point stay within their proved rounding bounds | `Perturbation.lean`, `Rounding.lean` | `budget::Bounce::check`, `debug_assert!` in `Domain::trace` |

## Lean → Rust, directly

### Generated formulas (`GenRust.lean` → `src/generated/spec.rs`)

A Lean metaprogram reads the *elaborated terms* of the definitions below from
the compiled `BilliardSpec` environment and prints them as Rust functions
generic over `real::Real`. Only arithmetic, `|·|`, numerals and calls to other
generated definitions are accepted; anything else is a generation error. CI
regenerates the file and fails on any diff.

`Q`, `gradX/Y`, `angMom`, `energy`, `F`, `reflectX/Y`, `G`, `Pc`,
`shiftBudget`, `offWallCoef`, `dirBudget` (`Perturbation.lean`), `e₄`,
`reflectBound`, `offlineBound` (`Rounding.lean`).

Users: `budget.rs` (the debug-build bounce check in `Domain::trace`) and the
spec tests. No formula used in a check is hand-copied any more.

### The real code on exact numbers (`src/geom.rs`, `tests/lean_spec.rs::exact_spec`)

The core geometry — `Q`, `∇Q`, `normalize`, `reflect`, `intersect_roots`,
`intersections`, `velocity_from_caustic`, `confocal_coords`, `caustic`,
`lam_dots` — is written once over `real::Real`. Production runs it on `f32`
(bit-identical to the original glam code: `geom::tests::matches_glam`, so the
`Rounding.lean` op model still applies). The spec tests run **the same source**
on an outward-rounded interval type (`tests/common/interval.rs`), which encloses
the exact-ℝ result of that code path, and check each Lean identity as
`0 ∈ enclosure` with a tight enclosure — no tolerances:

| Lean theorem | `geom` function | `exact_spec::` test |
|---|---|---|
| `corner_on_both` | `intersections` | `corners_on_both_quadrics_exactly` |
| `caustic_reflect`, `energy_reflect` | `reflect` | `reflect_preserves_integrals_exactly` |
| `caustic_tangent_orth`, `tangent_iff` | `velocity_from_caustic` | `caustic_tangent_exactly` |
| `Q_eq_neg_charPoly`, `charPoly_factor` | `confocal_coords` | `confocal_coords_are_roots_exactly` |
| `Q_along_ray` | `intersect_roots` | `intersect_roots_are_roots_exactly` |
| `caustic_rust_form` | `caustic` | `caustic_is_f_over_energy_exactly` |
| `lamDot`, `chart_speed_sq`, `reflect_chart` | `lam_dots`, `reflect` | `chart_velocities_exactly` |

Exact tests check the *mathematics* of the code path: a `1.99` in `reflect` or
swapped `a`/`b` in the caustic tangent fail them. Replacing the stable root
formula by the textbook one does **not** (it is the same function over ℝ) —
that is `float_spec`'s job, which checks the *precision*.

## Not formalized

- The final topological assembly: the quotient of the closed cells × signs by
  the gluing rules is homeomorphic to the level set. Every piece is proved —
  the sheet map is a continuous bijection onto each open stratum with
  continuous inverse chart (`Sheets.lean`), and its boundary identifications are
  exactly the wall and caustic gluings — but the quotient space itself and the
  compact-to-Hausdorff argument are not built.
- True action variables `Iⱼ = (1/2π)∮ p dλ` and the time-linearizing angles.
  The rotation number (orbit slope, hit ratio) is proved without them.
- The root accuracy of `intersect_roots` (off-wall residual, ~7 ulps measured):
  the rounding model covers `normalize`, `reflect` and the hit point, not the
  conditioning of the quadratic.
- Overflow/underflow (the model assumes neither).

## Build

```bash
curl https://elan.lean-lang.org/elan-init.sh -sSf | sh   # once
cd lean
lake exe cache get                     # prebuilt Mathlib
lake build                             # checks every proof
python3 ../tools/check_lean.py --lean-dir .   # no sorry / custom axioms
lake exe genvectors > vectors/genus.txt       # regenerate test vectors
lake env lean GenRust.lean > ../src/generated/spec.rs   # regenerate Rust formulas
cd .. && cargo test --test lean_spec
```

A successful `lake build` means every theorem is proved (no `sorry`);
`tools/check_lean.py` additionally rejects `sorryAx`, `native_decide` and custom
axioms.
