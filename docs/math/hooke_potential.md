# Confocal billiards in a Hooke potential

The free billiard of [`confocal_quadrics.md`](confocal_quadrics.md) stays
integrable when the ball is also pulled towards (or pushed away from) the
centre by a spring force — a Hooke potential. This page explains why, what
changes in the phase portrait, and how the app shows it. Every formula lives in
the Lean specification; this text names the objects and links to their
definitions and proofs instead of restating them.

![Raising the spring constant, then lowering the energy](../media/hooke_2d.gif)

*The full ellipse. The spring constant `k` is raised from 0 (straight flights)
to 1: flights become arcs, the table is shaded by the potential, and the
trajectory is coloured by speed. Then the energy is lowered: the dashed
`v = 0` circle moves into the table and the part the ball can no longer reach
is hatched.*

## 1. The motion between bounces

Between two bounces the ball is a harmonic oscillator (attracting, `k > 0`),
an inverted oscillator (repelling, `k < 0`), or free (`k = 0`). In all three
cases the flight is the linear map
[`flowPos`](../../lean/BilliardSpec/Hooke.lean#L79) /
[`flowVel`](../../lean/BilliardSpec/Hooke.lean#L82) applied to the initial
state, with the two time-dependent coefficients of a
[`Propagator`](../../lean/BilliardSpec/Hooke.lean#L117). The three concrete
propagators are [`harmonic`](../../lean/BilliardSpec/Hooke.lean#L155),
[`hyperbolic`](../../lean/BilliardSpec/Hooke.lean#L168) and
[`free`](../../lean/BilliardSpec/Hooke.lean#L181); that the flight solves
Newton's equation is [`hasDerivAt_pos`](../../lean/BilliardSpec/Hooke.lean#L141)
and [`hasDerivAt_vel`](../../lean/BilliardSpec/Hooke.lean#L147), and the
identity every propagator satisfies is
[`wronskian`](../../lean/BilliardSpec/Hooke.lean#L131).

A flight therefore is an arc of a centred conic (an ellipse for `k > 0`, a
hyperbola for `k < 0`, a segment for `k = 0`). Where it meets a wall of the
confocal family has a closed form:
[`Q_along_hooke`](../../lean/BilliardSpec/Hooke.lean#L278) writes the wall's
equation along the flight as a quadratic form in the propagator, and
[`Q_along_harmonic`](../../lean/BilliardSpec/Hooke.lean#L287) turns it into a
single trigonometric equation for the attracting case. The simulator
(`src/hooke.rs`) solves exactly these equations — no time stepping.

## 2. Two integrals: why the system stays integrable

The energy [`hEnergy`](../../lean/BilliardSpec/Hooke.lean#L43) now includes
the potential, and the second integral
[`Kh`](../../lean/BilliardSpec/Hooke.lean#L46) is the free billiard's
[`F`](../../lean/BilliardSpec/Integral.lean#L28) plus a potential term that
depends on the position only.

- During a flight both are constant:
  [`hEnergy_flow`](../../lean/BilliardSpec/Hooke.lean#L98),
  [`Kh_flow`](../../lean/BilliardSpec/Hooke.lean#L107). The reason is that the
  isotropic oscillator keeps each Cartesian energy
  ([`flow_osc`](../../lean/BilliardSpec/Hooke.lean#L86)) and the angular
  momentum ([`flow_angMom`](../../lean/BilliardSpec/Hooke.lean#L92)).
- At a bounce off *any* quadric of the confocal family both are constant:
  [`hEnergy_reflect`](../../lean/BilliardSpec/Hooke.lean#L191),
  [`Kh_reflect`](../../lean/BilliardSpec/Hooke.lean#L198). The potential term
  does not see the bounce (the position does not change), and the kinetic part
  is the free billiard's Joachimsthal–Chasles integral, conserved by
  [`F_reflect`](../../lean/BilliardSpec/Integral.lean#L115).
- Hence along any sequence of flights and bounces — on the ellipse, the
  confocal quadrilaterals, and the confocal L — both stay constant:
  [`hooke_integrals_conserved`](../../lean/BilliardSpec/Hooke.lean#L251).

Setting `k = 0` gives back the free billiard exactly
([`hooke_k_zero`](../../lean/BilliardSpec/Hooke.lean#L57)).

This is the planar case of Fedorov's ellipsoidal billiard with a quadratic
potential [Fed01] (for integrable billiards in confocal quadrics in general see
[KT91, DR11]). The topology of the elliptic table with a Hooke potential was
described with Fomenko graphs by Radnović [Rad15]; the elliptic ring and
general tables bounded by confocal ellipses and hyperbolas were treated by
Pustovoitov [Pus19, Pus21].

## 3. Separation of variables and the caustics

In confocal coordinates the motion separates. The free billiard's cubic
becomes a quartic [`Rq`](../../lean/BilliardSpec/Hooke.lean#L53): a product of
the two "fold" factors and a quadratic
[`Phi`](../../lean/BilliardSpec/Hooke.lean#L50) that carries both integrals.
The chart speed law of the free billiard
([`chart_speed_sq`](../../lean/BilliardSpec/Chart.lean#L123)) becomes
[`chart_speed_sq_hooke`](../../lean/BilliardSpec/Hooke.lean#L331), resting on
the polynomial identity
[`G_sq_identity_hooke`](../../lean/BilliardSpec/Hooke.lean#L322); combined with
the kinematic [`lamDot`](../../lean/BilliardSpec/Chart.lean#L92) it is the
separated equation [`lamDot_sq_hooke`](../../lean/BilliardSpec/Hooke.lean#L340).
The quartic still defines a curve of genus one, so the periods and rotation
numbers remain elliptic integrals.

**Caustics.** A flight is tangent to the confocal curve with parameter `μ`
exactly when `μ` is a root of `Phi`:
[`hooke_discriminant`](../../lean/BilliardSpec/Hooke.lean#L298),
[`hooke_tangent_iff`](../../lean/BilliardSpec/Hooke.lean#L307) — the analogue
of the free [`tangent_iff`](../../lean/BilliardSpec/Integral.lean#L207). Since
`Phi` is quadratic, a level has up to **two** caustics instead of one.

**Accessible region.** The motion stays where `Phi` has the right sign in each
coordinate ([`accessible_hooke_elliptic`](../../lean/BilliardSpec/Hooke.lean#L349),
[`accessible_hooke_hyperbolic`](../../lean/BilliardSpec/Hooke.lean#L359)), turns
back on the caustics ([`turning_hooke`](../../lean/BilliardSpec/Hooke.lean#L370)),
and over each point the fibre is still four velocities
([`fiber_signs_hooke`](../../lean/BilliardSpec/Hooke.lean#L380)). Pointwise the
Hooke level *is* a free level with a position-dependent caustic
([`hooke_level_iff`](../../lean/BilliardSpec/Hooke.lean#L68)), which is how the
app finds start points. Along each coordinate the allowed set is one interval
or two ([`Phi_interp`](../../lean/BilliardSpec/Hooke.lean#L391),
[`Phi_nonneg_between`](../../lean/BilliardSpec/Hooke.lean#L399),
[`Phi_pos_between`](../../lean/BilliardSpec/Hooke.lean#L416),
[`Phi_nonpos_between`](../../lean/BilliardSpec/Hooke.lean#L431)): attraction can
split the hyperbolic coordinate's range, repulsion the elliptic one's.

![Repelling potential on the confocal square](../media/hooke_repulsive.gif)

*`k` lowered from 0 to −1 on the confocal square: the potential now pushes
outwards, the ball is slowest near the centre and fastest at the walls (the
shading and the speed colours flip).*

## 4. Liouville tori

By Liouville–Arnold [Arn89] each compact regular level of the two integrals is
a union of tori. In the app each coordinate's libration gets a phase from the
normalised abelian integral of the quartic (the same construction as for the
free billiard in [`liouville_tori.md`](liouville_tori.md)), continued through
the axis crossings of the chart; the test
`hooke_level_spec::torus_angles_are_straight_lines` checks on real traces that
the orbit is then a straight line on the torus. Walls and caustics appear on
the torus as the circles where one phase is at an end of its libration
(`boundary_points_lie_on_end_circles`).

![Tori of the confocal square in a Hooke potential](../media/hooke_torus.gif)

*Confocal square, `k = 0.5`, sweeping the level. The torus count changes at
the strip's critical values; near a degenerate level the tube thins (the
collapsing libration is put on the tube angle). Cyan: walls, orange:
caustics, red: a few bounces of one trajectory.*

## 5. The L-shaped table: genus jumps

On a table with a reflex corner the invariant surfaces are not tori but
surfaces of higher genus — the pseudo-integrable case of Zemlyakov–Katok
[ZK75]; Liouville foliations of billiards in non-convex confocal tables and
their bifurcations are studied in [Mos18, Mos22], and worked out for the
confocal L in
[`pseudo_integrable_genus.md`](pseudo_integrable_genus.md). With a potential
the accessible chart region is the table cut by the "libration box" of the two
coordinates, and the gluing model of the free case applies unchanged, so the
genus is the one of
[`genus_eq`](../../lean/BilliardSpec/GenusTheory.lean#L156) for the cut table.
The only new question is which reflex corners survive the cut:

- a corner is a reflex corner of the cut table iff it is one of the table and
  lies strictly inside the box —
  [`reflex_inter_box`](../../lean/BilliardSpec/HookeGenus.lean#L124);
- hence the genus of the cut table —
  [`genus_inter_box`](../../lean/BilliardSpec/HookeGenus.lean#L148);
- two separate librations of one coordinate give two separate surfaces —
  [`box_component`](../../lean/BilliardSpec/HookeGenus.lean#L157).

For the L this means: a double torus exactly while both caustics stay clear of
the corner's coordinates, a torus otherwise. The genus jumps where a caustic
passes through the corner; in the plane of the two integrals these levels are
straight lines ([`Phi_zero_iff_line`](../../lean/BilliardSpec/HookeGenus.lean#L202)),
and the two caustics merge on a parabola
([`Phi_complete_square`](../../lean/BilliardSpec/HookeGenus.lean#L209)).

![The confocal L in a Hooke potential, chart view](../media/hooke_l_2d.gif)

*Confocal L, `k = 0.5`, sweeping the level: the accessible region (shaded by
speed) changes shape as the caustics move; orange markers on the strip are the
genus jumps.*

![The confocal L in a Hooke potential, invariant surface](../media/hooke_l_genus.gif)

*The same sweep in phase space: the flat-surface picture of the L (as for the
free billiard), torus or genus-2 surface; the handle shrinks to the pinch point
at a genus jump.*

## 6. The molecule strip

Topologically, the level sets at fixed energy are organised by the Fomenko
molecule [BF04] of the isoenergy manifold; for billiards bounded by confocal
quadrics these were introduced and classified by Vedyushkina and Fomenko
[VF17, FV23], and with a Hooke potential the complete Fomenko–Zieschang
invariants of confocal tables were computed by Pustovoitov [Pus21]. The app's
strip is the parameter axis of the second integral at fixed energy: its
critical values are the lines of
[`Phi_zero_iff_line`](../../lean/BilliardSpec/HookeGenus.lean#L202) through
every wall, corner coordinate and fold, and the double root of
[`Phi_complete_square`](../../lean/BilliardSpec/HookeGenus.lean#L209). Each
critical value is labelled from the surfaces just below and above it (birth,
death, split/merge, genus jump, edge swap), computed from the chart grid.

**Not yet checked against the literature:** the strip's labels are computed
from the chart model, not compared with Pustovoitov's published invariants
[Pus21]. That comparison is the natural next test.

## 7. What the app shows, and where

| On screen | Code | Lean |
|---|---|---|
| curved flights, exact wall hits | `src/hooke.rs` | [`Q_along_hooke`](../../lean/BilliardSpec/Hooke.lean#L278), [`hooke_integrals_conserved`](../../lean/BilliardSpec/Hooke.lean#L251) |
| start points, tori, strip | `src/hooke_level.rs` | [`hooke_level_iff`](../../lean/BilliardSpec/Hooke.lean#L68), [`lamDot_sq_hooke`](../../lean/BilliardSpec/Hooke.lean#L340), [`genus_inter_box`](../../lean/BilliardSpec/HookeGenus.lean#L148) |
| potential shading, speed colours, `v = 0` circle | `src/potential_view.rs` | [`hEnergy`](../../lean/BilliardSpec/Hooke.lean#L43), [`hEnergy_flow`](../../lean/BilliardSpec/Hooke.lean#L98) |

The full theorem ↔ code ↔ test table is in
[`lean/README.md`](../../lean/README.md#hooke-potential-billiardspechookelean-billiardspechookegenuslean).
Keys: `=` / `-` spring constant, `0` off, `,` / `.` energy (see the main
[README](../../README.md#controls)).

The energy is a free parameter of the system; the app's default gives unit
speed where the potential is largest on the table, so every wall is reachable,
and `,` / `.` scale it. For a fixed sign of `k` only the ratio of `k` to the
energy changes the dynamics (up to a time rescaling).

## References

See [`references.md`](references.md#hooke-potential) for full entries.

- [Arn89] Arnold, *Mathematical Methods of Classical Mechanics*.
- [BF04] Bolsinov, Fomenko, *Integrable Hamiltonian Systems*.
- [DR11] Dragović, Radnović, *Poncelet Porisms and Beyond*.
- [Fed01] Fedorov, "An ellipsoidal billiard with a quadratic potential".
- [FV23] Fomenko, Vedyushkina, "Billiards and integrable systems".
- [KT91] Kozlov, Treshchëv, *Billiards: A Genetic Introduction*.
- [Mos18] Moskvin, "Topology of Liouville foliations for integrable billiards in non-convex domains".
- [Mos22] Moskvin, "Realization of bifurcations of Liouville foliations for integrable billiards in non-convex domains", [arXiv:2205.10659](https://arxiv.org/abs/2205.10659).
- [Pus19] Pustovoitov, "Topological analysis of a billiard in elliptic ring in a potential field".
- [Pus21] Pustovoitov, "Topological analysis of a billiard bounded by confocal quadrics in a potential field".
- [Rad15] Radnović, "Topology of the elliptical billiard with the Hooke's potential".
- [VF17] Vedyushkina, Fomenko, "Integrable topological billiards and equivalent dynamical systems".
- [ZK75] Zemlyakov, Katok, "Topological transitivity of billiards in polygons".
