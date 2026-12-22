# Mathematical Billiards

An interactive demonstration of classical mechanics and dynamical systems
theory, built as a real 2D/3D billiard simulator:

- **Dynamical billiards** — a point mass moves in a straight line inside a
  domain and reflects specularly off the boundary. Simple to state, rich in
  behavior: depending on the domain's shape the same rule produces motion
  that ranges from completely predictable to ergodic. 
- **The Liouville–Arnold theorem** — for a billiard inside a confocal
  quadric (an ellipse or an ellipse-and-hyperbola quadrilateral), the motion
  conserves *two* independent integrals, not just one. Liouville's theorem
  says that's enough to confine every trajectory to a torus in phase space,
  foliating it completely. The app's 3D view renders that torus directly —
  press `P` and watch a 2D trajectory turn into a curve winding around a
  donut.
- **Fomenko's molecules** — push the same idea to a table with a *reflex*
  corner (an L-shape) and the tori break: the invariant surfaces become
  genus-2 (double tori), and the classical Liouville picture is no longer
  enough. Sweeping the conserved quantity Λ through its full range traces
  out a **Fomenko molecule** — a Reeb graph recording how the invariant
  surface's topology bifurcates — which the app draws as a strip along the
  bottom of the screen, live, as you move the slider. (Background: Liouville
  foliations of billiards in non-convex confocal domains and their
  bifurcations, [Moskvin 2018](https://doi.org/10.3103/S002713221803004X),
  [Moskvin 2022](https://arxiv.org/abs/2205.10659).)
- **Billiards in a potential** — add a Hooke (spring) potential and the
  confocal tables stay integrable: the flights become conic arcs, the single
  caustic becomes up to two, and on the L the genus jumps move with the
  spring constant and the energy
  ([`docs/math/hooke_potential.md`](docs/math/hooke_potential.md), proofs in
  [`lean/BilliardSpec/Hooke.lean`](lean/BilliardSpec/Hooke.lean) and
  [`HookeGenus.lean`](lean/BilliardSpec/HookeGenus.lean)).

**[Play it in your browser](https://moskvin-viktor.github.io/fomenko-billiard/)**
— no install needed (once GitHub Pages is enabled for this repo, see
[Web build](#web-build) below).

The math behind all of this is written up in [`docs/math/`](docs/math/README.md);
this README covers running the app.

## Demos

| | |
|---|---|
| ![Liouville tori of the confocal ellipse](docs/media/free_torus.gif) | ![The confocal L sweeping its molecule](docs/media/free_l.gif) |
| **Liouville tori** — the full ellipse, sweeping the caustic parameter: two tori (ellipse caustic), one torus (hyperbola caustic), collapsing at the critical levels. See [Liouville tori](docs/math/liouville_tori.md). | **The confocal L** — sweeping the caustic through the molecule strip; the orange markers are the genus jumps where the reflex corner enters or leaves the accessible region. See [pseudo-integrable genus](docs/math/pseudo_integrable_genus.md) and [bifurcations](docs/math/bifurcation_atoms.md). |
| ![Hooke potential in 2D](docs/media/hooke_2d.gif) | ![Repelling potential](docs/media/hooke_repulsive.gif) |
| **Hooke potential** — raising the spring constant bends the flights; the table is shaded by the potential, trajectories are coloured by speed; lowering the energy brings the `v = 0` circle into the table. See [§1–3](docs/math/hooke_potential.md#1-the-motion-between-bounces). | **Repelling potential** — negative spring constant on the confocal square: the ball is pushed out and is fastest at the walls. |
| ![Tori with a potential](docs/media/hooke_torus.gif) | ![The L with a potential](docs/media/hooke_l_genus.gif) |
| **Tori with a potential** — the Liouville tori of the square at `k = 0.5`, with walls (cyan) and caustics (orange) on them; tubes thin toward degenerate levels. See [§4](docs/math/hooke_potential.md#4-liouville-tori). | **Genus jumps with a potential** — the L's invariant surface switches between torus and genus 2 as the caustics cross the reflex corner ([`genus_inter_box`](lean/BilliardSpec/HookeGenus.lean#L148)). See [§5](docs/math/hooke_potential.md#5-the-l-shaped-table-genus-jumps). |

The GIFs were recorded from the native build under Xvfb.

## Running

```sh
cargo run --release
```

```sh
cargo test             # debug: runtime invariant checks are live
cargo test --release
```

The mathematics is formalized in Lean 4 under [`lean/`](lean/README.md), and
`tests/lean_spec.rs` checks the Rust code against those theorems (property
tests, exact interval tests of the real code path, proved float bounds).

```sh
cd lean && lake exe cache get && lake build        # check every proof
python3 ../tools/check_lean.py --lean-dir .        # no sorry / custom axioms
```

CI (`.github/workflows/`): `ci.yml` runs the tests in debug and release, clippy
and the wasm build; `lean.yml` builds the proofs and checks that the files
generated from them (`lean/vectors/genus.txt`, `src/generated/spec.rs`) are
current.

## Controls

| Key / mouse | Action |
|---|---|
| `↑` / `→` | Increase the second integral (Λ, or the launch angle on a polyline table) |
| `↓` / `←` | Decrease it |
| drag the slider | Same, continuously |
| `Tab` / `Space` | Cycle to the next domain preset |
| `P` | Toggle the 3D phase-space (torus / molecule) view |
| right-drag (3D view) | Orbit the camera |
| `A` | Toggle animation (sweeps Λ automatically) |
| `M` | Toggle the molecule strip overlay |
| `[` / `]` | Snap to the previous / next special (critical) layer |
| `;` / `'` | Snap to the previous / next periodic level: every orbit closes (Poncelet). The vertical `ω₁ : ω₂` axis on the right marks each ratio `p:q` the table realises; click a tick to jump there. In the 2D view one full period is drawn in red |
| `R` | Toggle the rotation axis |
| `=` / `-` | Hooke potential `½k(x² + y²)`: raise / lower the spring constant `k`. On a confocal table the slider becomes `K/2h`, the strip shows the Hooke molecule, and `P` shows the level's tori (with their wall and caustic circles, thinning toward degenerate levels) or, on the L, its flat surface — a torus or the genus-2 surface. Polyline tables: trajectories only |
| `0` | Switch the Hooke potential off |
| `,` / `.` | Lower / raise the energy `2h` (Hooke potential on). The 2D view shades the table by the potential (dark low, warm high, rings at equal steps), colours trajectories by speed (blue slow → yellow fast), and hatches what the energy cannot reach, bounded by the dashed `v = 0` circle `r² = 2h/k` |

## Domain presets

| Label | Domain type |
|---|---|
| Square: ellipse λ=0, hyperbola λ=2.5 | Confocal quadrilateral |
| Thin: ellipse λ=-1, hyperbola λ=2.8 | Confocal quadrilateral |
| Flat: ellipse λ=0.5, hyperbola λ=2.2 | Confocal quadrilateral |
| L-shape (confocal, 3π/2 corner) | Pseudo-integrable L (reflex corner → genus 2) |
| Ellipse (confocal, full) | Single confocal ellipse |
| Square (polyline) | Plain axis-aligned square, for comparison |
| L-shape (polyline) | Plain L-shaped polygon, for comparison |

The last two (plain polygons, no confocal structure) are there as a control
group: their 3D view is a raw `(x, y, θ/π)` embedding rather than a Liouville
torus, so switching between them and the confocal presets makes it visible
just how much the two extra structures (confocality, the second integral)
buy you.

## Web build

The app compiles straight to `wasm32-unknown-unknown` via [macroquad](https://github.com/not-fl3/macroquad)'s
own minimal JS loader (`web/mq_js_bundle.js`, vendored from the crate) — no
`wasm-bindgen`, no bundler.

```sh
web/build.sh --serve   # builds web/billiards.wasm, serves on :8000
```

`.github/workflows/deploy-web.yml` rebuilds and redeploys it to GitHub Pages
on every push to `main` that touches `src/`, `assets/`, or `web/`. One-time
setup: repo Settings → Pages → Source → **GitHub Actions**.

## Releases

Pushing a `v*` tag builds native binaries for Linux, Windows and macOS plus
the web bundle, and attaches all four to that tag's GitHub Release
(`.github/workflows/release.yml`):

```sh
# bump `version` in Cargo.toml to match first
git tag v0.1.0
git push --tags
```

`main` is the development line; a tagged release is the frozen, versioned
snapshot people should actually download.

## Documentation

- [`docs/math/`](docs/math/README.md) — the theory: the confocal family, the
  two integrals of motion, the Liouville torus derivation, and the
  pseudo-integrable genus-2 / Fomenko-molecule generalization for tables
  with a reflex corner. See [`docs/math/references.md`](docs/math/references.md)
  for the literature it builds on.
- [`docs/implementation/`](docs/implementation/architecture.md) — the code:
  module layout and how the math above gets turned into what's on screen.

Build a browsable HTML copy of all of it with [mdBook](https://rust-lang.github.io/mdBook/):

```sh
cargo install mdbook mdbook-katex mdbook-mermaid
mdbook-mermaid install docs   # one-time: vendors the mermaid JS into docs/
mdbook build docs             # writes docs/book/index.html
mdbook serve docs             # or: live-reloading local server
```

## License

MIT — see [`LICENSE`](LICENSE).
