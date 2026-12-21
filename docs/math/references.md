# References

The background literature the math docs in this folder build on.

## Liouville integrability & Fomenko's theory of atoms/molecules

- V. I. Arnold, *Mathematical Methods of Classical Mechanics*, 2nd ed.,
  Springer, 1989. — The Liouville–Arnold theorem: a compact invariant
  manifold of a completely integrable system is a torus, and the motion on
  it is quasi-periodic in action-angle coordinates. This is the theorem the
  whole 3D torus view in this project is a picture of.
- A. T. Fomenko and A. V. Bolsinov, *Integrable Hamiltonian Systems:
  Geometry, Topology, Classification*, CRC Press, 2004. — The source for
  "atoms" (the local structure of a singular fiber of the momentum map) and
  "molecules" (the Reeb graph of the whole foliation, decorated with atoms).
  `docs/math/bifurcation_atoms.md` classifies the confocal L's critical
  fibers in exactly this language.

## Billiards as integrable systems: Liouville foliations & molecules

- V. A. Moskvin, "Topology of Liouville Foliations for Integrable Billiards
  in Non-Convex Domains," *Moscow Univ. Math. Bull.* 73 (2018), 103–110.
  [doi:10.3103/S002713221803004X](https://doi.org/10.3103/S002713221803004X).
  — Liouville foliations for billiards on non-convex tables; the direct
  precursor to the reflex-corner / genus-2 case worked out for the confocal
  L in `pseudo_integrable_genus.md` and `bifurcation_atoms.md`. (By this
  project's author.)
- V. A. Moskvin, "Realization of bifurcations of Liouville foliations for
  integrable billiards in non-convex domains," preprint (in Russian), 2022.
  [arXiv:2205.10659](https://arxiv.org/abs/2205.10659). — Billiards in
  non-convex domains bounded by arcs of confocal quadrics and the topology of
  the 3-dimensional bifurcations of their Liouville foliations: the singular
  levels the app's molecule strip marks on the confocal L. (By this project's
  author.)
- A. T. Fomenko and V. V. Vedyushkina, "Billiards and integrable systems,"
  *Russian Math. Surveys* 78:5 (2023), 881–954. — Survey of the
  billiard-as-integrable-system program this whole project is a worked
  example of: how a billiard's Liouville foliation and molecule are built,
  and where pseudo-integrable (reflex-corner) tables fit in.
- A. T. Fomenko and V. A. Kibkalo, "Topology of Liouville foliations of
  integrable billiards on table-complexes," *European Journal of
  Mathematics* 8:4 (2022), 1392. — Billiard "table-complexes" glued from
  several tables; the general framework the confocal L (as a single
  non-convex table) is a small case of.

## Confocal quadric billiards

- S. Tabachnikov, *Geometry and Billiards*, Student Mathematical Library
  vol. 30, AMS, 2005 (freely available from the author's website). —
  Chapter on billiards in conics: the confocal-quadric caustic family, the
  two integrals of motion, and the classical Jacobi/Chasles construction
  this project's `confocal_quadrics.md` and `liouville_tori.md` follow.
- V. V. Kozlov and D. V. Treshchëv, *Billiards: A Genetic Introduction to
  the Dynamics of Systems with Impacts*, Translations of Mathematical
  Monographs vol. 89, AMS, 1991.

## Hooke potential

The literature behind [`hooke_potential.md`](hooke_potential.md).

- Yu. N. Fedorov, "An ellipsoidal billiard with a quadratic potential,"
  *Funct. Anal. Appl.* 35:3 (2001), 199–208.
  [doi:10.1023/A:1012326828456](https://doi.org/10.1023/A:1012326828456). —
  Integrability of the billiard inside an ellipsoid with a Hooke potential
  (Lax pair, theta-function solution); the planar ellipse is its 2D case.
- M. Radnović, "Topology of the elliptical billiard with the Hooke's
  potential," *Theor. Appl. Mech.* 42:1 (2015), 1–9.
  [doi:10.2298/TAM1501001R](https://doi.org/10.2298/TAM1501001R),
  [arXiv:1508.01025](https://arxiv.org/abs/1508.01025). — Caustics,
  bifurcation diagram and Fomenko graphs of the elliptic table with a Hooke
  potential.
- S. E. Pustovoitov, "Topological analysis of a billiard in elliptic ring in
  a potential field," *Fundam. Prikl. Mat.* 22:6 (2019), 201–225; English
  transl. *J. Math. Sci.* 259:5 (2021), 712–729.
  [doi:10.1007/s10958-021-05656-0](https://doi.org/10.1007/s10958-021-05656-0).
  — The annulus between two confocal ellipses with a central Hooke potential.
- S. E. Pustovoitov, "Topological analysis of a billiard bounded by confocal
  quadrics in a potential field," *Sb. Math.* 212:2 (2021), 211–233.
  [doi:10.1070/SM9418](https://doi.org/10.1070/SM9418). — Liouville
  integrability and the complete Fomenko–Zieschang invariants of tables
  bounded by confocal ellipses and hyperbolas with a Hooke potential, at
  every energy level; the reference the app's molecule strip should be
  checked against.
- V. V. Vedyushkina (Fokicheva) and A. T. Fomenko, "Integrable topological
  billiards and equivalent dynamical systems," *Izv. Math.* 81:4 (2017),
  688–733. [doi:10.1070/IM8602](https://doi.org/10.1070/IM8602). — Billiards
  bounded by arcs of confocal quadrics and tables glued from them, their
  Fomenko invariants, and Liouville equivalence with rigid-body systems.
- V. Dragović and M. Radnović, *Poncelet Porisms and Beyond: Integrable
  Billiards, Hyperelliptic Jacobians and Pencils of Quadrics*, Birkhäuser,
  2011. — Integrable billiards in confocal quadrics, caustics and periodic
  trajectories.

## Polygonal and pseudo-integrable billiards

- A. N. Zemlyakov and A. B. Katok, "Topological transitivity of billiards in
  polygons," *Math. Notes* 18:2 (1975), 760–764.
  [doi:10.1007/BF01818045](https://doi.org/10.1007/BF01818045). — The
  invariant surfaces of rational polygonal billiards and their genus; the
  origin of the "genus grows with reflex corners" picture used for the L.

