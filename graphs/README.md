# Graph rewriting experiments

<p align="center">
  <img src="outputs/foam_coarsening.gif" alt="2D foam coarsening via local T1 and T2 rewrites" width="56%">
  <br>
  <em>A 2D soap froth coarsening on a periodic torus. Amber grains (fewer than six sides) shrink and vanish, while blue grains (more than six sides) grow.</em>
</p>

Four small experiments in local graph rewriting. In each one a network changes only through small local moves, such as copying a vertex's neighbourhood, flipping a bond, swapping two touching cells or linking two nearby beads. Large-scale structure appears that no single move was aiming for. This is the same idea behind agent-based models: simple local rules, collective behaviour.

Each script writes out its own rewrite rules instead of using a generic rewriting engine, so you can see which local move produces which global effect. The first experiment is pure combinatorics, and the other three are simple physical models.

| Script | System | Local rule | What emerges |
| :--- | :--- | :--- | :--- |
| `batteries.py` | Fault-tolerant testing puzzle | Neighbourhood cloning, then clique balancing | Any valid graph simplifies to near-equal cliques |
| `defects.py` | Triangular and hexagonal lattices | Diagonal bond flips and 90° Stone–Wales rotations | Dislocation glide, pair annihilation, dipole separation |
| `coarsening.py` | 2D foam on a torus | Edge-length relaxation, T1 swaps, T2 removal | Fewer, larger grains and less total boundary |
| `sol_gel.py` | Diffusing 2D polymer chains | Cross-link nearby beads (at most one link per bead) | Sharp switch from free chains (sol) to one spanning network (gel) |

---

## 1. The battery problem (`batteries.py`)

You have $n$ batteries, $g$ of them good, and a torch that needs two good ones. What is the fewest pairs you must test to guarantee the torch lights?

Treat each battery as a vertex and each tested pair as an edge. A testing graph is valid when it has no independent set of size $g$, so $\alpha(G) \le g - 1$. If it had one, an adversary could put all $g$ good batteries on pairs you never tested together. The script starts from any valid graph and simplifies it with two rules.

**Rule A (local cloning).** Pick an edge $(u, v)$ with different closed neighbourhoods and $\deg(u) \le \deg(v)$, preferring strict degree drops, and set $N[v] \leftarrow N[u]$, so that $v$ copies $u$'s test schedule. This is Zykov's symmetrisation, which clones a vertex onto a non-adjacent one, applied in the complement graph.

**Rule B (global balancing).** Once the graph is a disjoint union of cliques, move a vertex from a larger clique to a smaller one (or into an empty slot, up to $g - 1$ cliques) whenever their sizes differ by at least 2.

Every valid 8-battery graph ($g = 4$) reduces to $K_3 \cup K_3 \cup K_2$, which is 7 tests. Every valid 13-battery graph ($g = 5$) reduces to $K_4 \cup K_3 \cup K_3 \cup K_3$, which is 15 tests.

<p align="center">
  <img src="outputs/batteries_8_steps.png" alt="Step-by-step reduction of an 8-battery testing graph" width="96%">
  <br>
  <em>Each step in reducing a random valid 8-battery graph to K₃ ∪ K₃ ∪ K₂ (7 tests). Red edges mark Rule A clones and orange nodes mark Rule B moves.</em>
</p>

<details>
<summary>Why the rules preserve validity, always halt, and extend to 13 batteries</summary>

- **Validity:** $(u, v)$ stays an edge, so no independent set can contain both. Swapping $v$ for $u$ in any independent set shows $\alpha(G)$ never increases.
- **Termination:** strict Rule A steps lower $|E(G)|$. When none remain, every connected component is regular, and each equal-degree clone strictly increases $\sum \deg(v)^2$ while keeping $|E|$ fixed. Each Rule B move strictly lowers $|E|$.
- **Confluence:** Rule A alone is not confluent. It stops at a disjoint union of cliques, but different choices reach different partitions. Adding Rule B gives a single optimal normal form, which is Turán's bound.

<p align="center">
  <img src="outputs/batteries_13_steps.png" alt="Step-by-step reduction of a 13-battery testing graph" width="96%">
  <br>
  <em>The same two rules on 13 batteries with 5 good (α ≤ 4), reducing to K₄ ∪ K₃ ∪ K₃ ∪ K₃ (15 tests).</em>
</p>

</details>

---

## 2. Dislocations and Stone–Wales defects (`defects.py`)

This is a **topological model** of defect motion, not an elasticity simulation. Spring relaxation is used only to keep the drawings clear.

On a triangular lattice (interior degree 6), a diagonal bond flip moves a 5–7 dislocation core one spacing along the glide plane. On a 3-valent honeycomb lattice, a 90° Stone–Wales rotation turns four hexagons into a 5–7–7–5 core. Repeating it splits that core into two 5–7 cores that glide apart.

The two are closely related: a Stone–Wales rotation on the honeycomb is the planar dual of a diagonal bond flip on the triangular lattice.

<table>
  <tr>
    <td align="center" width="52%">
      <img src="outputs/dislocation_annihilation.gif" alt="5-7 and 7-5 dislocation annihilation" width="100%">
      <br>
      <em>Two opposite cores (5–7 and 7–5) glide together on a 14×8 triangular lattice and annihilate in one flip, restoring all-6 coordination.</em>
    </td>
    <td align="center" width="48%">
      <img src="outputs/stone_wales.gif" alt="Iterated Stone-Wales nucleation and dipole glide" width="100%">
      <br>
      <em>Repeated 90° bond rotations on a honeycomb sheet nucleate a 5–7–7–5 defect and glide its two 5–7 halves apart.</em>
    </td>
  </tr>
</table>

<details>
<summary>More context and single-core glide</summary>

Sliding one whole crystal plane over another would mean breaking every bond across the plane at once. Moving a 5–7 core one bond flip at a time shifts the upper half of the crystal by one lattice spacing (a unit Burgers vector, $|\mathbf{b}| = 1$) while rewiring only one bond per step.

On carbon sheets such as graphene, covalent bonds resist dangling ends, so repeated Stone–Wales rotations offer a way to nucleate and separate 5–7 dislocations while every atom stays three-coordinated.

<table>
  <tr>
    <td align="center" width="50%">
      <img src="outputs/dislocation_glide.gif" alt="Single 5-7 dislocation glide" width="100%">
      <br>
      <em>One 5–7 core crossing the glide plane shifts the green reference column right by one lattice spacing.</em>
    </td>
    <td align="center" width="50%">
      <img src="outputs/stone_wales.png" alt="Stone-Wales static 4-panel sequence" width="100%">
      <br>
      <em>Four key frames of the Stone–Wales sequence, from pristine hexagons to two separated 5–7 cores.</em>
    </td>
  </tr>
</table>

</details>

---

## 3. Foam and grain coarsening (`coarsening.py`)

A 2D cellular network on a periodic torus $[0, L_x) \times [0, L_y)$ relaxes its vertices to minimise total edge length $E = \sum \ell_e$. Two local moves handle changes in topology:

- A **T1 swap** rotates any shrinking edge by $90^\circ$, so the two flanking grains meet.
- A **T2 move** collapses a shrinking three-sided grain to a point.

Over 1,600 steps the froth coarsens. Grains vanish, so the mean grain area $\langle A \rangle$ rises. The more telling result is per grain: the area change rate $dA/dt$ grows linearly with $(n - 6)$ and crosses zero near six sides, as the von Neumann–Mullins law says it should.

<p align="center">
  <img src="outputs/foam_results.png" alt="Mean grain area over time and area growth rate against n minus 6" width="94%">
  <br>
  <em>Left: mean grain area rises as small grains vanish. Right: the per-grain rate dA/dt increases linearly with (n − 6) and crosses zero near six sides.</em>
</p>

<details>
<summary>Snapshots, why grains coarsen, and why magnetic domains are different</summary>

The interior angles of a straight-sided $n$-gon average $(1 - 2/n)\pi$. Grains with fewer than six sides have angles sharper than the $120^\circ$ that three-way junctions prefer, so they shrink. Grains with more than six sides have wider angles and grow.

<p align="center">
  <img src="outputs/foam_coarsening.png" alt="Four foam snapshots and macroscopic curves" width="96%">
  <br>
  <em>Top: four snapshots from the initial disordered froth to a coarse network. Bottom: grain count, mean area and total boundary length over time.</em>
</p>

**Why this doesn't carry over to magnetic domains.** Magnetic domains look like grains separated by walls that cost energy, but wall tension alone leaves out most of the physics of a ferromagnet:

- **Long-range interactions:** every magnetic dipole interacts with every other through the stray field, not just its neighbours.
- **Demagnetising effects:** one uniform domain has high stray-field energy, so splitting into stripes or closure domains is often favoured over coarsening.
- **Exchange and anisotropy:** wall width and energy depend on the crystal's easy axes, so walls are not isotropic soap films.
- **Pinning and applied fields:** defects pin domain walls (causing hysteresis), and an external field adds a bulk energy term that moves walls regardless of curvature.

</details>

---

## 4. Sol–gel transition (`sol_gel.py`)

Forty-five flexible chains of 6 beads diffuse in a 2D box, with Brownian motion, springs along each chain and soft-core repulsion between beads.

**The rewrite rule.** Each bead can form at most one cross-link. When two beads that can both still bond come within a capture radius $r_c$, they form a new spring bond with a small reaction probability.

As cross-links accumulate, the system passes through a percolation threshold. The fraction of beads in the largest cluster ($S_{\max}/N$) rises steeply while the mean size $\chi$ of the finite clusters peaks.

<table>
  <tr>
    <td align="center" width="46%">
      <img src="outputs/sol_gel.gif" alt="Animated 2D polymer gelation" width="100%">
      <br>
      <em>Free grey chains link through gold cross-links into one box-spanning red gel.</em>
    </td>
    <td align="center" width="54%">
      <img src="outputs/sol_gel_results.png" alt="Largest cluster fraction and chi against cross-link density" width="100%">
      <br>
      <em>Averaged over 10 runs, S<sub>max</sub>/N rises steeply where the finite cluster size χ peaks.</em>
    </td>
  </tr>
</table>

<details>
<summary>Bridges and loops, and the full snapshot panel</summary>

Early cross-links nearly all bridge two separate molecules and grow the clusters. Once the spanning gel exists, new bonds increasingly close loops inside it, which stiffens the gel without raising $S_{\max}/N$.

<p align="center">
  <img src="outputs/sol_gel.png" alt="Polymer snapshots and bridging vs loop curves" width="96%">
  <br>
  <em>Top: four stages from liquid sol to spanning gel. Bottom: the transition curves, with cumulative inter-cluster bridges and intra-cluster loops.</em>
</p>

</details>

---

## Run it

Requires Python 3.10+.

```bash
cd graphs
pip install -r requirements.txt
```

Run everything at once, or run individual scripts. The random ones take a `--seed` so results are reproducible.

| Command | Files written to `outputs/` | Approx. runtime |
| :--- | :--- | :--- |
| `python make_figures.py --seed 42` | All the PNGs and GIFs above | 15–25 s |
| `python batteries.py --seed 42` | `batteries_8_steps.png`, `batteries_13_steps.png` | 2 s |
| `python defects.py` | `dislocation_glide.gif`, `dislocation_annihilation.gif`, `dislocation_glide_and_annihilation.png`, `stone_wales.gif`, `stone_wales.png` | 5 s |
| `python coarsening.py --seed 42` | `foam_coarsening.gif`, `foam_coarsening.png`, `foam_results.png` | 6 s |
| `python sol_gel.py --seed 42` | `sol_gel.gif`, `sol_gel.png`, `sol_gel_results.png` | 6 s |

Runtimes are approximate and depend on your machine. The figures in this README were generated with `--seed 42`.

## Future work

- **T1 threshold and foam arrest:** change the T1 edge-length threshold and see how it affects the coarsening rate, and whether very strict thresholds jam the froth in metastable states.
- **Other cross-linking rules:** compare trivalent junctions (one cross-link per bead) with higher functionality, or with reversible bonds that can break as well as form.
- **Obstacles in crystal glide:** add fixed impurity atoms to `defects.py` to watch a gliding 5–7 dislocation stall, or stack several 5–7 cores vertically to form a discrete tilt boundary.