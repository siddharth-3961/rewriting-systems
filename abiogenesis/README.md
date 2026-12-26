# Autocatalytic polymer chemistry (`abiogenesis/`)

<p align="center">
  <img src="outputs/rewriting_micro_macro.gif" alt="Micro-to-macro string-rewriting polymer reactor" width="88%">
  <br>
  <em>A compact Gillespie simulation of the Host–Parasite chemistry. Cyan (A) and amber (B) monomers ligate and cleave in a well-mixed soup while the macro populations and symbolic rewrite log update in real time.</em>
</p>

A lightweight Kauffman-style autocatalytic polymer reactor built as a stochastic string-rewriting system. Molecules are short strings over $\{A, B\}$ that undergo two local rewrite moves—ligation ($X + Y \to XY$) and cleavage ($XY \to X + Y$)—inside an open chemostat with monomer inflow and uniform washout. Specific polymers catalyse specific ligations, and every internal reaction strictly conserves $A$ and $B$ atoms.

On top of this reactor, two ecological experiments explore how finite monomer budgets turn simple local string rewrites into macroscopic population dynamics: driven regime shifts under periodic droughts, and autonomous Lotka–Volterra oscillations caused by a molecular parasite.

| Experiment / Module | System | Local rewrite rules | What emerges |
| :--- | :--- | :--- | :--- |
| `reactor.py` | Open polymer chemostat | Exact Gillespie SSA for ligation, cleavage, inflow, washout | Strict internal $A/B$ atom conservation with finite carrying capacity |
| `raf.py` | Autocatalytic set detector | Hordijk–Steel maxRAF pruning algorithm | Automatically identifies which self-sustaining cycles are alive |
| Experiment 1 (`experiments.py`) | Generalist vs. Specialist | Competing $\{AB, BA\}$ and $\{AA, BB\}$ cycles under periodic droughts | Driven boom-and-bust regime shifts between $r$- and $K$-strategists |
| Experiment 2 (`experiments.py`) | Host vs. Molecular Parasite | Host $\{AB, BA\}$ + selfish polymer $ABA$ hijacking $AB$ | Autonomous predator–prey limit cycles under constant inflow |
| `animate.py` | Micro-to-macro visualiser | Individual Gillespie ligation and cleavage events | Synchronised 2D molecular soup, population plot, and rewrite log |

---

## 1. Feast–famine ecology (`exp1_feast_famine.png`)

Two two-member autocatalytic cycles compete for the same shared pool of $A$ and $B$ monomers:

- **Generalist ($G = \{AB, BA\}$):** fast catalysed ligation, but fragile (high cleavage rate $\delta_G$).
- **Specialist ($S = \{AA, BB\}$):** slower effective synthesis, but hardy (low cleavage rate $\delta_S \ll \delta_G$).

Inflow alternates between **feast** and **drought** windows while washout $D$ continues. During feast windows, free monomers are abundant and the fast generalist dominates the reactor. During droughts, free monomer counts drop below the generalist's break-even threshold, causing $G$ to crash while the hardy specialist survives and takes over.

<p align="center">
  <img src="outputs/exp1_feast_famine.png" alt="Feast-famine ecology time series, phase portrait, and catalytic network" width="96%">
  <br>
  <em>Top: Generalist (blue) and Specialist (green) populations across alternating feast and shaded drought windows. Bottom left: driven regime-shift loop in $(G, S)$ phase space. Bottom right: catalytic network (dashed red arrows show catalysis).</em>
</p>

<details>
<summary>Why the crossover happens and how RAF detection inspects it</summary>

For symmetric monomer counts $M = [A] = [B]$, each cycle's per-catalyst net growth rate scales as $r_i(M) = k_i M^2 - (D + \delta_i)$, giving a clean crossover threshold:

$$M_{\text{cross}} = \sqrt{\frac{\delta_G - \delta_S}{k_G - k_S}}$$

Above $M_{\text{cross}}$, $G$ outgrows $S$; below it, $S$ outlasts $G$. A tiny spontaneous background ligation rate ($k_{\text{spont}}$) allows either cycle to re-nucleate after a crash. At any time snapshot, `raf.py` runs Hordijk and Steel's maximal **RAF** (Reflexively Autocatalytic and Food-generated) pruning algorithm to report which cycles are genuinely sustaining themselves from the food set $\{A, B\}$.

</details>

---

## 2. Autonomous parasite limit cycle (`exp2_parasite_cycle.png`)

In the second experiment, monomer inflow is held **constant**. The Host cycle $H = \{AB, BA\}$ is paired with a single selfish polymer, $P = ABA$, governed by one extra rewrite rule:

$$AB + A \xrightarrow{\text{cat } ABA} ABA$$

Because $ABA$ consumes the host polymer $AB$ as its building block and catalyses only its own formation, it acts as a molecular parasite. No external forcing is needed to produce oscillations: the host booms, $ABA$ explodes and drains $AB$, the host collapses, $ABA$ starves and washes out, and the refilling monomer pool lets the host rebound.

<p align="center">
  <img src="outputs/exp2_parasite_cycle.png" alt="Host-parasite autonomous limit cycle, phase portrait, and catalytic network" width="96%">
  <br>
  <em>Top: autonomous host–parasite oscillations under constant monomer inflow. Bottom left: Lotka–Volterra limit cycle in $(H, P)$ phase space. Bottom right: Host RAF cycle with the selfish parasite $ABA$ attached.</em>
</p>

<details>
<summary>Connection to Lotka–Volterra dynamics and origins of life</summary>

Under mass-action kinetics, the host $H$ and parasite $P$ follow predator–prey dynamics:

$$\dot{H} \approx k_H [A][B] H - k_P [A] H P - (D + \delta_H) H$$
$$\dot{P} \approx k_P [A] H P - (D + \delta_P) P$$

In prebiotic chemistry, this is a central obstacle to abiogenesis: any autocatalytic network in a well-mixed soup is vulnerable to shorter, faster-replicating parasites that siphon monomers without contributing catalysis.

</details>

---

## Run it

Requires Python 3.10+.

```bash
cd abiogenesis
pip install -r requirements.txt
python run.py
```

Running `python run.py` verifies exact internal $A/B$ atom conservation, runs both experiments, prints active RAF snapshots to the console, and writes all outputs to `outputs/`.

| File written to `outputs/` | Description |
| :--- | :--- |
| `exp1_feast_famine.png` | Time series, $(G, S)$ phase portrait, and catalytic network for Experiment 1 |
| `exp2_parasite_cycle.png` | Time series, $(H, P)$ phase portrait, and catalytic network for Experiment 2 |
| `rewriting_micro_macro.gif` | Animated micro-to-macro rewriting simulation of the Host–Parasite soup |

## Future work

- **Protocells and compartmentalisation:** run the exact same Host + Parasite chemistry inside a population of simple dividing compartments (protocells that split at a size threshold) to show how membranes solve the free-rider problem.
- **Random Kauffman networks:** replace the curated cycles with sparse random catalysis over longer $\{A, B\}$ polymers and use `raf.py` to detect emergent autocatalytic sets *de novo*.
- **Asymmetric resource pulses:** alternate $A$-rich and $B$-rich inflows instead of symmetric droughts to test whether $A$-biased and $B$-biased specialists can coexist.