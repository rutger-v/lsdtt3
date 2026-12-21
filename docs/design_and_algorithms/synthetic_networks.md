# Synthetic river networks (optimal channel networks)

`lsdtt-synthetic-networks` builds river networks as *optimal channel networks*
(OCNs) and turns each one into a steady-state DEM. This page explains what an
OCN is, where the lsdtt3 implementation comes from and how it differs, what the
energy exponent γ does, how to measure the branching of the networks it makes,
and how much the random seed changes them.

For choosing between this tool, `lsdtt-synthetic-surfaces` and `lsdtt-lem`, see
[Choosing a synthetic landscape tool](synthetic_cli_cluster.md). Every parameter
is listed in the
[command-line reference](../cli_reference/cli_reference_lsdtt_synthetic_networks.md)
and by `lsdtt-synthetic-networks -h`.

## 1. What an optimal channel network is

A drainage network on a grid is a spanning tree: every cell drains to exactly
one neighbour, its *receiver*, and every path ends at an outlet. Optimal
channel network theory proposes that natural networks sit near configurations
that minimise the total rate of energy expenditure of the flow
(Rodríguez-Iturbe et al., 1992; Rinaldo et al., 1992; Rodríguez-Iturbe and
Rinaldo, 2001). The energy spent on link *i*, from a cell to its receiver, is
proportional to the discharge *Q*, the slope *S* and the link length *L*
(Strong and Mudd, 2022, their Eq. 4). Writing discharge and slope as power laws
of drainage area *A* reduces this to

$$
E = \sum_i A_i^{\gamma}\, L_i ,
$$

where *A<sub>i</sub>* is the drainage area of cell *i* (in cells) and γ is the
**energy exponent** of the OCN (Strong and Mudd, 2022, their Eqs. 5-6; Goren
and Shelef, 2024, their Eq. 5). An OCN is a tree that is a minimum of *E*
under single *edge flips*: redirecting one cell to a different neighbour
without creating a loop. Networks built this way reproduce the scaling
properties of natural river networks, such as Hack's law and Horton's laws
(Rinaldo et al., 1992; Rodríguez-Iturbe and Rinaldo, 2001).

γ is a property of the network optimisation, set by the user. The literature
links it to how slope and discharge scale with drainage area. With channel
slope *S* ∝ *A*<sup>−θ</sup> (θ the concavity index) and discharge
*Q* ∝ *A*<sup>*c*<sub>Q</sub></sup>, the link energy *L Q S* becomes
*L A*<sup>γ</sup> with γ = *c*<sub>Q</sub> − θ (Strong and Mudd, 2022, their
Eqs. 2-6). Taking discharge proportional to area (*c*<sub>Q</sub> = 1) gives
γ = 1 − θ (Goren and Shelef, 2024, after Sun et al., 1994). These relations
matter only when choosing a realistic γ (Section 4); the generator uses γ
directly and computes no concavity or discharge.

!!! warning "Two different exponents called *c*"
    The discharge-area exponent (Q ∝ A<sup>c</sup>, written *c* by Strong and
    Mudd (2022) and widely in hydrology) is unrelated to the **Tokunaga *c***
    (Section 3), the factor by which the number of side tributaries grows per
    order of offset. On this page the discharge-area exponent is always written
    *c*<sub>Q</sub>, and a plain *c* is always Tokunaga's.

### 1.1 Is lsdtt3's γ the same as Strong and Mudd's γ?

The energy has the same form and γ has the same meaning: lsdtt3 sums Strong
and Mudd's Eq. 5, *L*<sub>i</sub> *A*<sub>i</sub><sup>γ</sup>, over every link,
and Goren and Shelef (2024, their Eq. 5) do the same on an eight-connected
lattice. The problems the energy is applied to differ:

- **What is optimised.** Strong and Mudd minimise the energy of the three links
  of one junction in continuous space, so the junction angles can take any
  value, and they ignore the area that drains into a link along its length.
  lsdtt3 minimises the energy of a whole spanning tree on an eight-connected
  lattice. Every cell is a link, so area grows cell by cell along a channel,
  but links can point in only eight directions, so the junction angles that
  carry γ in Strong and Mudd's analysis cannot vary continuously. In lsdtt3, γ
  acts on the topology and planform of the whole network instead.
- **Units.** lsdtt3 measures *A* in cells and *L* in metres. Changing either
  unit multiplies *E* by a constant and does not change which tree is optimal.
- **One γ everywhere.** lsdtt3 uses one γ for every link. Strong and Mudd find
  that γ inferred from real junctions falls as drainage area grows.
- **Range.** lsdtt3 accepts only 0 < γ < 1. Strong and Mudd's effective
  *c*<sub>Q</sub> of about 1.25 implies γ above 1 where concavity is low
  (Section 4).

Whether an lsdtt3 network built with a γ inferred from real junction angles has
the branching of real networks with that γ has not been tested.

## 2. Where the lsdtt3 code comes from

The code started from **OCNet**, the R package of Carraro et al. (2020), which
generates OCNs by simulated annealing for use in ecology and evolution. lsdtt3
follows OCNet's search:

- **Proposal.** Pick a random non-outlet cell and a random one of its eight
  neighbours; reject the move if that neighbour is already its receiver or the
  move would create a loop.
- **Acceptance.** The Metropolis rule: accept if the energy does not rise, or
  else with probability exp(−Δ*E*/*T*).
- **Cooling.** *T* is held at *T*<sub>0</sub> for the first
  `initial_no_cooling_fraction` of the iterations, then decays as
  *T*<sub>k</sub> = *T*<sub>0</sub> exp(−`cooling_rate` · *k* / *N*), with
  *N* the number of cells.
- **Defaults.** `n_iter` = 40 × rows × columns, `cooling_rate` = 1,
  `initial_no_cooling_fraction` = 0 and γ = 0.5, as in OCNet's `create_OCN`
  (`nIter`, `coolingRate`, `initialNoCoolingPhase`, `expEnergy`). The automatic
  *T*<sub>0</sub> is `temperature_scale` × *E*<sub>0</sub>, with *E*<sub>0</sub>
  the energy of the starting tree; `temperature_scale: 1` is OCNet's choice.
  `temperature_scale: 0` makes the search greedy: only moves that do not raise
  the energy are accepted.

### 2.1 How lsdtt3 differs: diagonal links are longer

OCNet minimises Σ *A<sub>i</sub>*<sup>γ</sup> on an eight-connected lattice,
without the link length. On a four-connected lattice every link has the same
length, so *L<sub>i</sub>* factors out and the two forms are equivalent. On an
eight-connected lattice a diagonal link is √2 times longer than a cardinal one.
Leaving *L<sub>i</sub>* out charges a diagonal step the same as a cardinal step,
so the optimiser gains lateral distance for free and the main channels come out
running diagonally.

lsdtt3 therefore minimises Σ *A<sub>i</sub>*<sup>γ</sup> *L<sub>i</sub>* by
default, with *L* the cell size for a cardinal link and √2 times the cell size
for a diagonal one (`energy_length_weighted: true`). This is the form in
Strong and Mudd (2022) and Goren and Shelef (2024), who also use eight-connected
lattices with longer diagonals. On a 400 × 200 strip draining north-south, the
area-weighted fraction of diagonal flow over channels draining more than 2 km²
falls from 0.937 without the length term to 0.056 with it, and the
north-south fraction rises from 0.062 to 0.944 (recorded in the
`energy_length_weighted` help text).

Two further differences:

- **Starting tree.** With the length term on, the starting tree is a
  shortest-path tree from the outlets on Euclidean link length (Dijkstra's
  algorithm, ties broken by cell index), so the search does not start from
  diagonal paths it would then have to undo. With `energy_length_weighted:
  false` it is a breadth-first tree. The starting tree does not depend on the
  random seed.
- **Topography.** After optimisation the receiver graph is turned into a DEM
  with the chi-based fluvial steady state that `lsdtt-lem` uses, so an OCN and
  a LEM steady state on the same graph and parameters give the same surface
  (see [Landscape evolution modelling](landscape_evolution_modelling.md)).

`energy_length_weighted: false` drops the length term, as OCNet does.

### 2.2 The DEM does not carry the whole graph

Every cell of the DEM is higher than its OCN receiver, but another neighbour
can be lower still, so steepest-descent routing of the DEM gives a different
graph in places. The generator reports the fraction of interior cells whose D8
receiver equals the OCN receiver as `routing_fidelity` in `_ocn_summary.csv`.
In the sweep of Section 5 (512 × 512 cells, temperature 0) it was 0.56 to 0.88,
highest at γ = 0.7 and lowest at γ = 0.9, and almost the same for every seed at
a given γ.

To analyse the network the optimiser actually built, write it out
(`write_arcmap_d8_flowdirection_raster: true`, file
`_ocn_d8_flow_direction.tif`, ArcMap D8 codes) and give it to
`lsdtt-channel-network-analysis` as `arcmap_d8_flowdirection_fname`. That tool
then routes on the OCN's receivers instead of the DEM; with
`boundary_conditions: nnnn` the edges of the square domain are closed and only
the outlet ends the network. The test `unit_flow_d8_imposed_ocn_graph` checks
that every OCN receiver is reproduced this way.

## 3. Statistics of a network's branching

The Strahler order of a channel is 1 at a source and rises by one only where
two or more channels of the highest incoming order meet. A *Strahler channel*
is a maximal run of links of one order. The statistics below are written by
`lsdtt-channel-network-analysis` (`write_tokunaga_summary_data`,
`write_junction_area_ratio_summary`).

- **Order counts N<sub>j</sub>.** The number of Strahler channels of order *j*.
  **Highest order** is the largest *j*.
- **Bifurcation ratio R<sub>B</sub>.** Horton's ratio N<sub>j</sub> /
  N<sub>j+1</sub> (Horton, 1945; Strahler, 1957). Here it is exp(−*b*), with
  *b* the least-squares slope of ln N<sub>j</sub> against *j* over orders 1 to
  the highest order minus one (the top order usually has one channel).
- **Side tributaries and T<sub>ij</sub>.** A channel of order *i* that ends on
  a channel of order *j* > *i* is a *side tributary* of it, unless it is one of
  the order *j* − 1 channels that meet at that channel's upstream junction and
  create it. A lower-order channel entering at that junction is a side
  tributary. T<sub>ij</sub> = N<sub>ij</sub> / N<sub>j</sub> is the mean number
  of order-*i* side tributaries per order-*j* channel (Tokunaga, 1978, as
  formalised by Peckham, 1995).
- **T<sub>k</sub>.** For offset *k* = *j* − *i*: the mean of T<sub>j−k,j</sub>
  over the receiving orders *j* (`mean_t`, written T<sub>1</sub>,
  T<sub>2</sub>, T<sub>3</sub> below), and the pooled ratio
  Σ N<sub>j−k,j</sub> / Σ N<sub>j</sub> (`pooled_t`). A network is
  Tokunaga self-similar when T<sub>k</sub> = *a c*<sup>k−1</sup>
  (Peckham, 1995; Zanardo et al., 2013); *a* sets the number of side
  tributaries one order down and *c* how fast that number grows with offset.
- **Tokunaga a and c.** Two fits are reported. `ols` is least squares of
  ln T<sub>k</sub> on *k* − 1. `poisson` is a maximum-likelihood Poisson
  regression on the counts N<sub>ij</sub> with N<sub>j</sub> as exposure,
  which weights each (*i*, *j*) cell by how much data it holds and gives a
  standard error for ln *c*. With only three to five offsets the two can differ
  a lot on one network (Section 5).
- **Area-ratio statistics.** At every confluence, the ratio *r* of the
  drainage areas of the smaller and larger incoming channels. `median_ratio` is
  its median. `c_equivalent` = R<sub>A</sub><sup>λ</sup>, with R<sub>A</sub>
  the Horton area ratio and λ the exponential rate of the small-*r* tail of
  −ln *r*; it is a model-dependent stand-in for Tokunaga *c*, not an estimate
  of it. These use every junction rather than order classes, and measure how
  area accumulates, not side-branching topology.

Channels whose basin touches an open edge or nodata are left out of the
Tokunaga counts by default (`tokunaga_reject_nodata_edge_channels`), because
their order or tributaries may be truncated. A generated OCN analysed on its
own graph with closed edges has no truncated channels.

## 4. What γ does and a useful range

γ sets how much the energy rewards concentrating flow. The two limits are
explained by Goren and Shelef (2024, their Section 5.2):

- **γ → 1.** *E* tends to the sum over cells of the flow-path length to the
  outlet, which is smallest when every cell drains along a shortest path. The
  optimum is a network of simple, roughly parallel trunks.
- **γ → 0.** *E* no longer depends on the drainage areas, so all trees have
  nearly the same energy and the optimum is poorly defined. At γ = 0.1 this
  limit is not yet reached in lsdtt3: the search still moves far from its
  starting tree (Section 6.1).

The generator accepts 0 < γ < 1. The classical value is 0.5 (Rinaldo et al.,
1992), which corresponds to *c*<sub>Q</sub> = 1 and θ = 0.5.

To tie γ to real rivers, choose a concavity index and a discharge-area exponent
and use γ = *c*<sub>Q</sub> − θ. Concavity indices are usually between about
0.3 and 0.65. Strong and Mudd (2022) quote about 0.3 in arid and about 0.5 in
humid climates (after Getraer and Maloof, 2021). Values near 0.1 occur in arid
landscapes and on fans, and near 0.8 in glacial landscapes. For
*c*<sub>Q</sub>, 1 is the classical OCN assumption, and Strong and Mudd infer an
effective value of about 1.25 from their junction angles:

| θ | γ with *c*<sub>Q</sub> = 1 | γ with *c*<sub>Q</sub> = 1.25 |
|---|---|---|
| 0.1 (arid, fans) | 0.9 | 1.15 (not accepted) |
| 0.3 | 0.7 | 0.95 |
| 0.45 | 0.55 | 0.8 |
| 0.65 | 0.35 | 0.6 |
| 0.8 (glacial) | 0.2 | 0.45 |

Strong and Mudd infer γ mostly between 0.6 and 0.9 from the geometry of about
26 million junctions worldwide. Values from about 0.2 to 0.9 therefore cover
the range in the literature. A glacial concavity does not make a network
glacial: the OCN energy describes fluvial transport, and a low γ only changes
the fluvial network the energy favours.

Section 5 measures what γ does to the branching of lsdtt3's networks.

## 5. Measured effect of γ

### 5.1 How the table was made

The driver is `tests/scripts/run_ocn_gamma_sweep.py` (not part of CTest). For
each γ in 0.1, 0.3, 0.5, 0.7 and 0.9 and each random seed 1 to 10 it:

1. runs `lsdtt-synthetic-networks` on a 512 × 512 grid of 30 m cells with one
   outlet on the south edge (`domain_type: rectangle`, `outlet_mode: single`),
   `temperature_scale: 0` (greedy search), the default `n_iter` (40 × 512²),
   length-weighted energy, and `write_arcmap_d8_flowdirection_raster: true`;
2. runs `lsdtt-channel-network-analysis` on the OCN's own receivers
   (`arcmap_d8_flowdirection_fname`, `boundary_conditions: nnnn`), with
   channels starting at 20 contributing cells
   (`threshold_contributing_pixels: 20`), writing the Tokunaga summary and the
   junction area-ratio summary;
3. computes the statistics of Section 3 for each network, then the mean and
   sample standard deviation over the ten seeds at each γ, and the Spearman
   rank correlation ρ between γ and each statistic over all 50 networks;
4. makes one more network with `n_iter: 1`, which is the starting tree (it
   does not depend on γ or the seed, and one proposed flip changes at most one
   receiver), and compares every network with it (Section 6.1).

The driver writes the parameter files it uses next to the outputs, so every
run can be repeated on its own. To reproduce the table, from the repository
root:

```bash
pixi run python tests/scripts/run_ocn_gamma_sweep.py --bin-dir build --work-dir /tmp/ocn_gamma_sweep
```

The results do not depend on the run: the generator and the analysis are
deterministic for a given seed, and a second complete run of the driver gave
identical values for every network. Generating one 512 × 512 network took about
43 s and analysing it about 0.1 s; the 50 networks took about 12 minutes on
four processes. These timings are from a laptop, whose speed varies with
temperature and power settings; treat them as a guide to scale only.

Smaller networks do not show the trend. On 256 × 256 grids with a
50-cell channel threshold the networks reach only Strahler order 4, *c* is
fitted to three offsets, and the highest offset rests on two or three order-4
channels; two seeds at each γ gave values that looked unrelated to γ.

### 5.2 Results

Mean ± standard deviation over ten seeds; ρ is the Spearman rank correlation
with γ over all 50 networks.

| Statistic | γ = 0.1 | γ = 0.3 | γ = 0.5 | γ = 0.7 | γ = 0.9 | ρ |
|---|---|---|---|---|---|---|
| Highest Strahler order | 6.0 ± 0.0 | 6.0 ± 0.0 | 5.8 ± 0.4 | 5.9 ± 0.3 | 5.2 ± 0.4 | −0.58 |
| Channels of the highest order | 1.3 ± 0.5 | 1.4 ± 0.5 | 1.6 ± 0.8 | 1.2 ± 0.6 | 2.7 ± 0.9 | 0.34 |
| Bifurcation ratio R<sub>B</sub> | 4.85 ± 0.19 | 5.24 ± 0.25 | 5.30 ± 0.27 | 5.52 ± 0.25 | 6.17 ± 0.43 | 0.82 |
| T<sub>1</sub> (mean over *j*) | 1.56 ± 0.22 | 1.54 ± 0.25 | 1.71 ± 0.55 | 1.43 ± 0.36 | 2.07 ± 0.39 | 0.19 |
| T<sub>2</sub> (mean over *j*) | 5.06 ± 0.74 | 6.02 ± 0.75 | 7.08 ± 1.13 | 8.02 ± 1.28 | 9.63 ± 1.90 | 0.84 |
| T<sub>3</sub> (mean over *j*) | 10.3 ± 1.1 | 11.5 ± 1.6 | 13.6 ± 2.1 | 15.4 ± 1.8 | 20.4 ± 2.7 | 0.89 |
| T<sub>1</sub> (pooled) | 1.38 ± 0.10 | 1.27 ± 0.06 | 1.12 ± 0.06 | 1.13 ± 0.07 | 1.51 ± 0.16 | −0.05 |
| T<sub>2</sub> (pooled) | 6.59 ± 0.40 | 9.03 ± 0.78 | 8.23 ± 0.86 | 7.94 ± 1.25 | 11.42 ± 2.45 | 0.55 |
| Tokunaga *c*, Poisson | 2.61 ± 0.11 | 2.77 ± 0.18 | 3.10 ± 0.39 | 3.19 ± 0.30 | 3.44 ± 0.40 | 0.76 |
| Tokunaga *a*, Poisson | 1.74 ± 0.10 | 1.83 ± 0.08 | 1.56 ± 0.06 | 1.54 ± 0.10 | 1.98 ± 0.15 | 0.04 |
| Tokunaga *c*, OLS | 1.85 ± 0.20 | 1.67 ± 0.27 | 1.93 ± 0.11 | 2.07 ± 0.07 | 2.12 ± 0.20 | 0.66 |
| Tokunaga *a*, OLS | 2.18 ± 0.19 | 2.59 ± 0.52 | 2.54 ± 0.46 | 2.39 ± 0.37 | 3.08 ± 0.39 | 0.48 |
| Area-ratio `c_equivalent` | 2.58 ± 0.10 | 2.85 ± 0.19 | 2.75 ± 0.25 | 2.42 ± 0.20 | 2.74 ± 0.24 | −0.07 |
| Median area ratio | 0.072 ± 0.004 | 0.056 ± 0.004 | 0.067 ± 0.007 | 0.083 ± 0.010 | 0.066 ± 0.014 | 0.12 |
| Routing fidelity of the DEM | 0.613 ± 0.001 | 0.668 ± 0.001 | 0.807 ± 0.002 | 0.880 ± 0.003 | 0.558 ± 0.002 | 0.00 |

What the table shows:

- T<sub>2</sub>, T<sub>3</sub>, the bifurcation ratio and the Poisson fit of
  *c* rise at every step of γ. Larger γ gives more side tributaries per
  channel: from γ = 0.1 to 0.9, T<sub>2</sub> and T<sub>3</sub> both roughly
  double.
- The highest Strahler order falls at γ = 0.9, and more networks end in two
  or three channels of the top order meeting at the outlet.
- T<sub>1</sub>, Tokunaga *a*, the pooled T<sub>k</sub> and the area-ratio
  statistics show no consistent trend with γ.
- The OLS fit of *c* is lower than the Poisson fit and follows γ less closely,
  because the noisy T<sub>1</sub> sets its intercept and three to five
  offsets set its slope.
- At a fixed γ the seed-to-seed standard deviation of Poisson *c* (0.11 to
  0.40) is comparable to the step between neighbouring γ values (0.1 to 0.3).
  A single network cannot be placed reliably at its γ from *c* alone.

When γ is used to spread networks across a range of branching, T<sub>2</sub>,
T<sub>3</sub> and R<sub>B</sub>, measured on each network's own graph, are
better covariates than γ itself or the OLS *c*.

## 6. The random seed

`random_seed` drives only the search: which cell and which neighbour are
proposed at each iteration, and, at a temperature above zero, the draws of the
Metropolis rule. The starting tree is the same for every seed (Section 2.1).
Different seeds therefore give different networks on the same domain with the
same settings, as with OCNet, where Carraro et al. (2020) note that many
replicates can be generated for one area. A given seed always gives the same
network.

How different are the networks? The driver compares each seed with seed 1 at
the same γ: the fraction of cells whose receiver is the same, over all cells
except the outlet, and over channel cells (cells with at least 20 contributing
cells in both networks). Mean, with the range over seeds 2 to 10:

| γ | Same receiver, all cells | Same receiver, channel cells |
|---|---|---|
| 0.1 | 0.259 (0.257-0.261) | 0.393 (0.388-0.402) |
| 0.3 | 0.230 (0.228-0.233) | 0.374 (0.362-0.380) |
| 0.5 | 0.199 (0.193-0.203) | 0.369 (0.348-0.385) |
| 0.7 | 0.178 (0.170-0.188) | 0.379 (0.343-0.407) |
| 0.9 | 0.221 (0.205-0.234) | 0.423 (0.391-0.461) |

Two seeds share the receiver of only about a fifth of the cells and two fifths
of the channel cells, so the networks are different in detail everywhere. The
branching statistics are much more stable: at γ = 0.5 the standard deviation
over seeds is 5 % of the mean for R<sub>B</sub>, 13 % for Poisson *c* and
16 % for T<sub>2</sub> (Section 5.2). Use several seeds per setting and report
the spread. With ten seeds the standard error of a mean (standard deviation /
√10) is smaller than most of the steps between neighbouring γ in Section 5.2,
but not all: for R<sub>B</sub> the step from γ = 0.3 to 0.5 (0.06) is smaller
than the standard error (about 0.08).

### 6.1 How far the search moves from the starting tree

The starting tree is a shortest-path tree, so on the square domain it is a fan
of nearly straight paths converging on the outlet. Analysed in the same way as
the networks of Section 5, it reaches only Strahler order 3: 1459 first-order
channels, 4 of order 2 and one of order 3. The driver compares every network
with it: the fraction of cells whose receiver is the same, over all cells
except the outlet and over channel cells (at least 20 contributing cells in
both). Mean, with the range over the ten seeds:

| γ | Same receiver as the starting tree, all cells | Channel cells |
|---|---|---|
| 0.1 | 0.019 (0.019-0.020) | 0.137 (0.134-0.140) |
| 0.3 | 0.048 (0.047-0.048) | 0.360 (0.354-0.368) |
| 0.5 | 0.056 (0.055-0.057) | 0.303 (0.294-0.317) |
| 0.7 | 0.079 (0.078-0.080) | 0.255 (0.247-0.262) |
| 0.9 | 0.186 (0.184-0.188) | 0.259 (0.251-0.264) |

At every γ the search replaces most of the starting tree, and least of it at
γ = 0.9, where the optimum is closest to a shortest-path tree (Section 4).
Over all cells, two networks from different seeds share more receivers with
each other (Section 6) than either shares with the starting tree. These
numbers measure only cell-by-cell agreement; whether the starting tree still
shapes the large-scale layout of the network, such as where the main trunks
run, has not been measured.

The sweep above used `temperature_scale: 0`. With a positive
`temperature_scale` (the default, 1, is OCNet's starting temperature) moves
that raise the energy are also accepted early in the search, so the seed
affects the search more; that case was not measured here.


## References

- Carraro, L., Bertuzzo, E., Fronhofer, E.A., Furrer, R., Gounand, I.,
  Rinaldo, A., and Altermatt, F. (2020). Generation and application of river
  network analogues for use in ecology and evolution. *Ecology and Evolution*
  10(14), 7537-7550. <https://doi.org/10.1002/ece3.6479>. OCNet; the source of
  the annealing scheme and its defaults.
- Getraer, A., and Maloof, A.C. (2021). Climate-driven variability in runoff
  erosion encoded in stream network geometry. *Geophysical Research Letters*
  48, e2020GL091777. <https://doi.org/10.1029/2020GL091777>. Cited through
  Strong and Mudd (2022) for concavity in arid and humid climates.
- Goren, L., and Shelef, E. (2024). Channel concavity controls planform
  complexity of branching drainage networks. *Earth Surface Dynamics* 12,
  1347-1369. <https://doi.org/10.5194/esurf-12-1347-2024>. Length-weighted OCN
  energy on an eight-connected lattice (their Eq. 5) and the γ → 0 and γ → 1
  limits (their Section 5.2).
- Horton, R.E. (1945). Erosional development of streams and their drainage
  basins: hydrophysical approach to quantitative morphology. *Geological Society
  of America Bulletin* 56(3), 275-370.
- Peckham, S.D. (1995). New results for self-similar trees with applications to
  river networks. *Water Resources Research* 31(4), 1023-1029.
  <https://doi.org/10.1029/94WR03155>. The Tokunaga generators T<sub>k</sub>.
- Rinaldo, A., Rodríguez-Iturbe, I., Rigon, R., Bras, R.L., Ijjász-Vásquez, E.,
  and Marani, A. (1992). Minimum energy and fractal structures of drainage
  networks. *Water Resources Research* 28(9), 2183-2195.
  <https://doi.org/10.1029/92WR00801>.
- Rodríguez-Iturbe, I., Rinaldo, A., Rigon, R., Bras, R.L., Marani, A., and
  Ijjász-Vásquez, E. (1992). Energy dissipation, runoff production, and the
  three-dimensional structure of river basins. *Water Resources Research*
  28(4), 1095-1103. <https://doi.org/10.1029/91WR03034>.
- Rodríguez-Iturbe, I., and Rinaldo, A. (2001). *Fractal River Basins: Chance
  and Self-Organization*. Cambridge University Press. ISBN 9780521004053.
- Strahler, A.N. (1957). Quantitative analysis of watershed geomorphology.
  *Transactions, American Geophysical Union* 38(6), 913-920.
- Strong, C.M., and Mudd, S.M. (2022). Explaining the climate sensitivity of
  junction geometry in global river networks. *Proceedings of the National
  Academy of Sciences* 119(50), e2211942119.
  <https://doi.org/10.1073/pnas.2211942119>. Link energy E ∝ L Q S (their
  Eq. 4) reducing to L A<sup>γ</sup> (Eq. 5), γ = *c* − θ with *c* the
  discharge-area exponent, written *c*<sub>Q</sub> here (Eq. 6), γ inferred
  from global junction geometry, and an effective *c*<sub>Q</sub> of about
  1.25.
- Sun, T., Meakin, P., and Jøssang, T. (1994). The topography of optimal
  drainage basins. *Water Resources Research* 30, 2599-2610.
  <https://doi.org/10.1029/94WR01050>.
- Tokunaga, E. (1978). Cited here through Peckham (1995) and Zanardo et al.
  (2013), who give the definitions used.
- Zanardo, S., Zaliapin, I., and Foufoula-Georgiou, E. (2013). Are American
  rivers Tokunaga self-similar? New results on fluvial network topology and its
  climatic dependence. *Journal of Geophysical Research: Earth Surface* 118,
  166-183. <https://doi.org/10.1029/2012JF002392>.
