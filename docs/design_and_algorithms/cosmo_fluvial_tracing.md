# Cosmogenic tracing of sand through fluvial storage

!!! warning "Experimental"
    `lsdtt-cosmo-storage` is **experimental**. Its models, parameters and
    output files may still change. It is installed with lsdtt3 (the `pip`
    package and the release bundles) like the other tools. Every parameter is
    listed in the
    [command-line reference](../cli_reference/cli_reference_lsdtt_cosmo_storage.md).

This page explains what `lsdtt-cosmo-storage` models, the scenarios it can
run, the equations each scenario uses, and how to set each one up. Every
scenario has a parameter file you can copy. Read
[Cosmogenic nuclides in lsdtt3](cosmogenic_nuclides.md) first: this tool
reuses its production model, scaling and muon schemes, and basin-averaged
inversion.

Equations use the conventions of that page: effective (mass) depths z and
attenuation lengths Γ in g cm⁻², effective erosion rates ε in
g cm⁻² yr⁻¹, decay constants λ in yr⁻¹, concentrations N in atoms per gram
of quartz. A depth d in metres of material of density ρ (kg m⁻³) is the mass
depth z = d ρ / 10.

---

## 1. The question

A detrital Be-10 erosion rate assumes that the sand in a sample went straight
from the hillslope to the sample point. Sand that, in reality, sat in a valley store on the
way (a hollow, a debris-flow deposit, a floodplain, a gravel bar) kept
accumulating nuclides if it was shallow. If it was deep, it lost C-14 to
decay faster than muons could replace it. If that sample is then inverted to an erosion rate assuming steady erosion (which 
is what almost all erosion calculators do) then the resultant inferred erosion rate will be biased. 

`lsdtt-cosmo-storage` asks two questions:

1. How large is that bias for a given landscape and storage model?
2. Can paired in situ **C-14 and Be-10** detect it, where Be-10 alone cannot? This also partially relates to a separate question: the 10Be/14C pair can be used to detect changes in erosion rate, but will the storage effect make the transient effect undetectable?

C-14 (half-life 5.7 kyr) responds to storage on the timescale of the storage
itself; Be-10 (1.39 Myr) barely decays. In pure end-members:

- **shallow storage** raises Be-10 and lowers C-14/Be-10;
- **deep, long storage** lowers C-14/Be-10 with little change in Be-10.
  Muons keep producing both nuclides under tens of metres of fill, and
  C-14 has the larger muon share of production. But C-14 also decays on
  the storage timescale: under deep fill it relaxes towards the local
  muogenic equilibrium P₁₄(z)/λ₁₄, below what the sand inherited. Be-10
  barely decays and keeps gaining atoms from muon production, so it
  changes little or rises slightly. C-14 therefore falls by less than
  decay alone would give, but still falls relative to Be-10;
- **landslide sand** from depth lowers Be-10 strongly, and moves the ratio
  up or down depending on landslide depth, erosion rate and site;
- **a step change in erosion rate** moves both along its own transient path.

So storage and the other processes may be told apart by the *direction* in
which they move a sample in (Be-10, C-14/Be-10) space. Whether that still
holds once stored sand is mixed with sand that was never stored is what the
network scenarios measure. Every result is reported for the pair and for
Be-10 alone.

---

## 2. Shared machinery

### 2.1 Production and the closed forms

Production at a site is reduced to four pathways (spallation and three muon
terms), each with a surface rate P_i and attenuation length Γ_i, set by
`scaling_scheme` and `muon_scheme` exactly as in `lsdtt-cosmo-prediction`
(see [the production model](cosmogenic_nuclides.md#2-the-production-model)).
All the storage models use the same three closed forms. This form has been tested extensively against full integration of muon production against depth. 

**Steady erosion** (Lal 1991), the concentration a source delivers at its
surface:

```
N_ss = Σ_i P_i Γ_i / (ε + Γ_i λ)
```

**Burial** at a fixed mass depth z for time t, from a starting
concentration N₀ (the exact solution of dN/dt = Σ_i P_i e^(−z/Γ_i) − λN):

```
N(t) = N₀ e^(−λt) + Σ_i P_i e^(−z/Γ_i) (1 − e^(−λt)) / λ
```

**Depth averages.** A store, layer or landslide that is well mixed over a
thickness h produces, per unit mass, the depth average of the profile:

```
P̄(z_top, h) = Σ_i P_i (Γ_i / h) [e^(−z_top/Γ_i) − e^(−(z_top + h)/Γ_i)]
```

These equations form the basis of all the cosmogenic routines in lsdtt3, and scenarios are built on tracking "pachages" of sediment that obey these equations. 

### 2.2 Stratigraphy

We include different sediment stores in the various scenarios. These are basically sediment stored in channel beds, floodplains and terraces ("event fill"), and hillslope colluvial deposits ("hollows"). 

`reach_capacity`, hollows and `event_fill` keep their stores as stacks of
dated deposits. Inside one deposit, at mass depth ζ below the deposit's own
top, each nuclide is

```
N(ζ) = a + Σ_i b_i e^(−ζ/Γ_i)
```

with a the inherited concentration (sand arrives well mixed) and b_i what
the deposit has produced by pathway i. This form is exact under the three
things that happen to a deposit:

```
time dt under overburden D:   a   ← a e^(−λ dt)
                              b_i ← b_i e^(−λ dt) + P_i e^(−D/Γ_i) (1 − e^(−λ dt)) / λ
burial by a new deposit:      D changes only
removal of thickness r:       b_i ← b_i e^(−r/Γ_i);  the slab carries
                              a + Σ_i b_i Γ_i (1 − e^(−r/Γ_i)) / r
```

So burial, exposure, partial removal and release conserve atoms exactly.

Because the update over a quiet interval is the exact solution, not a
numerical step, it does not matter how that interval is divided: one update
over 50 years gives the same concentrations (to rounding) as 50 one-year
updates. The code uses this to save time. A stack is brought up to date only
when something happens to it (a deposit, a removal, or a report), with one
update covering all the years since the last one. The unit tests check that
this equals updating every year.

This is not a statement about the model's time step in general. Network
runs advance one year at a time, and floods, failures and events happen in
whole years. What is independent of the step is only the production and
decay inside a stack between those events.

### 2.3 Three runs and two signals (network scenarios)

The tracing module includes scenarious that operate on a drainage network. 
Network scenarios run the same network three times, side by side, year by
year, with the same floods and events, so users can compare consequences of these different pathways.

| Run | What it contains |
|---|---|
| **instantaneous** | sources routed with no travel time and no storage: bit for bit the `lsdtt-cosmo-prediction` accumulated result |
| **reference** | the active bed only: sand moves at a virtual velocity and keeps being produced in during transit (§2.4) |
| **full** | hollows (if set) + the active bed + the chosen storage model |

Two signals come from them, never from the local hillslope value:

```
transit signal = reference / instantaneous − 1
storage signal = full / reference − 1
```

for Be-10, C-14 and C-14/Be-10 (and Al-26 and Al-26/Be-10). Every reported
value is a flux-weighted mean over `report_window_yr` after `spin_up_yr`:

```
N̄ = Σ_years atoms / Σ_years quartz weight
```

Ratios are formed from the mixed atoms, so a ratio of a mixture is never a
mixture of ratios. The **stored fraction** f_s is the share of the flux that
has been in a store. Sample points are inverted for apparent erosion rates
with the basin-averaged inversion of `lsdtt-cosmo-tool` (uniform erosion
over the upstream area, pixel production), as a field study would.

### 2.4 The active bed (reference run)

In this scenario, we assume sand in the channel moves at a virtual velocity v (`virtual_velocity_m_yr`,
the long-term mean of hop length over rest time; Yanites et al. 2009, their
eq. 6; Benda & Dunne 1997b). The bed is a chain of well-mixed linear
reservoirs: over a length L a grain spends on average τ = L / v. Each
reservoir follows, exactly over each year with inflow I,

```
dX/dt = I − X/τ                               (mass, quartz weight)
dA/dt = I_A − (1/τ + λ) A + P_a W(t)          (atoms; W the quartz in the reservoir)
P_a   = Σ_i P_i (Γ_i / h_a) [e^(−D_w/Γ_i) − e^(−(D_w + h_a)/Γ_i)]
```

with h_a the active-layer thickness (`active_layer_thickness_metres`) and
D_w the water depth over the bed (`water_depth_metres`, default 0: bed
exposed, the upper bound on production).

`active_layer_resolution`:
- `pixel`: one reservoir per channel pixel, τ = flow length / v;
- `reach`: two reservoirs per link, one for material from upstream
  (τ = link length / v) and one for the link's lateral inputs (their
  quartz-weighted mean remaining length / v). By Little's law (Yanites et al.
  2009, eq. 29) this stores the same quartz and gives the same mean transit
  gain as the pixel chain; only the shape of the transit-time distribution
  differs. Much faster.
- `auto` (default): `pixel` for `well_mixed_lauer_willenbring`, `reach`
  otherwise.

### 2.5 Two views and the detection limit

Results are read in two views:

1. **Apparent erosion rates.** x = ε_app,Be10 / ε_true − 1 (the Be-10 rate
   bias) and y = ε_app,C14 / ε_app,Be10 − 1 (observable from the pair
   alone).
2. **Two-isotope view.** Be-10 / baseline − 1 and (C-14/Be-10) / baseline
   − 1. With the reference run as the baseline, this is the storage signal.

A change is detectable when it exceeds the analytical uncertainty σ plus a
buffer. For a single nuclide the limit is σ₁₀ + buffer; for a ratio the two
uncertainties combine in quadrature:

```
L_Be10  = σ_10 + buffer
L_ratio = √(σ_10² + σ_14²) + buffer      (4.24 % with the default σ = 3 %)
```

---

## 3. The scenarios at a glance

| Scenario | `analysis_mode` | Needs a DEM | What it answers |
|---|---|---|---|
| [Detectability](#4-detectability-single-sites-no-dem) | `detectability` | no | For idealised single sites: which storage, step-change and landslide histories move Be-10 or C-14/Be-10 beyond the detection limit? |
| [Network storage](#5-network-storage-on-a-dem) | `network` | yes | How large are the transit and storage signals at every channel pixel and sample point, for a given storage model? |
| [Single grains](#6-single-grain-histories-large-rivers-no-dem) | `grain_history` | no | How long did grains spend buried, given their Be-10 and Al-26 (large rivers)? |
| [Ensembles and sensitivity](#7-ensembles-and-sensitivity) | `ensemble` | yes | How do the signals vary with random seeds and model parameters? |
| [Attribution](#8-attribution) | `attribution` | no (reads ensembles) | Which process most likely produced an observed signal? |

Network storage models (`storage_model`):

| Model | What it is | Source | Status |
|---|---|---|---|
| `reach_capacity` (default) | A valley-floor store per link, filled and emptied by floods, with exact stratigraphy | new | the flood-package rule is an assumption to test |
| `well_mixed_yanites` | One well-mixed store per link | Yanites et al. (2009) | as published |
| `well_mixed_lauer_willenbring` | A floodplain exchanging with the channel at every pixel | Lauer & Willenbring (2010) | as published |
| `hollow_network` | Hollows, fires and debris flows, with segment routing | Benda & Dunne (1997a, b) | as published, their Oregon Coast Range values; some values not in the papers are placeholders |
| `event_fill` | Valley fills from debris flows and landslides, then incised and widened | Benda & Dunne (1997a); Croissant et al. (2017); Lancaster & Casebeer (2007) | **hybrid**, several placeholder rules |
| `none` | No channel store: the full run is the active bed plus any hollows | — | — |

Hollows (`hollow_model prescribed` or `geometric`, §5.4) can be added to
any model except `hollow_network`, which has its own.

---

## 4. Detectability: single sites, no DEM

This is the simplest scenario. It has no landscape: no DEM, no routing, no
network. It asks a narrow question: if a sample's sand had one idealised
history, would the change in Be-10 or C-14/Be-10 be large enough to measure?

**What a "site" is.** A site is one production setting, given by a
latitude, longitude, elevation and topographic shielding. It stands for the
whole source area of a sample, as if every grain came from a surface with
that same production. Think of it as a catchment collapsed to one point:
production does not vary with elevation inside it, and travel time from
hillslope to sample point is zero. This is essentially the simplification made if you plug in a cosmo sample numpber into the CRONUS calculator (the collapsed source, not the storage). The default sites (sea level at 60° N,
2000 m at 46° N, 4000 m at 17° S) span low to high production. The source
surface erodes steadily at each rate in `erosion_rates_mm_kyr`, so the sand
leaving it has the steady-state concentration N_ss of §2.1.

**What is compared.** For each site and erosion rate, the tool builds a
sample from one of three histories (below) and compares it with the
undisturbed sample, N_ss. It reports:
- the relative change in Be-10, C-14 and C-14/Be-10;
- the apparent erosion rates, inverted with the site's own production as a
  steady-erosion calculation would;
- whether each change exceeds the detection limit of §2.5.

It runs every combination of the listed values, so one run maps
detectability across erosion rate, depth, time, fraction and site.

**Storage.** Grains leave the source with N_ss and are buried at depth z
for time t_s in a store. The store is at the site's latitude and longitude
but `store_elevation_drops_metres` lower, with its own shielding
(`store_topographic_shielding_values`), so it has its own production
P_i,store. On exhumation they are mixed with unstored grains, in
quartz-mass fraction f_s stored:

```
N_stored = N_ss e^(−λ t_s) + Σ_i P_i,store e^(−z/Γ_i) (1 − e^(−λ t_s)) / λ
N_sample = (1 − f_s) N_ss + f_s N_stored
```

**Landslide.** A fraction f_ls of the sample comes from a landslide at the
source that removed rock to depth D, and the rest from the eroding surface.
The landslide material is the steady profile averaged from the surface to D (the slab
formula of [§2.2 of the cosmogenic page](cosmogenic_nuclides.md#22-steady-state-concentration)
with z_top = 0, z_bot = D ρ_rock / 10).

**Step change.** The source's erosion rate changed from ε to
`step_change_factors` × ε, `step_change_times_yr` ago, and the whole
sample comes from the surface now. This uses the analytic transient of [§2.3 of the cosmogenic page](cosmogenic_nuclides.md#23-transient-concentration).

Every mixture is formed in atoms per quartz mass, then turned into a ratio
or an apparent erosion rate.

`detectability.param`:

```yaml
# Where to write, and the analysis
read_path: ./
write_path: ./
write_fname: detect
analysis_mode: detectability

# crn_parameters.nc: leave empty to use the one bundled with lsdtt3
crn_nc_fname:

# Source sites (one value per site, comma separated)
site_names: sea_level_60N,alps_2000m_46N
site_latitudes_degrees: 60.4,46.5
site_longitudes_degrees: 5.3,8.0
site_elevations_metres: 0,2000
site_topographic_shielding_values: 1,1

# Storage histories: every combination is computed
erosion_rates_mm_kyr: 30,100,300,1000
storage_depths_metres: 0.5,2,10
storage_times_yr: 100,1000,10000
stored_fractions: 0.25,1
store_elevation_drops_metres: 0,500
store_topographic_shielding_values: 1,0.9

# Step changes and landslides
step_change_factors: 0.5,2
step_change_times_yr: 100,1000,10000
landslide_depths_metres: 2,5,20
landslide_fractions: 0.25,1

# Detection limit (relative, 1 sigma)
be10_relative_uncertainty: 0.03
c14_relative_uncertainty: 0.03
```

| Parameter | Meaning |
|---|---|
| `site_*` | The source sites. Production is computed at each. |
| `erosion_rates_mm_kyr` | True erosion rates, at `rock_density_kg_m3`; inherited concentrations are N_ss at these rates. |
| `storage_depths_metres` | Burial depth z, in metres of fill at `fill_density_kg_m3`. |
| `storage_times_yr` | Storage time t_s. |
| `stored_fractions` | f_s, by quartz mass. |
| `store_elevation_drops_metres`, `store_topographic_shielding_values` | Height of the store below its source, and its shielding; they set P_i,store. Drops that would put a store below sea level are skipped. |
| `step_change_factors`, `step_change_times_yr` | New/old erosion rate, and the time since the change. |
| `landslide_depths_metres`, `landslide_fractions` | D (metres of rock) and f_ls. |
| `be10_relative_uncertainty`, `c14_relative_uncertainty`, `al26_relative_uncertainty`, `detection_buffer` | σ and buffer of §2.5. A negative σ means the nuclide is not tested. |
| `run_production_comparison` | `true` repeats everything for four production choices: stone or lsdn scaling, each with BraucherBorchers or the matching CRONUS-emulator muons. |

**Outputs:** `detect_detectability_storage.csv`, `_step_change.csv` and
`_landslide.csv` (one row per history, with the changes and whether each is
detectable), `_island.csv` (the steady-erosion island of the two-isotope
diagram) and `_summary.csv`.

---

## 5. Network storage on a DEM

### 5.1 Step 1: source concentrations with `lsdtt-cosmo-prediction`

The network scenarios route per-pixel source concentrations written by
`lsdtt-cosmo-prediction`. Run it first, on the same DEM and with the same
channel threshold.

`sources.param`:

```yaml
read_path: ./
write_path: ./
read_fname: my_basin.tif
write_fname: src

# Per-pixel Be-10, C-14 and Al-26 (the step-change machinery; equal old and
# new rates give steady sources)
calculate_multi_isotope_step_change: true
calculate_accumulated_crn_concentration: true
step_change_eff_erate_old_g_cm2_yr: 0.007
step_change_eff_erate_new_g_cm2_yr: 0.007
time_since_change_yr: 8000
effective_erosion_rate: 0.007

# Mix on quartz supply, not on erosion rate alone
quartz_fertility: 0.7
write_quartz_weight_raster: true

threshold_contributing_pixels: 556
write_output_format: gtiff
```

This writes `src_Be10_step_crn_conc`, `src_C14_step_crn_conc`,
`src_Al26_step_crn_conc` and `src_QUARTZ_WEIGHT`. An effective erosion rate
of 0.007 g cm⁻² yr⁻¹ is 26.4 mm/kyr at 2650 kg m⁻³. For a transient
landscape, give different old and new rates.

How the network routes them: hillslope pixels never change, so each
channel pixel's lateral input is summed once. Each model year then walks the
channel pixels from upstream down; storage models act at the downstream end
of each link (the channel between two junctions).

### 5.2 Step 2: a `reach_capacity` run

`storage_reach_capacity.param`:

```yaml
read_path: ./
write_path: ./
read_fname: my_basin.tif
write_fname: rc
analysis_mode: network
storage_model: reach_capacity

# Sources from step 1 (Al-26 may be NULL)
be10_concentration_raster_prefix: src_Be10_step_crn_conc
c14_concentration_raster_prefix: src_C14_step_crn_conc
al26_concentration_raster_prefix: src_Al26_step_crn_conc
quartz_weight_raster_prefix: src_QUARTZ_WEIGHT
effective_erosion_rate: 0.007        # the value used in step 1
threshold_contributing_pixels: 556   # the value used in step 1

# Run length
spin_up_yr: 30000
report_window_yr: 5000

# Valley geometry
channel_width_coefficient: 0.0011265
channel_width_exponent: 0.4466
valley_to_channel_width_ratio: 10
max_storage_thickness_metres: 2

# Floods
flood_anchor_return_period_1_yr: 10
flood_anchor_load_years_1: 0.5
flood_anchor_return_period_2_yr: 100
flood_anchor_load_years_2: 5
target_fill_fraction: 0.5
random_seed: 33

# Sample points (optional)
sample_points_fname: samples.csv
write_output_format: gtiff
```

`reach_capacity` is a new model. Each link has a valley-floor store:

**Geometry.** Channel width W = k A^b (A drainage area in m²,
`channel_width_coefficient` k, `channel_width_exponent` b). The floor is
r_v W wide (`valley_to_channel_width_ratio` r_v), so its area F is the sum
of r_v W × flow length over the link's pixels, and its capacity is
F × `max_storage_thickness_metres`.

**Floods.** Each year brings one flood, drawn from the Gumbel distribution
of annual maxima (Gumbel 1941). A flood of return period T has reduced
variate

```
y_T = −ln(−ln(1 − 1/T)),     and a year's draw is y = −ln(−ln U), U ~ U(0, 1)
```

The sediment package a flood moves, in **years of the link's mean load**, is
linear in y and fixed by the two anchors (T₁, L₁) and (T₂, L₂):

```
L(y) = max(0, a + b y),   with L(y_T1) = L₁ and L(y_T2) = L₂
M    = L(y) × mean annual sediment load of the link
```

With the defaults, floods below about the 7.8-yr flood move nothing. This
rule is an **assumption**: no study gives deposit size against return
period. `flood_extent basin` draws one flood a year for the whole network;
`link` lets each link draw its own.

**Erode or deposit.** With `flood_response erode_or_deposit` (default) a
flood either removes M from the top of the stack (youngest first, possibly
through several deposits) or deposits M over the whole floor, capped at the
free space. An equilibrium controller adjusts, every `controller_window_yr`,
the share of floods that erode, so the network's stored mass moves towards
`target_fill_fraction` of its capacity. With
`flood_response erode_then_deposit` every flood removes a multiple of M,
then deposits M, and the controller adjusts the multiple.
`target_fill_drift_per_kyr` moves the target after spin-up (an aggrading or
emptying valley).

**Extra event supply.** A deposit is taken from the flux leaving the link.
When M exceeds that year's flux, the rest is created with the flux's
composition and recorded as a debt, repaid by withholding
`withhold_fraction` of the link's outflow in later years. The long-term
supply therefore still equals the erosion budget.

**Atoms.** Each store is a stack (§2.2) with production at the link's own
surface rate (its elevation, latitude and shielding).

| Parameter | Meaning |
|---|---|
| `*_concentration_raster_prefix`, `quartz_weight_raster_prefix` | Source rasters from step 1. Be-10 and C-14 are required. |
| `effective_erosion_rate`, `background_erosion_rate_raster_prefix` | The bulk sediment supply (and the mixing weight when there is no quartz weight raster). Use the values of step 1. |
| `threshold_contributing_pixels` | Channel head threshold; the same as step 1. |
| `spin_up_yr`, `report_window_yr` | Run before reporting, and reporting window. C-14 needs long spin-ups: against the analytical well-mixed solutions 20 kyr left errors of 1–4 %, 30 kyr did not. |
| `virtual_velocity_m_yr`, `active_layer_thickness_metres`, `water_depth_metres`, `active_layer_resolution` | The active bed, §2.4. |
| `channel_width_*`, `valley_to_channel_width_ratio`, `max_storage_thickness_metres` | Store geometry. |
| `flood_anchor_*`, `flood_extent`, `flood_response` | The flood rule. |
| `target_fill_fraction`, `target_fill_drift_per_kyr`, `controller_window_yr`, `withhold_fraction` | The controller and event supply. |
| `random_seed` | Seed of the flood stream. Floods are a hash of (seed, year, link), so the three runs see the same floods. |

**Sample points** are a CSV with columns `sample_name,latitude,longitude`
(WGS84). Each is snapped to the nearest channel pixel within
`sample_basin_snap_max_search_radius_metres` (300 m). A sample whose basin touches the
DEM edge or nodata is left out unless `sample_basin_keep_incomplete: true`. See
[From points to basins](points_to_basins.md).

### 5.3 Well-mixed stores

Replace the `reach_capacity` block with:

```yaml
storage_model: well_mixed_lauer_willenbring   # or well_mixed_yanites
storage_depth_coefficient: 2      # store thickness H = c A^d (m)
storage_depth_exponent: 0
migration_rate_m_yr: 0.24         # Lauer & Willenbring only
sinuosity: 1.8                    # Lauer & Willenbring only
aggradation_rate_m_yr: 0          # Lauer & Willenbring only
floodplain_class_fraction: 0.75   # Lauer & Willenbring only
```

Both forms have no stratigraphy: stores are well mixed. The store width is
the floor width of §5.2 (r_v k A^b) and its thickness H = c A^d.

**`well_mixed_yanites`** (Yanites et al. 2009, eqs. 4–12 and 29). One store
per link of mass V = Σ (width × H × flow length) ρ_fill. It releases V/τ a
year with τ = V / (mean bulk load leaving the link), so it holds V at steady
state. Production is averaged over its thickness (their
P = P₀ (z*/h)(1 − e^(−h/z*)), applied here per pathway, i.e. P̄(0, H) of
§2.1). Every link's whole flux passes through its store, so the stored
fraction is 1.

**`well_mixed_lauer_willenbring`** (Lauer & Willenbring 2010, eqs. 4–20). A
floodplain at every channel pixel exchanges sand with the channel. For a
pixel of valley length l:

```
exchange       e   = c H f ρ_b (l × sinuosity)      (lateral reworking, g/yr)
aggradation    a   = σ B_f f ρ_b l                   (net loss to the valley fill)
floodplain     M_f = B_f H f ρ_b l
```

with c the migration rate, H the bank height (the thickness law), B_f the
floodplain width (the width law), σ the aggradation rate and f the
floodplain fraction in the tracked size class
(`floodplain_class_fraction`). Each year the channel gives e + a of its flux
to the floodplain. The floodplain is a linear reservoir of mass M_f
(residence M_f / (e + a), production P̄(0, H), decay); it returns
e / (e + a) of its outflow to the channel and loses a / (e + a) to the
valley fill. As in the paper, the channel itself has no decay. The
timescales are their Table 3 ones, t_exchange = B_f / (c × sinuosity) and
t_aggradation = H / σ, and in the continuum limit the model gives their
eqs. 17 and 20. With σ > 0, sand is lost to the valley fill, so the flux
falls downstream.

### 5.4 Hollows

In many landscapes, above the channel head sits a zero order depression, often called a hollow, that can accumulate sediment. Shallow landslides often originate from hollows. They can store and then release sediment, which was the conceptual model behind Benda and Dunne 1997a and 1997b. We have implemented various tools to look at how this kind of system will influence storage. 
You can add a hollows to any model except `hollow_network`. Yes, this is a little bit bizarre but that is because `hollow_network` is explicitly the Benda and Dunne 1997 model and designed specifically to exactly reproduce their storage, flux, and frequency data. For any other model the hollows sit on top of other mechanics. 

```yaml
hollow_model: geometric           # or prescribed
hollow_critical_gradient: 0.4     # m/m (geometric)
hollow_colluvium_depth_metres: 1
hollow_capacity_m3: 500           # prescribed only
hollow_packet_interval_yr: 10
hollow_trigger_return_period_yr: 20
hollow_mean_recurrence_yr: 2500
```

One hollow sits at the head of every first-order channel, so the channel
threshold sets how many. Its capacity is:

- `prescribed`: `hollow_capacity_m3` for every hollow;
- `geometric`: the patch of pixels above the head that are steeper than
  `hollow_critical_gradient` (3×3 gradient) and connected to it along D8
  paths, times `hollow_colluvium_depth_metres`. A head with no steep patch
  has no hollow.

**Filling.** Each year a hollow holding V of capacity V_max traps, from the
sediment Q its head receives from upslope,

```
trapped = min(Q (1 − V/V_max), V_max − V)
```

so with constant Q it fills as V_max (1 − (1 − Q/V_max)^n) after n years:
fast at first, slower as it fills. Trapped sediment is gathered over
`hollow_packet_interval_yr` and laid as one deposit of a stack (§2.2), with
production at depth at the hollow's own surface rate.

**Failure.** A year is a storm year at a hollow when the Gumbel draw of the
flood stream (§5.2, same seed) reaches that of `hollow_trigger_return_period_yr`
T_s, which happens with probability 1/T_s. In a storm year each hollow fails
with probability q = T_s / R, with R = `hollow_mean_recurrence_yr`. Every
hollow therefore fails on average once in R years, and failures cluster in
storm years. A failed hollow releases its whole wedge to the channel head
(or, with `event_fill`, as a debris flow) and starts refilling at once.
R = 0: hollows never fail. T_s and R have no general values; Benda & Dunne
(1997a) report hollow failure intervals of 500–4000 yr, mean about 2500.

Hollows are in the full run only.

### 5.5 `hollow_network`: Benda & Dunne (1997a, b)

```yaml
storage_model: hollow_network
hollow_network_preset: oregon_coast_range
threshold_contributing_pixels: 556    # about a third-order basin
hollow_network_cell_size_metres: 1000
hollow_network_supply_spin_up_yr: 4000
transport_capacity_t_km2_yr: 150
spin_up_yr: 3000
report_window_yr: 3000
```

This reproduces Benda & Dunne's two models with their North Fork Smith River
(Oregon Coast Range) values. The DEM's links stand for their third- and
higher-order channels; their first- and second-order channels are inside
statistical cells, so set the channel threshold to about a third-order
basin.

**Supply (1997a).** The basin is a grid of 1 km² cells, each with 100
bedrock hollows and 10 first- and 3 second-order channel segments. Each year:

1. **Fires**: Poisson ignitions, exponential fire sizes, radial spread;
   burned cells' forest age restarts.
2. **Creep** fills each hollow's cross-section; the depth along its axis is
   their eq. 2,
   ```
   Z = (tan ψ / 2) [ (w_b² + 4 cot ψ V)^(1/2) − w_b ]
   ```
3. **Storms** (their eqs. 7–12) set the saturated thickness in every hollow.
4. **Stability** (their eq. 1, infinite slope) with root cohesion (their
   eqs. 3–6), which falls after a fire and recovers as the forest regrows:
   ```
   C_v + C_L = min(D + R, 1) [MVRC e^(−jZ) + MLRC],   D = e^(−k r^n),   R = 1/(a + b e^(−f r)) + c
   ```
   with r the forest age. A hollow with factor of safety below 1 fails and
   follows a pathway of their Table 1 (landslide into a channel of some
   order, or a debris flow that scours the channels it passes).

The tracer conserves mass against the erosion rasters: Benda & Dunne's model
sets only **when** each cell's erosion budget reaches the network. The
budget is split between hollows, low-order channels and toeslopes in
proportion to their long-term supply rates. A debris flow reaching a link
leaves 60 % of its volume on fans, or 75 % on terraces where the link starts
at a channel head (their values).
Fans and terraces release by bank erosion at their long-term mean input
(`fan_terrace_release bank_erosion`, after their 1997b §3.2) or by a
lognormal residence time (`residence`, not in the papers).

**Routing (1997b).** Each link is cut into segments about one year's bed
travel distance long, dx(A) (their eqs. 12–13, through their 140 m/yr at
10 km² and 100 m/yr at 50 km²). Each year in segment k (their eqs. 1–8, 15):

```
η    = lognormal transport under copious supply, mean transport_capacity × A
ε    = max(0, η − Q_iw)                  Q_iw wash load from upstream
O_w  = ε V_w / V_t,   K_w = min(O_w, V_w)
O_b  = ε V_b / V_t,   K_b = min(O_b, V_b)
Q_wo = Q_iw + K_w + α dx K_b,   Q_bo = K_b (1 − α dx)
```

with V_w, V_b the stored wash load and bed material and V_t their sum. Bed
material moves one segment a year; wash load leaves the basin the same year.
Stored depth is z = V_t / (ρ w L_seg) (their eq. 16). A segment is capped at
`max_storage_thickness_metres` (not in the papers); what spills goes on
downstream as alluvium or colluvium (`segment_overflow_material`). Volumes
convert at their 150 t = 140 m³, so `fill_density_kg_m3` defaults to
1070 kg m⁻³ for this model.

Values the papers do not give are marked PLACEHOLDER in `-h`:
`fan_terrace_residence_yr`, `fan_terrace_thickness_metres`,
`low_order_channel_width_metres` and the log spreads. `hollow_length_metres`
(125 m) is from their §4.7.

In our testing we tried to tune some of these to match repored data from Benda and Dunne, but they are tuned, not derived directly from the paper. 

### 5.6 `event_fill` (hybrid)

```yaml
storage_model: event_fill
hollow_model: geometric               # hollow failures become debris flows
event_fill_deposition_gradient: 0.061 # m/m (tan 3.5°)
event_fill_deposit_geometry: wedge    # or sheet
event_fill_wedge_length_metres: 1000
event_fill_slot_width_fraction: 0.3
event_fill_incision_rate_m_yr: 0.2
event_fill_riser_retreat_rate_m_yr: 0.06
event_fill_events_fname: events.csv   # optional prescribed events
```

`event_fill` is not a published model, it has been spawned from SMM's addled brain. Perhaps one day he will publish it. 
It combines Benda & Dunne's (1997a)
debris-flow rules, the two removal phases of Croissant et al. (2017), and
the survival of fill beside a debris-flow path (Lancaster & Casebeer 2007).
Each link's valley floor (area F from the width law of §5.2, length L, mean
width W = F/L) is divided into strips across the valley, each a stack
(§2.2). Only events put material into it:

- **Debris flows** come from failed hollows (§5.4) and from the events file.
  They move downstream in the year they start. In a link of gradient
  g ≥ G_dep (`event_fill_deposition_gradient`, 0.061 = tan 3.5°, below
  which Benda & Dunne find debris flows deposit) a flow scours a path of
  width `event_fill_debris_flow_path_width_metres` down to bedrock (or
  `event_fill_debris_flow_scour_depth_metres` below the bed) and takes the
  scoured fill with it. With `wedge` geometry, a share 1 − e^(−L/l_w) of
  the flow (l_w = `event_fill_wedge_length_metres`) is left in each steep
  link; with `sheet` the whole flow moves on. In a link with g < G_dep the
  whole flow deposits. Fill outside the path survives.
- **Landslide fills** from the events file are deposited in their link with
  no scour.
- **Every deposit** is a sheet of uniform thickness over the whole floor
  (PLACEHOLDER rule), and resets the channel to a slot of width fraction
  s₀ = `event_fill_slot_width_fraction` (PLACEHOLDER rule, after Croissant
  et al. 2017, whose channels in fresh fills narrow to about 0.3 of the
  valley width).

The channel then removes fill in two phases (Croissant et al. 2017):

```
phase 1, slot incision:   bed level z_c falls by r_i a year within the slot
phase 2, riser retreat:   once z_c = 0, the slot widens by 2 r_b / W a year (two banks)
```

with r_i = `event_fill_incision_rate_m_yr` and r_b =
`event_fill_riser_retreat_rate_m_yr`. Phase 2 starting only at bedrock is a
PLACEHOLDER rule (Croissant et al. report the transition after 50–70 % of a
fill has gone). `event_fill_riser_retreat_order` sets which fill the
widening slot takes: the nearest first, or the same share of every fill
strip. The outer `event_fill_stranded_fraction` of the floor is never
eroded. A flood of at least `event_fill_flood_return_period_yr` (the same
Gumbel stream as the hollows) lowers the slot by
`event_fill_flood_scour_depth_metres`.

Prescribed events are **borrowed**: their mass is created with the
composition of the link's lateral input (PLACEHOLDER rule) and repaid by
withholding `withhold_fraction` of the link's outflow, as in
`reach_capacity`. With no hollows and no events nothing is stored and the
full run equals the reference run exactly.

`events.csv` has columns `year,latitude,longitude,volume_m3,event_type`,
with `event_type` `debris_flow` or `landslide` and `year` the model year
(0 = the first spin-up year). For example:

```text
year,latitude,longitude,volume_m3,event_type
5000,44.123,-123.456,5000,landslide
```

Outputs per link and per band of drainage area and gradient
(`event_fill_statistics_bands`) give deposit ages and residence times.
Parameters marked PLACEHOLDER have no measured basis; you should treat them as parameters for a sensitivity analysis.

### 5.7 Single samples

A field sample is a handful of bed sand that mixes the bed over some reach
upstream, not the long-term mean flux. Each value of
`single_sample_mixing_lengths_metres` (default `100,1000,10000`) is a reach
length L, which becomes a window of years

```
w = round(L / v),   1 ≤ w ≤ report_window_yr
N_sample(y) = Σ_{k = y−w+1..y} atoms_k / Σ_{k = y−w+1..y} weight_k
```

at the sample point, for every reported year y from w on. At 130 m/yr,
100 m is about 1 year and 10 km about 80 years. This is an **approximation**:
the flux at the point stands for the flux along the reach. The output gives
the spread of N_sample, its storage signal against the reference run's mean,
and how often that signal exceeds the detection limit. `NULL` turns it off.

### 5.8 Network outputs

| File (after `<write_fname>`) | Content |
|---|---|
| `_storage_summary.csv` | Run settings, outlet stored fraction and signals, mass budget |
| `_storage_samples.csv` | Per sample point and run: concentrations, C-14/Be-10, apparent erosion rates, true rate, stored fraction |
| `_storage_single_samples.csv` | Single samples (§5.7): P05, median, P95, storage signal, share above the detection limit, per mixing length |
| `_storage_profile.csv` | Along the trunk and at confluences: drainage area, stored fraction, signals, production in stores over production at sources |
| `_storage_{inst,ref,full}_{Be10,C14,Al26}_conc`, `_storage_{inst,ref,full}_R1410` | Per-run concentration rasters |
| `_storage_signal_*`, `_transit_signal_*` | Signal rasters (Be10, C14, R1410) |
| `_storage_stored_fraction` | Stored fraction raster |
| `_storage_hollows.csv`, `_storage_hollow_patch` | Hollows |
| `_storage_segments.csv`, `_storage_segment_depth_series.csv` | `hollow_network` segments and yearly stored depths |
| `_storage_event_fill_links.csv`, `_bands.csv`, `_inventory.csv` | `event_fill` per link, per band, and every deposit |

---

## 6. Single-grain histories: large rivers, no DEM

`grain_history` follows single sand grains through repeated burial episodes
in a large river, with Be-10 and Al-26. It has no network: every grain is
independent.

### 6.1 Matching samples (SedRes)

`grain_history_mode: sedres_match` follows SedRes (Ben-Israel et al. 2022,
their code `BeAlResTime.m`). For each grain:

- inherited Be-10 N₀ ~ U(0, N_max) and Al-26 = 6.75 N₀;
- episode i has a depth h_i and a duration t_i, and the nuclides follow the
  exact solution of dN/dt = P(h_i) − λN over it:
  ```
  N_i = N_(i−1) e^(−λ t_i) + [P_sp e^(−ρ h_i/Λ_sp) + P_mu e^(−ρ h_i/Λ_mu)] (1 − e^(−λ t_i)) / λ
  ```
  with Λ_sp = 1600 and Λ_mu = 15000 kg m⁻², ρ = 2200 kg m⁻³, sea-level
  high-latitude production 4.96 (Be-10, spallation share 0.978) and 30.26
  (Al-26, 0.974) atoms g⁻¹ yr⁻¹ scaled to the river's latitude and
  elevation with Stone (2000) as SedRes does, and λ = 4.997 × 10⁻⁷ (Be-10)
  and 9.79 × 10⁻⁷ (Al-26) yr⁻¹;
- a **match** is an episode at which both nuclides lie within the sample's
  measured uncertainty;
- the grain is followed until Be-10 passes the sample value plus its
  uncertainty, or `grain_max_time_yr` or `grain_max_steps` is reached.

As in SedRes, the first duration t₁ counts in the clock with no production
or decay, and the starting state is itself checked for a match.

The grain's residence time is its first matching time (`first_match`,
default) or the midpoint of its first and last (`midpoint`, the definition in
the paper's text). The defaults (`exponential` depths, `first_match`)
reproduce the median residence times and success rates of Ben-Israel et al.
(2022) Table 1. For the three Po samples below: 28.3, 34.1 and 21.9 kyr
against their 28.7, 33.8 and 21.0 kyr. The settings in SedRes's own driver
(`uniform` depths, `midpoint`) give medians 1.2–2 times longer.

`grains_match.param`:

```yaml
read_path: ./
write_path: ./
write_fname: po
analysis_mode: grain_history
grain_history_mode: sedres_match
grain_samples_fname: po_samples.csv

# River site, for production
grain_site_latitude_degrees: 45
grain_site_elevation_metres: 50

# Burial episodes
grain_depth_distribution: exponential
grain_mean_depth_metres: 6
grain_duration_distribution: exponential
grain_duration_yr: 20
grain_residence_time: first_match

n_grains: 1000
```

`po_samples.csv` (Po River, Ben-Israel et al. 2022 Table 1; uncertainties
1σ):

```text
sample_name,be10_atoms_g,be10_uncertainty_atoms_g,al26_atoms_g,al26_uncertainty_atoms_g
P1,33000,1600,202000,21000
P3-1,36600,1900,236000,27000
P6-2,29800,2500,174000,21000
```

| Parameter | Meaning |
|---|---|
| `grain_site_latitude_degrees`, `grain_site_elevation_metres` | Mean latitude and elevation of the river, for production. |
| `grain_depth_distribution`, `grain_mean_depth_metres` | h_i: `exponential` with this mean, or `uniform` on [0, 2 × mean]. |
| `grain_duration_distribution`, `grain_duration_yr`, `grain_round_durations` | t_i: `exponential` (mean, rounded to whole years as SedRes does), `uniform` on [0, max], or `tempered_pareto` (§6.2). |
| `grain_residence_time` | `first_match` or `midpoint`. |
| `grain_max_inherited_be10_atoms_g` | N_max; −1 uses SedRes's rule, the lowest (Be-10 − uncertainty) over the samples. |
| `n_grains`, `grain_max_time_yr`, `grain_max_steps` | Grains per sample, and when to give up on a grain. |

**Outputs:** `po_grain_history_summary.csv` (per sample: success rate,
residence median, quartiles and range, first- and last-match medians) and
`po_grain_history_grains.csv` (one row per grain).

### 6.2 Forward runs and Torres durations

`grain_history_mode: forward` starts every grain at given concentrations and
runs n episodes, recording its transit time and concentrations. With
`grain_duration_distribution: tempered_pareto` the durations follow Torres et
al. (2017), their Eq. 14, with x = t / T_cut:

```
p(x) = γ x^(−α−1) e^(−x/β) (α + x/β),     S(x) = γ x^(−α) e^(−x/β)
T_cut = c₁ w / E_L,max                     (their Eq. 3)
n     = round(L / x_tran),  x_tran = Q_s / (E_L h)   (their Eq. 4), at least 1
```

with γ = 1.2, α = 0.8, β = 120 and c₁ = 13.6 (their values). S(x) exceeds 1
for small x and Torres et al. give no lower cutoff, so here the support
starts at x_min where S(x_min) = 1 (x_min = 1.240 with their values), which
makes p a normalised density. Torres et al. give durations and counts but
no depths, so depths come from SedRes: this mode is a **hybrid**.

`grains_forward.param`:

```yaml
write_fname: fwd
analysis_mode: grain_history
grain_history_mode: forward
grain_duration_distribution: tempered_pareto
torres_t_cut_yr: 350          # or 0, and give w and E_L,max for their Eq. 3
grain_n_episodes: 5           # or 0, and give L, Q_s, E_L and h for their Eq. 4
grain_mean_depth_metres: 6
grain_initial_be10_atoms_g: 20000
grain_initial_al26_atoms_g: 135000
n_grains: 1000
```

| Parameter | Meaning |
|---|---|
| `torres_gamma`, `torres_alpha`, `torres_beta` | γ, α, β. |
| `torres_t_cut_yr` | T_cut; 0 computes it from `torres_c1`, `torres_channel_width_metres` (w) and `torres_max_lateral_migration_m_yr` (E_L,max). |
| `grain_n_episodes` | n; 0 computes it from `torres_channel_length_metres` (L), `torres_sediment_flux_m3_yr` (Q_s), `torres_mean_lateral_migration_m_yr` (E_L) and `torres_channel_depth_metres` (h). |
| `grain_initial_be10_atoms_g`, `grain_initial_al26_atoms_g` | Starting concentrations. |

**Outputs:** `fwd_grain_history_summary.csv` (transit time and concentration
statistics) and `fwd_grain_history_grains.csv`.

---

## 7. Ensembles and sensitivity

`analysis_mode: ensemble` runs a network-mode file many times in one
process, with the file's network parameters as the base of every run.
Sample points are required.

`ensemble_seeds.param`:

```yaml
# ... everything from storage_reach_capacity.param, then:
analysis_mode: ensemble
ensemble_design: seeds
ensemble_random_seeds: 1,2,3,4,5,6,7,8,9,10
ensemble_process_name: storage_reach_capacity
write_run_concentration_rasters: false
write_storage_signal_rasters: false
write_stored_fraction_raster: false
```

| `ensemble_design` | Runs | Extra input |
|---|---|---|
| `seeds` | one per value of `ensemble_random_seeds` | — |
| `morris` | `morris_trajectories` × (k + 1), for each seed | `ensemble_factors_fname` |
| `sobol` | `sobol_base_samples` × (k + 2), for each seed | `ensemble_factors_fname` |
| `list` | one per row, for each seed | `ensemble_list_fname` |

k is the number of factors. The factors file:

```text
factor,low,high,scale
valley_to_channel_width_ratio,3,30,log10
max_storage_thickness_metres,0.5,5,log10
target_fill_fraction,0.2,0.8,linear
virtual_velocity_m_yr,30,500,log10
```

Each factor is a numeric network parameter. A design point u in [0, 1] maps
to x = low + u (high − low) (`linear`) or
x = 10^(log₁₀ low + u (log₁₀ high − log₁₀ low)) (`log10`).

**Morris screening** (Morris 1991). Each trajectory changes the factors one
at a time by Δ = p / (2(p − 1)) on a grid of p = `morris_levels` levels. The
elementary effect of factor i, in unit-cube coordinates, and its summaries
(μ* after Campolongo et al. 2007):

```
EE_i = [f(u + Δ e_i) − f(u)] / Δ
μ_i  = mean EE_i,   μ*_i = mean |EE_i|,   σ_i = standard deviation of EE_i
```

The `_scaled` columns divide by the factor's range (per unit of x, or per
decade for `log10`).

**Sobol indices.** Two random N × k matrices A and B, and for each factor
AB_i (A with column i from B). With V the variance of f(A) and f(B) pooled,
first-order indices after Saltelli et al. (2010, their Table 2b) and total
indices after Jansen (1999):

```
S1_i = (1/N) Σ_j f(B)_j [f(AB_i)_j − f(A)_j] / V
ST_i = (1/2N) Σ_j [f(A)_j − f(AB_i)_j]² / V
```

with bootstrap standard errors and 95 % intervals
(`sobol_bootstrap_samples`).

Indices are computed for each sample point and each output: the storage
signals of Be-10 and C-14/Be-10, the stored fraction, and the
apparent-rate x and y of §2.5.

The list file has a header of parameter names and one run per row, and may
change anything, strings included:

```text
storage_model,target_fill_fraction
none,0.5
reach_capacity,0.3
reach_capacity,0.7
```

Every run is a full network simulation. After its first run the tool prints
an estimate of the total time, and it refuses designs larger than
`ensemble_max_runs` (default 2000). Run time varies strongly across factor
ranges (a deep, full, wide store costs far more than the default), so
measure runs at the extremes of your ranges before a large design.

**Outputs:** `_ensemble_runs.csv` (one row per run and sample point:
parameters, concentrations, signals, apparent rates), `_ensemble_design.csv`,
`_ensemble_morris.csv`, `_ensemble_morris_summary.csv` (μ* across seeds)
and `_ensemble_sobol.csv`.

---

## 8. Attribution

`analysis_mode: attribution` reads ensembles of network runs, one per
process (storage, a step change, no storage, ...). Each member is a point
(a, b) at a sample point, in either view of §2.5. A member **can produce**
an observation o when it lies within the detection region around it:

```
pair:         ((a − o_a)/L_a)² + ((b − o_b)/L_b)² ≤ 1
Be-10 only:   ((a − o_a)/L_a)² ≤ 1
ratio only:   ((b − o_b)/L_b)² ≤ 1
```

with L_a and L_b the limits of §2.5. For process p, f_p(o) is the share of
its members that can produce o, and with priors π_p

```
P(p | o) = π_p f_p(o) / Σ_q π_q f_q(o)
```

The **detectable fraction** of a process is the share of its members whose
own signal lies outside the detection region around (0, 0).

In the apparent-rate view the same relative limits are used for rates as
for concentrations. That is an approximation (a relative concentration
error maps to about the same relative rate error near steady erosion), not
exact for C-14.

`attribution.param`:

```yaml
read_path: ./
write_path: ./
write_fname: attr
analysis_mode: attribution
attribution_ensembles: storage:rc_ensemble_runs.csv;step:step_ensemble_runs.csv;none:none_ensemble_runs.csv
attribution_baseline_fname: none_ensemble_runs.csv
attribution_sigma_be10: 0.03
attribution_sigma_c14: 0.03
```

| Parameter | Meaning |
|---|---|
| `attribution_ensembles` | `name:file[:prior]` separated by `;`. Each file is an `_ensemble_runs.csv`; all must have the same sample points. A prior is a relative weight (default 1). |
| `attribution_baseline_fname` | Ensemble of a steady run with no storage; its reference-run Be-10 and C-14/Be-10 are the baseline of the two-isotope view. `NULL` skips that view. |
| `attribution_sigma_*`, `attribution_buffer` | σ and buffer of §2.5. |
| `attribution_apparent_*`, `attribution_two_isotope_*` | Range and number of nodes of the observation grids. |

**The answer depends on the ensembles and priors.** If one process's
ensemble varies only its random seed and another's spans wide parameter
ranges, the posteriors reflect those choices. Report the ensemble ranges and
priors with any attribution.

**Outputs:** `attr_attribution_summary.csv`, `_attribution_grid.csv`
(posterior at every grid node, in each reading and view),
`_attribution_detectable.csv` and `_attribution_members.csv`.

---

## 9. Limitations

- **Placeholders.** Parameters and rules marked PLACEHOLDER have no measured
  basis. The `reach_capacity` flood-package rule and the `event_fill` slot
  and retreat rules are assumptions to test.
- **One bed class.** Sand moves at one virtual velocity; gravel abraded to
  sand is not modelled.
- **Single samples** use the flux at the sample point for the whole mixing
  reach.
- **Lowland storage** (large floodplains, long deep storage) is covered only
  by `well_mixed_lauer_willenbring` and by `grain_history`, which has no DEM.
- **No landscape evolution.** The DEM is fixed; storage does not change the
  topography.

---

## 10. How it is tested

A selection of what the CTest suite checks:

- **Instantaneous run**: equals `lsdtt-cosmo-prediction`'s accumulated
  rasters bit for bit.
- **No storage**: a full run with no store equals the reference run exactly.
- **Stratigraphy**: lazy updates equal yearly stepping, and burial and
  exhumation agree with the closed forms of §2.1.
- **Lauer & Willenbring**: their eq. 17 profile is reproduced (relative
  error below 3 × 10⁻³ at 760 pixels, falling with resolution).
- **Mass balance**: every store closes its budget (relative error below
  10⁻⁹ in the `event_fill` tests).
- **Grain episodes**: splitting an episode in two changes the result by
  4 × 10⁻¹⁶; Runge–Kutta integration agrees to 1.6 × 10⁻¹⁴; production
  rates match Ben-Israel et al. (2022) Table 1 to their second decimal.
- **Torres durations**: draws pass a Kolmogorov–Smirnov test, and the
  Laplace transform of n-episode transit times equals the single-episode
  transform to the n-th power.
- **Ensembles**: each run equals a separate network run; the Morris and
  Sobol estimators reproduce a linear model exactly and the Ishigami
  function's analytical indices within 0.013.

---

## 11. References

- Ben-Israel, M., Armon, M., ASTER Team and Matmon, A. (2022). Sediment
  residence times in large rivers quantified using a cosmogenic nuclides
  based transport model and implications for buffering of continental
  erosion signals. *JGR Earth Surface* 127, e2021JF006417.
  [doi:10.1029/2021JF006417](https://doi.org/10.1029/2021JF006417)
- Benda, L. and Dunne, T. (1997a). Stochastic forcing of sediment supply to
  channel networks from landsliding and debris flow. *Water Resources
  Research* 33(12), 2849–2863.
  [doi:10.1029/97WR02388](https://doi.org/10.1029/97WR02388)
- Benda, L. and Dunne, T. (1997b). Stochastic forcing of sediment routing
  and storage in channel networks. *Water Resources Research* 33(12),
  2865–2880. [doi:10.1029/97WR02387](https://doi.org/10.1029/97WR02387)
- Campolongo, F., Cariboni, J. and Saltelli, A. (2007). An effective
  screening design for sensitivity analysis of large models. *Environmental
  Modelling & Software* 22, 1509–1518.
  [doi:10.1016/j.envsoft.2006.10.004](https://doi.org/10.1016/j.envsoft.2006.10.004)
- Croissant, T., Lague, D., Steer, P. and Davy, P. (2017). Rapid
  post-seismic landslide evacuation boosted by dynamic river width. *Nature
  Geoscience* 10, 680–684.
  [doi:10.1038/ngeo3005](https://doi.org/10.1038/ngeo3005)
- Gumbel, E. J. (1941). The return period of flood flows. *Annals of
  Mathematical Statistics* 12(2), 163–190.
  [doi:10.1214/aoms/1177731747](https://doi.org/10.1214/aoms/1177731747)
- Jansen, M. J. W. (1999). Analysis of variance designs for model output.
  *Computer Physics Communications* 117, 35–43.
  [doi:10.1016/S0010-4655(98)00154-4](https://doi.org/10.1016/S0010-4655(98)00154-4)
- Lal, D. (1991). Cosmic ray labeling of erosion surfaces: in situ nuclide
  production rates and erosion models. *Earth and Planetary Science
  Letters* 104, 424–439.
  [doi:10.1016/0012-821X(91)90220-C](https://doi.org/10.1016/0012-821X(91)90220-C)
- Lancaster, S. T. and Casebeer, N. E. (2007). Sediment storage and
  evacuation in headwater valleys at the transition between debris-flow and
  fluvial processes. *Geology* 35(11), 1027–1030.
- Lauer, J. W. and Willenbring, J. (2010). Steady state reach-scale
  theory for radioactive tracer concentration in a simple channel/floodplain
  system. *JGR Earth Surface* 115, F04018.
  [doi:10.1029/2009JF001480](https://doi.org/10.1029/2009JF001480)
- Morris, M. D. (1991). Factorial sampling plans for preliminary
  computational experiments. *Technometrics* 33, 161–174.
  [doi:10.1080/00401706.1991.10484804](https://doi.org/10.1080/00401706.1991.10484804)
- Saltelli, A., Annoni, P., Azzini, I., Campolongo, F., Ratto, M. and
  Tarantola, S. (2010). Variance based sensitivity analysis of model output.
  Design and estimator for the total sensitivity index. *Computer Physics
  Communications* 181, 259–270.
  [doi:10.1016/j.cpc.2009.09.018](https://doi.org/10.1016/j.cpc.2009.09.018)
- Stone, J. O. (2000). Air pressure and cosmogenic isotope production.
  *JGR Solid Earth* 105(B10), 23753–23759.
  [doi:10.1029/2000JB900181](https://doi.org/10.1029/2000JB900181)
- Torres, M. A., Limaye, A. B., Ganti, V., Lamb, M. P., West, A. J. and
  Fischer, W. W. (2017). Model predictions of long-lived storage of organic
  carbon in river deposits. *Earth Surface Dynamics* 5, 711–730.
  [doi:10.5194/esurf-5-711-2017](https://doi.org/10.5194/esurf-5-711-2017)
- Yanites, B. J., Tucker, G. E. and Anderson, R. S. (2009). Numerical and
  analytical models of cosmogenic radionuclide dynamics in landslide-dominated
  drainage basins. *JGR Earth Surface* 114, F01007.
  [doi:10.1029/2008JF001088](https://doi.org/10.1029/2008JF001088)
