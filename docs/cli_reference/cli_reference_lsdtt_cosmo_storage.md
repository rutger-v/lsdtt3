# CLI reference: lsdtt-cosmo-storage

!!! warning "Experimental"
    This tool is **experimental**: its models, parameters and outputs may
    still change. It is installed with lsdtt3 (the `pip` package and the
    release bundles) like the other tools.

Cosmogenic nuclides in sand stored in valleys. The tool estimates how
sediment storage between hillslope and sample changes detrital Be-10 erosion
rates, and whether paired in situ C-14 and Be-10 can detect it. It has five
analysis modes:

| `analysis_mode` | What it does |
|---|---|
| `detectability` (default) | Idealised single-site storage, step-change and landslide histories, and whether each moves Be-10 or C-14/Be-10 beyond the detection limit. No DEM. |
| `network` | Routes source concentrations from `lsdtt-cosmo-prediction` through the channel network of a DEM with a storage model; three runs (instantaneous, active-bed reference, full) give transit and storage signals at every pixel and sample point. |
| `grain_history` | Be-10 and Al-26 in single grains through burial episodes in a large river: matched to samples (SedRes of Ben-Israel et al. 2022) or run forward (Torres et al. 2017 durations). No DEM. |
| `ensemble` | Network mode run repeatedly in one process: random seeds, Morris screening, Sobol indices or a list of parameter sets. |
| `attribution` | From ensembles of network runs, one per process, how likely each process is to have produced an observed signal. |

The scenarios, with sample parameter files and what their parameters mean,
are explained in
[Cosmogenic tracing of sand through fluvial storage](../design_and_algorithms/cosmo_fluvial_tracing.md).
The production model is described in
[Cosmogenic nuclides in lsdtt3](../design_and_algorithms/cosmogenic_nuclides.md).

## Usage

```
lsdtt-cosmo-storage <path> <parameter_file>
lsdtt-cosmo-storage <parameter_file>         # path defaults to ./
lsdtt-cosmo-storage -h                       # print help and exit
lsdtt-cosmo-storage -v                       # print version and exit
```

Parameters marked PLACEHOLDER below have no measured basis yet; vary them
before reading a result.

<!-- BEGIN GENERATED CLI PARAMETERS -->
## Parameters

This section is generated from the executable's `-h json` registry. Do not edit it manually.

**Status: experimental.** This CLI is not yet fully tested.

### File I/O

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `read_path` | `string` | `./` | `io` | - | Directory from which input files are read. | Defaults to the directory holding the parameter file. |
| `read_fname` | `string` | - | `io` | - | Input filename, with or without extension (e.g. my_dem.tif). | Read from read_path. lsdtt3 uses GDAL, so any GDAL-readable raster format works. If empty, defaults to the parameter filename stem. |
| `write_path` | `string` | - | `io` | - | Directory to which output files are written. | Defaults to read_path when not set. |
| `write_fname` | `string` | - | `io` | - | Output filename prefix (no path, no extension). | All outputs are named &lt;write_fname&gt;_&lt;descriptor&gt;.&lt;ext&gt;. Defaults to the stem of read_fname when not set. |

### Analysis

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `analysis_mode` | `string` | `detectability` | `param` | - | Which analysis to run: detectability, network, ensemble, attribution or grain_history. | detectability = idealised single-site histories (storage, step change, landslide supply) and whether their effect on Be-10 and on C-14/Be-10 exceeds the detection limit. network = sand routed through the channel network of a DEM with a storage model, from the source rasters that lsdtt-cosmo-prediction writes; three runs (instantaneous, active-bed reference, full) give the transit and storage signals at every pixel. grain_history = Be-10 / Al-26 histories of single sand grains through burial episodes in a large river (Ben-Israel et al. 2022 SedRes; Torres et al. 2017 storage durations), no DEM. ensemble = network mode run repeatedly in this process (seeds, Morris, Sobol or a list of parameter sets), one row per run and sample point. attribution = from ensembles of network runs, one per process, how likely each process is to have produced an observed signal at a sample point. |

### Production

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `muon_scheme` | `string` | `BraucherBorchers` | `param` | - | Muon production scheme. | Braucher, BraucherBorchers, Granger, Schaller, newCRONUS, cronusEmulatorSt, cronusEmulatorLSDn. cronusEmulatorSt needs scaling_scheme stone and cronusEmulatorLSDn needs lsdn. lsdtt3 otherwise uses the emulator schemes for steady state only; burial and step changes with them are a new use of the emulator production. |
| `scaling_scheme` | `string` | `stone` | `param` | - | Production-rate scaling scheme: stone or lsdn. | stone = Stone (2000)/Lal, one factor for every nuclide. lsdn = Lifton, Sato &amp; Dunai (2014), nuclide-specific, so the C-14/Be-10 production ratio changes with elevation and latitude; needs the LSDn grids in crn_parameters.nc. |
| `atmosphere` | `string` | `ERA40` | `param` | - | Atmosphere model: ERA40 (default), NCEP, or standard. | ERA40 and NCEP fall back to the standard atmosphere if their grids are absent; the summary CSV reports which was used. |
| `crn_nc_fname` | `string` | - | `param` | - | crn_parameters.nc, relative to read_path or an absolute path. A named file that does not exist stops the run. | Leave empty to use the crn_parameters.nc bundled with lsdtt3. |
| `run_production_comparison` | `bool` | `false` | `switch` | - | Run four production choices instead of the one set above. | stone + BraucherBorchers, lsdn + BraucherBorchers, stone + cronusEmulatorSt and lsdn + cronusEmulatorLSDn, written to the same CSVs. Each row names its scaling and muon scheme. |
| `topographic_shielding_raster_prefix` | `string` | `NULL` | `param` | - | Prefix of a topographic shielding raster (0-1). | Network mode. Shields store production (at each link's outlet pixel) and the inversion at sample points. NULL uses topo_shield_value. |
| `topo_shield_value` | `float` | `1` | `param` | - | Uniform topographic shielding factor when no raster is given. | - |

### Sites

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `site_names` | `string` | `sea_level_60N,alps_2000m_46N,altiplano_4000m_17S` | `param` | - | Comma-separated names of the source sites. | One entry per site; the latitude, longitude, elevation and shielding lists must have the same length. |
| `site_latitudes_degrees` | `string` | `60.4,46.5,-17.0` | `param` | - | Comma-separated site latitudes (WGS84 degrees). | - |
| `site_longitudes_degrees` | `string` | `5.3,8.0,-67.5` | `param` | - | Comma-separated site longitudes (WGS84 degrees). | Used by the ERA40/NCEP atmosphere and by LSDn scaling. |
| `site_elevations_metres` | `string` | `0,2000,4000` | `param` | - | Comma-separated source-site elevations (metres). | - |
| `site_topographic_shielding_values` | `string` | `1,1,1` | `param` | - | Comma-separated topographic shielding factors (0-1) of the source sites. | - |

### Storage

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `erosion_rates_mm_kyr` | `string` | `10,30,100,300,1000,3000` | `param` | - | Comma-separated true source erosion rates (mm/kyr). | Inherited concentrations are the steady state at these rates. |
| `storage_depths_metres` | `string` | `0.25,0.5,1,2,5,10,20` | `param` | - | Comma-separated burial depths (metres of fill). | - |
| `storage_times_yr` | `string` | `10,30,100,300,1000,3000,10000,30000` | `param` | - | Comma-separated storage durations (yr). | - |
| `stored_fractions` | `string` | `0.1,0.25,0.5,1` | `param` | - | Comma-separated fractions (by quartz mass) of the sample that was stored. | The rest comes straight from the source at its steady state. |
| `store_elevation_drops_metres` | `string` | `0,500,1500` | `param` | - | Comma-separated heights of the store below its source (metres). | Production during storage uses the store's elevation. Drops that would put a store below sea level are skipped. |
| `store_topographic_shielding_values` | `string` | `1,0.9` | `param` | - | Comma-separated topographic shielding factors (0-1) of the store. | Confined valleys shield their floors. |
| `rock_density_kg_m3` | `float` | `2650` | `param` | - | Rock density (kg/m3), for erosion rates and landslide depths. | - |
| `fill_density_kg_m3` | `float` | `1800` | `param` | - | Bulk density of the valley fill (kg/m3), for burial depths. | With storage_model hollow_network, if this is not given the Benda &amp; Dunne upland and routing use 1070 kg/m3: their volumes and tonnages are linked by 150 t = 140 m^3 (1997b section 3.5). The active bed of the reference run keeps this value. |

### Comparison

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `step_change_factors` | `string` | `0.25,0.5,2,4,10` | `param` | - | Comma-separated ratios of new to old erosion rate for the step changes. | - |
| `step_change_times_yr` | `string` | `30,100,300,1000,3000,10000,30000` | `param` | - | Comma-separated times since the step change (yr). | - |
| `landslide_depths_metres` | `string` | `1,2,5,10,20` | `param` | - | Comma-separated landslide depths (metres of rock). | Landslide material is the steady profile averaged from the surface to this depth. |
| `landslide_fractions` | `string` | `0.1,0.25,0.5,1` | `param` | - | Comma-separated fractions (by quartz mass) of the sample from landslides. | - |

### Detection

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `be10_relative_uncertainty` | `float` | `0.03` | `param` | - | Relative analytical uncertainty of Be-10 (negative = not set). | A change is flagged detectable when it exceeds this plus detection_buffer. |
| `c14_relative_uncertainty` | `float` | `0.03` | `param` | - | Relative analytical uncertainty of C-14 (negative = not set). | Same default as Be-10. The C-14/Be-10 ratio limit is the two combined in quadrature, plus detection_buffer. |
| `al26_relative_uncertainty` | `float` | `-1` | `param` | - | Relative analytical uncertainty of Al-26 (negative = not set). | When not set, the Al-26/Be-10 flags are nan. |
| `detection_buffer` | `float` | `0` | `param` | - | Extra relative margin added to every detection limit. | - |

### Network: sources

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `be10_concentration_raster_prefix` | `string` | `NULL` | `param` | - | Prefix of the per-pixel be10 concentration raster (atoms/g quartz). | Network mode. A per-pixel source concentration written by lsdtt-cosmo-prediction (e.g. &lt;write_fname&gt;_Be10_step_crn_conc), relative to read_path. Be-10 and C-14 are required; Al-26 may be NULL (then it is not reported). |
| `al26_concentration_raster_prefix` | `string` | `NULL` | `param` | - | Prefix of the per-pixel al26 concentration raster (atoms/g quartz). | Network mode. A per-pixel source concentration written by lsdtt-cosmo-prediction (e.g. &lt;write_fname&gt;_Al26_step_crn_conc), relative to read_path. Be-10 and C-14 are required; Al-26 may be NULL (then it is not reported). |
| `c14_concentration_raster_prefix` | `string` | `NULL` | `param` | - | Prefix of the per-pixel c14 concentration raster (atoms/g quartz). | Network mode. A per-pixel source concentration written by lsdtt-cosmo-prediction (e.g. &lt;write_fname&gt;_C14_step_crn_conc), relative to read_path. Be-10 and C-14 are required; Al-26 may be NULL (then it is not reported). |
| `quartz_weight_raster_prefix` | `string` | `NULL` | `param` | - | Prefix of the quartz weight raster (kg quartz m^-2 yr^-1). | Network mode. The &lt;write_fname&gt;_QUARTZ_WEIGHT raster lsdtt-cosmo-prediction writes when quartz fertility or ice is used. NULL: mix on the erosion rate, as lsdtt-cosmo-prediction does then. |
| `background_erosion_rate_raster_prefix` | `string` | `NULL` | `param` | - | Prefix of the effective erosion rate raster (g/cm2/yr). | Network mode. Same meaning as in lsdtt-cosmo-prediction: the bulk sediment supply, and the mixing weight when no quartz weight raster is given. NULL uses effective_erosion_rate everywhere. |
| `effective_erosion_rate` | `float` | `0.001` | `param` | - | Uniform effective erosion rate (g/cm2/yr) when no raster is given. | Network mode. Same name and default as lsdtt-cosmo-prediction; use the value of the prediction run. |
| `sieve_window_fraction` | `float` | `1` | `param` | - | Fraction of each source's quartz supply in the sample's sieve window. | Network mode. Multiplies the mixing weight, so samples are means over quartz in the window. A uniform value does not change concentrations; use sieve_window_fraction_raster_prefix where sources differ. |
| `sieve_window_fraction_raster_prefix` | `string` | `NULL` | `param` | - | Prefix of a raster of the sieve-window fraction per source pixel (0-1). | Network mode. Overrides sieve_window_fraction. Nodata pixels are not sources. |

### Pit filling

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `fill_before_routing` | `bool` | `true` | `switch` | - | Choose whether to pit-fill the DEM before building the flow network. | ASKS: should the DEM be filled at all? Filling is OPTIONAL here and this is a genuine analytical choice. True (the default) routes over a pit-free surface. False builds the flow network on the UNFILLED surface, so flow paths terminate at sinks instead of being carried through them. Do not confuse this with raster_is_filled, which is an assertion that the input is already filled. |

### Network: routing

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `min_slope_for_fill` | `float` | `0.0001` | `param` | - | Minimum slope imposed when filling pits. | Network mode. Use the value of the lsdtt-cosmo-prediction run. |
| `boundary_conditions` | `string` | `oooo` | `param` | - | Flow boundary conditions (north, east, south, west). | Network mode. Use the value of the lsdtt-cosmo-prediction run. |

### Channel network

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `threshold_contributing_pixels` | `int` | `1000` | `param` | - | Contributing-pixel threshold defining a channel head. | The total number of upslope contributing pixels from the flow-routing object, not the number of direct donors to a pixel. Reduce this value to extract a denser network. This is a PIXEL COUNT and therefore depends on the grid resolution: the equivalent drainage area is threshold_contributing_pixels x cell area. Where a genuine area is wanted instead, the convention is &lt;what&gt;_area_threshold_m2. |

### Interior nodata

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `interior_nodata_method` | `string` | `sink` | `param` | - | How nodata pixels inside the DEM are treated: sink or fill. | Interior nodata are nodata pixels not connected to the raster edge through other nodata (isolated voids, moulins, masked lakes). sink (the default, unchanged behaviour): they are outlets, so flow that reaches them ends there, as at the DEM edge; use this for real internal drainage (e.g. moulins on an ice sheet). fill: they are interpolated with nodata_fill_method_choice before any filling or routing, so flow passes across them; use this for data voids. Nodata connected to the edge (e.g. sea removed by min_elevation) is never filled and always acts as an open boundary. |
| `nodata_fill_method_choice` | `string` | `laplacian` | `param` | `interior_nodata_method=fill` | Method for filling interior nodata pixels. | laplacian: smooth Dirichlet interpolation (recommended). iterative_weighted_average: fast, well-suited to thin voids. Used when interior_nodata_method is fill. |
| `nodata_fill_max_iter` | `int` | `10000` | `param` | `interior_nodata_method=fill` | Maximum iterations for iterative nodata fill methods. | Used when interior_nodata_method is fill. |

### Network: active layer

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `virtual_velocity_m_yr` | `float` | `130` | `param` | - | Virtual velocity of bed-material sand (m/yr). | Network mode. Long-term mean of hop length over rest time. 130 m/yr is Benda &amp; Dunne's value for a gravel-dominated bed; sand moves faster. |
| `active_layer_thickness_metres` | `float` | `0.5` | `param` | - | Active-layer thickness (m) over which production is averaged. | - |
| `active_layer_resolution` | `string` | `auto` | `param` | - | auto, reach or pixel: one active-bed reservoir pair per reach, or one per channel pixel. | reach: per link (reach between junctions), a reservoir for material from upstream (residence = reach length / v) and one for the reach's lateral inputs (their quartz-weighted mean remaining length / v). It stores the same quartz as the pixel chain, so the mean transit gain is the same; only the transit-time distribution differs, and the reach's own gain appears at its outlet pixel. Runs step reaches, not pixels, which is much faster. pixel: a chain of per-pixel reservoirs. auto: pixel for well_mixed_lauer_willenbring (which traces every pixel), reach otherwise. |
| `water_depth_metres` | `float` | `0` | `param` | - | Water depth shielding the bed (m). | Network mode. 0 = bed exposed (the upper bound on production). |

### Network: storage model

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `storage_model` | `string` | `reach_capacity` | `param` | - | Storage model of the full run. | reach_capacity = deposits in links filled and emptied by Gumbel floods with exact stratigraphy. well_mixed_yanites = one well-mixed bucket per link (Yanites et al. 2009). well_mixed_lauer_willenbring = a floodplain exchanging with the channel at every pixel (Lauer &amp; Willenbring 2010). none = no channel storage (the full run is the active bed plus any hollows). hollow_network = Benda &amp; Dunne (1997a, b), preset oregon_coast_range: statistical hollows, fire and debris flows in hollow_network_cell_size_metres cells set when the erosion budget reaches the network (mass is conserved against the erosion rates), and their segment routing replaces the active bed of the full run. Set threshold_contributing_pixels to about a third-order basin (their first- and second-order channels are inside the cells). event_fill = a HYBRID valley-floor store per link filled only by events: hollow failures (hollow_model) become debris flows that scour steep links and deposit below event_fill_deposition_gradient (Benda &amp; Dunne 1997a), and prescribed debris flows or landslide fills (event_fill_events_fname); the channel then incises a slot and widens into the fill (Croissant et al. 2017), so fill beside a debris-flow path survives (Lancaster &amp; Casebeer 2007). With no hollows and no events it stores nothing and the full run equals the reference run. |
| `channel_width_coefficient` | `float` | `0.0011265` | `param` | - | k in channel width W = k A^b (A in m^2, W in m). | Default fitted to ~1 m at 4 km^2 and ~10 m at 694 km^2. With storage_model hollow_network, if this is not given the routing channels are 3 m wide at 3 km^2 (k = 3 / (3e6)^b, b = channel_width_exponent). |
| `channel_width_exponent` | `float` | `0.4466` | `param` | - | b in W = k A^b. | - |
| `valley_to_channel_width_ratio` | `float` | `10` | `param` | - | Valley-floor (store) width over channel width. | - |

### Network: reach_capacity

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `max_storage_thickness_metres` | `float` | `2` | `param` | - | Thickness of a full store (m). | - |
| `flood_anchor_return_period_1_yr` | `float` | `10` | `param` | - | Return period (yr) of the first flood-size anchor. | Package size (years of the link's mean load) is linear in the Gumbel reduced variate through two anchors. An assumption to test. |
| `flood_anchor_load_years_1` | `float` | `0.5` | `param` | - | Package of the first anchor flood, in years of the link's mean load. | - |
| `flood_anchor_return_period_2_yr` | `float` | `100` | `param` | - | Return period (yr) of the second flood-size anchor. | - |
| `flood_anchor_load_years_2` | `float` | `5` | `param` | - | Package of the second anchor flood, in years of the link's mean load. | - |
| `flood_extent` | `string` | `basin` | `param` | - | basin = one flood per year for the whole network; link = each link draws its own. | - |
| `flood_response` | `string` | `erode_or_deposit` | `param` | - | erode_or_deposit or erode_then_deposit. | erode_or_deposit: at each link a flood erodes or deposits its package; the equilibrium controller sets the share that erode. erode_then_deposit: every flood erodes then deposits. |
| `target_fill_fraction` | `float` | `0.5` | `param` | - | Network fill (stored mass over capacity) held after spin-up. | A starting guess to test; there are no data. |
| `target_fill_drift_per_kyr` | `float` | `0` | `param` | - | Change in the target fill per kyr after spin-up (relaxed mode). | - |
| `withhold_fraction` | `float` | `0.5` | `param` | - | Share of a link's outflow withheld to repay borrowed event supply. | reach_capacity and event_fill (whose prescribed events are borrowed). |
| `controller_window_yr` | `float` | `200` | `param` | - | Years between adjustments of the equilibrium controller. | - |
| `random_seed` | `int` | `33` | `param` | - | Seed of the flood stream and the erode-or-deposit draws. | Hollows fail in the storms of the same stream (and follow flood_extent). event_fill flushes in the floods of the hollows' stream (same seed), so flushes fall in their storm years; reach_capacity mixes the seed, so its floods are a different stream. |

### Network: hollows

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `hollow_model` | `string` | `none` | `param` | - | none, prescribed or geometric: hollows at the head of every first-order channel. | One hollow per channel head, so the channel-initiation threshold sets how many. Each traps (1 - V/V_max) of the sediment its head receives from upslope, so it fills fast at first and slower as it fills, and keeps it as dated layers with production at depth. prescribed: every hollow holds hollow_capacity_m3. geometric: the hollow is the patch of pixels above the head steeper than hollow_critical_gradient (3x3 gradient) and connected to it along D8 flow paths; capacity = patch area x hollow_colluvium_depth_metres; a head with no steep patch has no hollow. Hollows are in the full run only. |
| `hollow_capacity_m3` | `float` | `500` | `param` | - | Capacity of every hollow (m^3), prescribed hollows. | A placeholder to set per landscape. |
| `hollow_critical_gradient` | `float` | `0.4` | `param` | - | Gradient (m/m) above which a pixel above a channel head is part of its hollow (geometric). | - |
| `hollow_colluvium_depth_metres` | `float` | `1` | `param` | - | Depth (m) of a full hollow. | Geometric: capacity = patch area x depth. Prescribed: hollow area = capacity / depth (production at depth needs a thickness). Benda &amp; Dunne (1997a) report scar depths of 0.4-2.0 m. |
| `hollow_packet_interval_yr` | `int` | `10` | `param` | - | Years of trapped sediment laid as one hollow layer. | Bounds the number of layers; sediment waiting in a packet does not yet produce at depth. |
| `hollow_trigger_return_period_yr` | `float` | `20` | `param` | - | Return period (yr) of the smallest storm that can make hollows fail. | In a storm year each hollow fails with probability trigger / mean recurrence. A placeholder. |
| `hollow_mean_recurrence_yr` | `float` | `2500` | `param` | - | Mean interval (yr) between failures of one hollow; 0 = hollows never fail. | Benda &amp; Dunne (1997a): 500-4000 yr, mean about 2500, in the Oregon Coast Range. |

### Network: event_fill

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `event_fill_slot_width_fraction` | `float` | `0.3` | `param` | - | Share of the valley floor the channel occupies in a fresh fill (slot); PLACEHOLDER rule: every deposit resets the slot to it. | Croissant et al. (2017): channels in fresh landslide fills down to about 0.3 of the valley width. PLACEHOLDER rule: every new deposit resets the slot to this fraction. |
| `event_fill_incision_rate_m_yr` | `float` | `0.2` | `param` | - | PLACEHOLDER. Vertical incision rate (m/yr) of the slot through a fill (Croissant phase 1). | Benda &amp; Dunne (1997b, section 4.1) give a 4.0 m deposit eroded in 20 yr. |
| `event_fill_riser_retreat_rate_m_yr` | `float` | `0.06` | `param` | - | PLACEHOLDER. Retreat rate (m/yr) of each bank into the fill (PLACEHOLDER rule: only once the slot is at bedrock). | Croissant phase 2: the slot widens by 2 x rate / mean valley width a year. From the terrace bank erosion of Benda &amp; Dunne (1997b, section 3.2). PLACEHOLDER rule: widening starts only when the slot reaches bedrock (Croissant et al. 2017 report the change after 50-70 % of a fill has gone). |
| `event_fill_riser_retreat_order` | `string` | `nearest_first` | `param` | - | PLACEHOLDER. nearest_first or proportional: which fill the widening slot takes. | nearest_first cuts the fill next to the slot to bedrock; proportional takes the same share of every fill strip's width (Croissant's random lateral erosion in expectation). |
| `event_fill_stranded_fraction` | `float` | `0` | `param` | - | Outer share of the valley floor never eroded (stranded fill). | Croissant et al. (2017): up to 0.1 in their extreme case. Must be below 1 - event_fill_slot_width_fraction. |
| `event_fill_flood_return_period_yr` | `float` | `10` | `param` | - | PLACEHOLDER. Return period (yr) of the smallest flood that flushes the slot. | Floods are the Gumbel stream of the hollows (random_seed, flood_extent). |
| `event_fill_flood_scour_depth_metres` | `float` | `0.5` | `param` | - | PLACEHOLDER. Depth (m) a flushing flood lowers the slot; 0 = no flush. | Equal to Benda &amp; Dunne's 0.5 m active layer. |
| `event_fill_debris_flow_path_width_metres` | `float` | `5` | `param` | - | PLACEHOLDER. Width (m) of the path a debris flow scours. | Fill outside the path survives the flow (Lancaster &amp; Casebeer 2007). A path narrower than the slot leaves fill in the slot, which the next incision or flush takes in one cut. |
| `event_fill_debris_flow_scour_depth_metres` | `float` | `0` | `param` | - | Depth (m) a debris flow scours below the channel bed; 0 = to bedrock. | Benda &amp; Dunne (1997a): first- and second-order channels scoured to bedrock; applied here to every link. |
| `event_fill_deposition_gradient` | `float` | `0.061` | `param` | - | Link gradient (m/m) below which a debris flow stops and deposits (PLACEHOLDER rule: it does not scour the link it stops in). | Benda &amp; Dunne (1997a): debris flows deposit below 3.5 deg (tan 3.5 deg = 0.061). The link gradient is the mean channel gradient over the link on the routed DEM. Steeper links are scoured and passed. PLACEHOLDER rule: a debris flow does not scour the link it stops in. |
| `event_fill_deposit_geometry` | `string` | `wedge` | `param` | - | sheet or wedge: how a debris flow deposits (PLACEHOLDER rule: every deposit is a sheet of uniform thickness). | sheet: the whole flow moves on through steep links. wedge: a share 1 - exp(-L / event_fill_wedge_length_metres) stays in each steep link of length L. Every deposit is a sheet of uniform thickness over the link's valley floor (PLACEHOLDER rule: it does not fill the slot first). |
| `event_fill_wedge_length_metres` | `float` | `1000` | `param` | - | PLACEHOLDER. E-folding length (m) of wedge deposition. | - |
| `event_fill_events_fname` | `string` | `NULL` | `param` | - | CSV of prescribed events: year,latitude,longitude,volume_m3,event_type (PLACEHOLDER rule: events take the composition of their link's lateral input). | event_type debris_flow or landslide; year is the model year (0 = first spin-up year). Points are snapped to the channel as samples are. A landslide is a fill sheet in its link with no scour; a debris flow starts at its link. Their mass (volume x fill_density_kg_m3) is borrowed and repaid by withholding withhold_fraction of the link's outflow. PLACEHOLDER rule: prescribed events carry the composition of the link's lateral input. |
| `event_fill_events_snap_max_search_radius_pixels` | `int` | `3` | `param` | - | Maximum search radius (pixels) when snapping events to the channel. | - |
| `event_fill_inventory_interval_yr` | `float` | `500` | `param` | - | Years between inventory snapshots (deposit ages in the floors) in the reported window. | Inventory ages are sampled by volume (Lancaster &amp; Casebeer's bank ages), not transit times. |
| `event_fill_statistics_bands` | `string` | - | `param` | - | Bands for pooled residence statistics: min_km2,max_km2,min_gradient,max_gradient;... | Each band pools the links with drainage area in [min, max) km^2 and gradient in [min, max) m/m. Empty: no bands file. |

### Network: outputs

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `write_event_fill_inventory_csv` | `bool` | `false` | `switch` | - | Write every deposit in every strip of every floor at the end of the run. | - |
| `write_segment_depth_series_csv` | `bool` | `true` | `switch` | - | Write the yearly stored depths of the depth_series_drainage_areas_km2 segments. | - |
| `single_sample_mixing_lengths_metres` | `string` | `100,1000,10000` | `param` | - | Comma-separated mixing lengths (m) for the single-sample model; NULL: off. | Network mode. Output file: &lt;stem&gt;_storage_single_samples.csv. A field sample taken in year y mixes the bed over a mixing length L upstream, which at virtual_velocity_m_yr holds the sand of the last w = L / v years (rounded, at least 1, at most report_window_yr). Its concentration is the mean of the flux at the sample point over those years (APPROXIMATION: the flux at the point stands for the flux along L). One sample per reported year from year w on; the file gives their spread, their storage signal against the reference run's mean, and how often that signal exceeds the detection limit, at the network outlet (point_id -1) and every snapped sample point. L is a reach length with no basis yet, so it is swept (D25); the default sweep, 100 m to 10 km, is about 1 to 80 yr at 130 m/yr. |
| `write_output_format` | `string` | `cog` | `param` | - | Raster format: cog, gtiff or same_as_input. | - |
| `write_run_concentration_rasters` | `bool` | `true` | `switch` | - | Write per-run concentration and C-14/Be-10 rasters. | - |
| `write_storage_signal_rasters` | `bool` | `true` | `switch` | - | Write storage and transit signal rasters. | - |
| `write_stored_fraction_raster` | `bool` | `true` | `switch` | - | Write the share of the flux that has been stored. | - |
| `write_hollow_patch_raster` | `bool` | `true` | `switch` | - | Write the hollows: hollow id on each patch pixel (geometric) or head pixel (prescribed). | Ids match the hollow_id column of _storage_hollows.csv. |

### Network: hollow_network

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `hollow_network_preset` | `string` | `oregon_coast_range` | `param` | - | Parameter set of hollow_network. | oregon_coast_range: Benda &amp; Dunne's values for the North Fork Smith River (1997a, b). |
| `hollow_network_cell_size_metres` | `float` | `1000` | `param` | - | Size (m) of the cells, each with 100 hollows and 13 first- and second-order channels. | Benda &amp; Dunne's 1 km^2 cells. A cell takes part if it holds a channel pixel; its budget is the lateral input of its channel pixels. |
| `hollow_network_supply_spin_up_yr` | `int` | `4000` | `param` | - | Years the supply model runs before the tracer starts. | Its second half gives the hollow failure rate that sets the hollows' share of the budget. |
| `transport_capacity_t_km2_yr` | `float` | `150` | `param` | - | Mean annual transport under copious supply (t/km^2/yr), times drainage area. | Benda &amp; Dunne (1997b): lognormal, 0.24 log10 units; one draw a year for the basin, or per link with flood_extent link (from random_seed). |
| `fan_terrace_release` | `string` | `bank_erosion` | `param` | - | How fans and terraces release debris-flow deposits: bank_erosion or residence. | bank_erosion (Benda &amp; Dunne 1997b): each link's fan or terrace store releases a constant amount a year equal to its long-term mean input (the running mean over the run), as their constant bank erosion rates (0.02 m/yr fans, 0.06 m/yr terraces) were chosen to do; the bank length these rates imply is reported. residence: each deposit drains at volume / tau with tau lognormal (fan_terrace_residence_yr; not in the papers). |
| `fan_terrace_residence_yr` | `float` | `500` | `param` | - | Median residence time (yr) of a fan or terrace deposit, with fan_terrace_release residence. | Each deposit draws its residence time tau from a lognormal and drains at volume / tau, so its release falls as it empties. A placeholder. |
| `fan_terrace_residence_log10_sd` | `float` | `0.3` | `param` | - | Spread (log10 units) of the lognormal fan and terrace residence time. A placeholder. | - |
| `low_order_channel_residence_yr` | `float` | `1000` | `param` | - | Median residence time (yr) of a deposit in a first- or second-order channel store. | As for fans: lognormal per deposit (each year's creep, each landslide or debris flow), draining at volume / tau into the network; debris flows still scour the stores completely. A placeholder. |
| `low_order_channel_residence_log10_sd` | `float` | `0.3` | `param` | - | Spread (log10 units) of the lognormal low-order channel residence time. A placeholder. | - |
| `fan_terrace_thickness_metres` | `float` | `2` | `param` | - | Thickness (m) over which production in fans and terraces is averaged. A placeholder. | - |
| `hollow_length_metres` | `float` | `125` | `param` | - | Length (m) of each Benda &amp; Dunne hollow: it holds its eq. 2 cross-section times this. | Benda &amp; Dunne (1997a section 4.7): a 125 m scar, which with a 1.5 m failure depth gives their 1200 m^3 landslide. The hollows' fill comes off each cell's budget first. |
| `segment_overflow_material` | `string` | `alluvium` | `param` | - | What a full routing segment's overflow becomes downstream: alluvium or colluvium. | alluvium: spilled colluvium joins the next segment's fluvial bed material (counted in the wave state). colluvium: spilled colluvium stays colluvium (a deposit longer than its segment), across link ends too. The cap (max_storage_thickness_metres) is not in Benda &amp; Dunne. |
| `hollow_min_failure_depth_metres` | `float` | `1.3` | `param` | - | A Benda &amp; Dunne hollow fails only when unstable and at least this deep (m); 0: no limit. | Not in the papers: they fix every landslide at 1.5 m (1200 m^3) with a ~2500 yr mean interval. 1.3 m gives about that interval on North Fork Smith (2540 yr, mean failure depth 1.42 m). |
| `low_order_channel_width_metres` | `float` | `2` | `param` | - | Width (m) of the cells' first- and second-order channel stores. A placeholder. | Sets their thickness, over which production is averaged. |
| `depth_series_drainage_areas_km2` | `string` | `3,25,215` | `param` | - | Drainage areas (km^2, comma separated) of the segments whose depths are written each year. | The segment with the nearest area; Benda &amp; Dunne's Figures 4 and 5 use 3, 25 and 215. |

### Network: well_mixed

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `storage_depth_coefficient` | `float` | `2` | `param` | - | Store thickness h = c A^d (A in m^2, h in m): c. | Yanites bucket depth or Lauer &amp; Willenbring bank height. |
| `storage_depth_exponent` | `float` | `0` | `param` | - | d in h = c A^d. | - |
| `migration_rate_m_yr` | `float` | `0.24` | `param` | - | Channel migration rate (m/yr). | Lauer &amp; Willenbring. Default: the Neuse value of their Table 2. |
| `sinuosity` | `float` | `1.8` | `param` | - | Channel sinuosity. | Lauer &amp; Willenbring. |
| `aggradation_rate_m_yr` | `float` | `0` | `param` | - | Valley aggradation rate (m/yr). | Lauer &amp; Willenbring: material lost to the valley fill. |
| `floodplain_class_fraction` | `float` | `0.75` | `param` | - | Fraction of the floodplain in the tracked size class. | Lauer &amp; Willenbring. |

### Network: run

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `spin_up_yr` | `int` | `30000` | `param` | - | Years run before reporting. | Long enough for every store to reach its own steady state. The slowest mode of a well-mixed store is C-14 decay (1/lambda = 8.3 kyr); 20 kyr left errors of 1-4 % against the analytical solutions, 30 kyr does not. |
| `report_window_yr` | `int` | `5000` | `param` | - | Years over which reported values are flux-weighted means. | - |
| `sample_points_fname` | `string` | `NULL` | `param` | - | CSV of sample points (latitude, longitude). | Network mode. Points are snapped to the channel and inverted for apparent erosion rates in every run. |

### Sample basins

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `sample_basin_keep_incomplete` | `bool` | `false` | `param` | - | Keep (and invert) a sample whose basin reaches an open DEM edge or nodata. | By default such a basin is incomplete: part of its catchment is outside the DEM, so its concentration cannot be compared with the basin the DEM gives, and the sample is reported as incomplete_basin and not used. Set true only when the DEM is the whole world of the problem, as for a synthetic landscape whose samples sit at the DEM outlet on the edge. |
| `sample_basin_snapping_method` | `string` | `reported_area` | `param` | - | How a sample point is snapped to the channel network: reported_area, expanding_square, downstream, largest_area or none. | The search starts at the sample's own pixel. reported_area takes the nearest channel cell whose drainage area is within sample_basin_area_mismatch_tolerance of the sample's reported area, else the cell closest in area; without a reported area (always the case for cosmogenic samples) it is expanding_square, the nearest channel cell. largest_area takes the cell with the most contributing pixels within the search radius. In lsdtt-chi-analysis it replaces erosion_rate_snapping_method (still accepted, with a warning). Choosing a method, the sample statuses, and complete basins: https://lsdtopotools.github.io/lsdtt3/design_and_algorithms/points_to_basins.html |
| `sample_basin_snap_max_search_radius_metres` | `float` | `300` | `param` | - | Search radius for snapping a sample, in metres. | Converted to pixels with the cell size and rounded up, so a parameter file stays valid across resolutions. In lsdtt-chi-analysis it replaces erosion_rate_snap_max_distance_metres (still accepted, with a warning). |
| `sample_snap_max_search_radius_pixels` | `int` | `-1` | `param` | - | Deprecated: use sample_basin_snap_max_search_radius_metres. The sample snap radius in pixels; -1 = not set. | When set (&gt;= 0) it is used as it is in place of the radius in metres, with a warning. Kept so existing parameter files give the same snaps. |

### Grain history

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `grain_history_mode` | `string` | `sedres_match` | `param` | - | sedres_match or forward. | sedres_match = Ben-Israel et al. (2022) SedRes: each grain is followed through burial episodes until its Be-10 and Al-26 both match a sample (residence time: grain_residence_time). forward = grains start at given concentrations and go through grain_n_episodes episodes; their transit times and concentrations are written. |
| `grain_samples_fname` | `string` | `NULL` | `param` | - | CSV of samples for sedres_match, relative to read_path. | Columns sample_name, be10_atoms_g, be10_uncertainty_atoms_g, al26_atoms_g, al26_uncertainty_atoms_g (1 sigma). |
| `grain_site_latitude_degrees` | `float` | `45` | `param` | - | Mean latitude of the river, for production. | Production is Stone (2000) scaling as SedRes's Stone2000.m does it (latitude rounded to the nearest 10 degrees picks the coefficients; \|latitude\| is used), with the SedRes sea-level high-latitude rates. |
| `grain_site_elevation_metres` | `float` | `50` | `param` | - | Mean elevation of the river (m), for production. | - |
| `grain_depth_distribution` | `string` | `exponential` | `param` | - | exponential or uniform: burial depth of each episode. | exponential has mean grain_mean_depth_metres; with grain_residence_time first_match it reproduces Ben-Israel et al. (2022) Table 1. uniform draws on [0, 2 grain_mean_depth_metres] (SedRes HdistType 2, the setting in BeAlResTime_father.m and the paper's text, which gives medians 1.2-2x the published ones). |
| `grain_residence_time` | `string` | `first_match` | `param` | - | first_match or midpoint: a matched grain's residence time. | first_match = the first time both nuclides match (reproduces Ben-Israel et al. 2022 Table 1). midpoint = midpoint of the first and last matching times (the paper's Section 2.3.2 text). |
| `grain_mean_depth_metres` | `float` | `10` | `param` | - | Mean burial depth of an episode (m). | - |
| `grain_duration_distribution` | `string` | `exponential` | `param` | - | exponential, uniform or tempered_pareto: duration of each episode. | exponential has mean grain_duration_yr (SedRes TdistType 1, rounded to whole years when grain_round_durations); uniform draws on [0, grain_duration_yr]; tempered_pareto is Torres et al. (2017) Eq. 14 scaled by T_cut (a HYBRID with SedRes depths). |
| `grain_duration_yr` | `float` | `20` | `param` | - | Mean (exponential) or maximum (uniform) episode duration (yr). | - |
| `grain_round_durations` | `bool` | `true` | `param` | - | Round exponential durations to whole years, as SedRes does. | - |
| `n_grains` | `int` | `1000` | `param` | - | Grains per sample (sedres_match) or in total (forward). | Ben-Israel et al. (2022) used 1000. |
| `grain_max_time_yr` | `float` | `1e6` | `param` | - | sedres_match: a grain is followed for at most this long (yr). | - |
| `grain_max_steps` | `int` | `1000000` | `param` | - | sedres_match: at most this many episodes per grain. | - |
| `grain_max_inherited_be10_atoms_g` | `float` | `-1` | `param` | - | sedres_match: inherited Be-10 is drawn on [0, this] (atoms/g). | Negative: the SedRes rule, min over the samples of (Be-10 - its uncertainty). Inherited Al-26 is 6.75 x Be-10. |
| `grain_n_episodes` | `int` | `0` | `param` | - | forward: episodes per grain. | 0: Torres et al. (2017) n_x = nearest integer of torres_channel_length_metres / x_tran with x_tran = Q_s / (E_L h) (Eq. 4), at least 1. |
| `grain_initial_be10_atoms_g` | `float` | `0` | `param` | - | forward: Be-10 of every grain at the start (atoms/g). | - |
| `grain_initial_al26_atoms_g` | `float` | `0` | `param` | - | forward: Al-26 of every grain at the start (atoms/g). | - |
| `write_grain_histories_csv` | `bool` | `true` | `output` | - | Output file: &lt;stem&gt;_grain_history_grains.csv, one row per grain. | - |

### Grain history: Torres durations

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `torres_gamma` | `float` | `1.2` | `param` | - | Torres et al. (2017) Eq. 14 scale gamma. | Their fit to meandering-model storage durations (Fig. 3a). |
| `torres_alpha` | `float` | `0.8` | `param` | - | Torres et al. (2017) Eq. 14 tail index alpha. | - |
| `torres_beta` | `float` | `120` | `param` | - | Torres et al. (2017) Eq. 14 tempering beta (units of T_cut). | - |
| `torres_t_cut_yr` | `float` | `0` | `param` | - | Cutoff time T_cut (yr) scaling the tempered Pareto. | 0: T_cut = torres_c1 x torres_channel_width_metres / torres_max_lateral_migration_m_yr (Eq. 3). Torres et al.'s meandering model had T_cut = 350 yr. |
| `torres_c1` | `float` | `13.6` | `param` | - | Torres et al. (2017) Eq. 3 constant c1 (13.6 +- 3.3). | - |
| `torres_channel_width_metres` | `float` | `0` | `param` | - | Channel width w (m), Eq. 3. | - |
| `torres_max_lateral_migration_m_yr` | `float` | `0` | `param` | - | Maximum lateral migration rate E_L,max (m/yr), Eq. 3. | - |
| `torres_channel_length_metres` | `float` | `0` | `param` | - | Channel length L (m) for n_x. | - |
| `torres_sediment_flux_m3_yr` | `float` | `0` | `param` | - | Volumetric sediment flux Q_s (m^3/yr), Eq. 4. | - |
| `torres_mean_lateral_migration_m_yr` | `float` | `0` | `param` | - | Mean lateral migration rate E_L (m/yr), Eq. 4. | - |
| `torres_channel_depth_metres` | `float` | `0` | `param` | - | Channel depth h (m), Eq. 4. | - |

### Ensemble

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `ensemble_design` | `string` | `seeds` | `param` | - | seeds, morris, sobol or list: the runs of analysis_mode ensemble. | Every run is a network-mode run with the network parameters of this file as the base. seeds = one run per ensemble_random_seeds value. morris = Morris (1991) trajectories over the factors of ensemble_factors_fname (morris_trajectories x (factors + 1) runs). sobol = the Saltelli et al. (2010) A, B, AB_i design (sobol_base_samples x (factors + 2) runs). list = one run per row of ensemble_list_fname. morris, sobol and list designs are repeated for each model seed. Sample points are required. Outputs: &lt;write_fname&gt;_ensemble_runs.csv (one row per run and sample point), _ensemble_design.csv (morris, sobol), _ensemble_morris.csv and _ensemble_morris_summary.csv, _ensemble_sobol.csv. |
| `ensemble_random_seeds` | `string` | `33` | `param` | - | Comma-separated model random_seed values. | seeds: the realisations. morris, sobol, list: every run of the design uses one seed (common random numbers) and the design is repeated for each seed. |
| `ensemble_factors_fname` | `string` | `NULL` | `param` | - | CSV of factors for morris and sobol: factor,low,high,scale (scale linear or log10). | Relative to read_path. Each factor is a float or int network parameter (an int is rounded to the nearest whole number; the value used is written). String and bool parameters, output switches, random_seed and unknown names are refused. |
| `ensemble_list_fname` | `string` | `NULL` | `param` | - | CSV for the list design: header = network parameter names, one run per row. | Relative to read_path. Any network parameter type, strings included (source raster prefixes, storage_model). Output switches, random_seed, sample_points_fname and single_sample_mixing_lengths_metres are refused. |
| `morris_trajectories` | `int` | `10` | `param` | - | Number of Morris trajectories (r). | - |
| `morris_levels` | `int` | `4` | `param` | - | Number of Morris grid levels (p, even). | - |
| `sobol_base_samples` | `int` | `64` | `param` | - | Base sample size N of the Saltelli design. | Indices converge as N^-1/2 (pseudo-random draws). |
| `sobol_bootstrap_samples` | `int` | `200` | `param` | - | Bootstrap resamples for the Sobol standard errors and 95 % intervals. | The bootstrap seed is ensemble_design_seed + 1. |
| `ensemble_design_seed` | `int` | `1` | `param` | - | Seed of the Morris or Saltelli design. | The design is a function of this seed only, on every platform. |
| `ensemble_process_name` | `string` | `NULL` | `param` | - | Process label written in every row (e.g. storage_reach_capacity, step_change). | analysis_mode attribution names its ensembles itself; this label is for the reader. NULL writes the storage_model. |
| `ensemble_write_run_files` | `bool` | `false` | `switch` | - | Write each run's network CSVs as &lt;write_fname&gt;_e&lt;run&gt;_*.csv. | Rasters are never written in ensemble runs. |
| `ensemble_max_runs` | `int` | `2000` | `param` | - | Refuse to start a design with more runs than this. | A guard against a mistyped design running for days. |

### Attribution

| Parameter | Type | Default | Role | Parent | Description | Guidance |
|---|---|---|---|---|---|---|
| `attribution_ensembles` | `string` | `NULL` | `param` | - | Process ensembles: name:file[:prior];name:file[:prior] (files relative to read_path). | Each file is an &lt;write_fname&gt;_ensemble_runs.csv of analysis_mode ensemble; the name labels the process (letters, digits, _ and -). prior is a relative weight (default 1): an input, not a result. Every file must carry the same sample points. Outputs: &lt;write_fname&gt;_attribution_grid.csv, _attribution_detectable.csv, _attribution_members.csv, _attribution_summary.csv. |
| `attribution_baseline_fname` | `string` | `NULL` | `param` | - | _ensemble_runs.csv of a steady, no-storage run: the baseline of the two-isotope view. | Its reference-run Be-10 and C-14/Be-10 at each point (mean over its rows there) are the baseline. NULL: the two-isotope view is skipped. |
| `attribution_sigma_be10` | `float` | `0.03` | `param` | - | Relative analytical uncertainty of Be-10. | The Be-10 detection limit is this plus attribution_buffer. The apparent-rate view uses the same limit for the rate (PLACEHOLDER). |
| `attribution_sigma_c14` | `float` | `0.03` | `param` | - | Relative analytical uncertainty of C-14. | The ratio limit is the two uncertainties in quadrature plus attribution_buffer. |
| `attribution_buffer` | `float` | `0` | `param` | - | Margin added to both detection limits. | - |
| `attribution_apparent_min_x` | `float` | `-0.5` | `param` | - | Lowest observation of the grid on x = eps_app,Be10 / eps_true - 1 (apparent view). | - |
| `attribution_apparent_max_x` | `float` | `0.5` | `param` | - | Highest observation of the grid on x = eps_app,Be10 / eps_true - 1 (apparent view). | - |
| `attribution_apparent_x_nodes` | `int` | `101` | `param` | - | Grid nodes on x = eps_app,Be10 / eps_true - 1 (apparent view). | - |
| `attribution_apparent_min_y` | `float` | `-0.5` | `param` | - | Lowest observation of the grid on y = eps_app,C14 / eps_app,Be10 - 1 (apparent view). | - |
| `attribution_apparent_max_y` | `float` | `0.5` | `param` | - | Highest observation of the grid on y = eps_app,C14 / eps_app,Be10 - 1 (apparent view). | - |
| `attribution_apparent_y_nodes` | `int` | `101` | `param` | - | Grid nodes on y = eps_app,C14 / eps_app,Be10 - 1 (apparent view). | - |
| `attribution_two_isotope_min_dbe10` | `float` | `-0.5` | `param` | - | Lowest observation of the grid on Be-10 / baseline - 1 (two-isotope view). | - |
| `attribution_two_isotope_max_dbe10` | `float` | `0.5` | `param` | - | Highest observation of the grid on Be-10 / baseline - 1 (two-isotope view). | - |
| `attribution_two_isotope_dbe10_nodes` | `int` | `101` | `param` | - | Grid nodes on Be-10 / baseline - 1 (two-isotope view). | - |
| `attribution_two_isotope_min_dr1410` | `float` | `-0.5` | `param` | - | Lowest observation of the grid on C-14/Be-10 / baseline - 1 (two-isotope view). | - |
| `attribution_two_isotope_max_dr1410` | `float` | `0.5` | `param` | - | Highest observation of the grid on C-14/Be-10 / baseline - 1 (two-isotope view). | - |
| `attribution_two_isotope_dr1410_nodes` | `int` | `101` | `param` | - | Grid nodes on C-14/Be-10 / baseline - 1 (two-isotope view). | - |

<!-- END GENERATED CLI PARAMETERS -->
