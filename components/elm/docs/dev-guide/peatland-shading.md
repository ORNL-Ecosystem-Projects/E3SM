# Moss understory and surface shading

`use_moss_understory` enables the moss lower-surface solve beneath vascular
patches. In SP it uses a prescribed moss LAI stream; in CN it also activates
the PFT-18 biological overlay and its carbon, nitrogen, and phosphorus
states. Host-canopy transmission supplies moss light, so the former separate
shrub-to-moss PAR attenuation option has been removed.

## Shared bog-tree shade for moss photosynthesis

`use_shared_bog_tree_moss_shading` is an optional one-way carbon sensitivity
under `use_moss_understory`. For moss photosynthesis it combines a bog-wide
tree layer with a shrub layer averaged separately over each bog topounit.
Evergreen and deciduous tree patch optical depths are weighted by their
gridcell areas and divided by the full bog area. Shrub optical depths are
weighted by patch area and divided by the parent topounit area. The layers
are then composed in direct and diffuse PAR. Every vascular host within a
given hummock or hollow receives the same moss PAR; fen and non-bog hosts
keep their local moss light. The tree layer uses bog-average foliage density,
whereas the shrub layer uses topounit-average foliage density.

`use_shared_bog_shrub_moss_shading` optionally pools shrub optical depth over
the entire bog instead of separately within hummock and hollow. Each shrub
patch contributes in proportion to its gridcell area, and the common shrub
depth is divided by the summed bog area. The 25% tree-gap and shaded-tree
paths both pass through this same shrub layer. Shrub biomass, nutrient and
water states, and host-canopy energy stay on their original patches. The
option is false by default and requires shared bog-tree moss shading.

`bog_tree_gap_fraction` optionally assigns a fixed fraction of the bog moss
surface to gaps in the shared tree canopy. The topounit shrub layer shades
both the gap and tree-canopy paths. Moss photosynthesis is evaluated once for
each path and their fluxes are area-weighted, retaining the nonlinear light
response. PAR history reports the area-weighted light, not either path
separately. A 0.25 gap fraction is an initial structural sensitivity, not an
observation-based SPRUCE estimate; it is the provisional default when shared
shading is enabled. Set the fraction to zero to recover the previous
shared-shading calculation. The shared-shading option itself remains off by
default, preserving non-peatland behavior. Host canopy energy remains
patch-local.

This is a first-order virtual-canopy calculation using optical depths
diagnosed from each patch's existing two-stream solve. It reproduces a
recalculation at area-average leaf area for pure exponential extinction, but
it does not re-solve two-stream scattering or reflections between the layers.
An explicit two-stream virtual-canopy calculation remains a separate step.

In a zero-gap SPRUCE sensitivity continued for 43 accelerated-spinup years from the
same year-110 restart, this common light field gave all vascular moss hosts
identical PAR within each bog topounit. In year 111, daylight moss PAR was
about 11% of incoming PAR in the hollow and 8% in the hummock. Moss NPP
declined to nearly zero in both by years 145–153. Thus the optical-depth
prototype should remain an experimental option; its shared light field does
not yet sustain the observed moss cover.

Only the PAR passed to moss photosynthesis changes. The moss GPP input to its
separate biological PFT-18 state therefore feeds back on biomass, LAI, and
nutrient demand. Host canopy radiation, ground absorption, evaporation, and
energy remain patch-local. `MOSS_UNDERSTORY_PAR` records the light used for
moss photosynthesis; `MOSS_UNDERSTORY_PAR_LOCAL` records the unchanged local
light. Direct and diffuse histories report the components of the light used
for photosynthesis. This is not a conservative common-canopy radiation and
energy solve, so it should be treated as a sensitivity experiment rather than
a final production physics option. It is false by default.

## Surface-structure ground shading

`use_surface_structure_shading` applies optional, topounit-resolved shading by
boardwalks or other surface structures. Two optional variables configure each
topounit in the surface dataset:

* `TopounitStructureShadeFrac`: fraction of the topounit covered by the
  structure, from zero to one.
* `TopounitStructureLightTrans`: shortwave transmissivity through the covered
  area, from zero to one.

If either variable is absent, its no-effect default is used: zero covered
fraction and unit transmission. The effective multiplier on ground shortwave
absorption is

```
1 - TopounitStructureShadeFrac * (1 - TopounitStructureLightTrans)
```

The reduction is applied consistently to soil, snow, snow-layer, and aerosol
forcing absorption diagnostics. The removed ground absorption is assigned to
reflected shortwave so the modeled land-surface energy budget remains closed.
The option is false by default, so adding the optional surface properties does
not activate the physics by itself.

OLMT generates both properties with their no-effect defaults for topounit
cases. An active configuration can override individual values through
`[surface_data]`; each comma-separated triplet is a zero-based topounit index,
zero-based gridcell index, and value:

```ini
[case_options]
use_surface_structure_shading = .true.

[surface_data]
TopounitStructureShadeFrac = 0, 0, 1.0, 1, 0, 0.0, 2, 0, 0.0
TopounitStructureLightTrans = 0, 0, 0.5, 1, 0, 1.0, 2, 0, 1.0
TopounitStructureSnowRetention = 0, 0, 0.8, 1, 0, 1.0, 2, 0, 1.0
```

This example gives topounit 0 a 50% effective reduction in ground shortwave
absorption, retains 80% of its incident snowfall, and leaves topounits 1 and 2
unchanged. This example is an optional structure-shading experiment. The current
SPRUCE OLMT production configurations leave fen structure shading off.

`TopounitStructureSnowRetention` is independent of the radiation switch and
is applied directly to each topounit's snowfall forcing. It defaults to one,
so existing surface datasets are BFB. Rainfall is deliberately unchanged:
SPRUCE frustum rain drains inside the enclosure, while cleared or shed snow
can leave the enclosed land area. Snow removed this way is therefore an
external structure loss rather than surface runoff.

This mechanism is more general than a hard-coded SPRUCE boardwalk fraction and
can support controlled experiments with other structures, including solar
panels. It is only a ground-shading approximation, however. It does not yet
alter canopy radiation, partition intercepted energy among reflection,
structure heating, and electrical export, calculate a structure temperature,
or dynamically partition precipitation. The snow-retention factor is a
site-informed boundary condition, not a prognostic structure mass or energy
balance.

## Coupled understory-moss design and current prototype

### Integrated multi-canopy implementation

Development of the conservative replacement is isolated on the
`dmricciuto/elm/peatland-multicanopy` branch. The first implementation uses
one well-mixed canopy-air node per soil column inside an eligible bog
topounit. Eligibility requires
exactly two active, positive-area, peat-bearing bog topounits in a gridcell;
their elevations identify the lower hollow and upper hummock. Fen, upland,
isolated-bog, and ambiguous multi-bog configurations remain on the legacy
pathway. The hummock and hollow, and distinct soil columns within them, have
separate air nodes: the pair is used to select the intended microtopographic
configuration, not to mix their air.
Tree, shrub, and moss leaf areas overlap vertically and therefore contribute
additive conductances per unit topounit ground area; they are not renormalized
into mutually exclusive surface fractions.

The intended solve orders direct and diffuse radiation through tree, shrub,
and moss layers, but closes sensible heat and water vapor simultaneously.
For fixed layer temperatures and conductances, the common canopy-air
temperature and humidity are the conductance-weighted solutions of their
heat and moisture balance equations. The nonlinear outer iteration then
re-evaluates photosynthesis, stomatal and moss conductance, latent heat, and
longwave exchange before taking a damped Newton step in each vascular-layer
temperature. Moss initially shares the layer-1 soil temperature; adding a
separate moss skin temperature is deferred until the common-air solve closes
with the existing soil-temperature derivative contract.

`PeatlandCanopyFluxesMod` contains the numerical kernel for the shared
air-node solve, bounded temperature update, convergence test, and paired-bog
topology gate. `use_paired_bog_multicanopy` now groups the full active patch
set before the existing convergence filter shrinks and updates a common air
temperature and humidity for the physical vegetation patches sharing each
eligible soil column. Patches sharing that column remain in the nonlinear
iteration until the group converges. Leaf sensible and latent heat, ground
fluxes, and the ground-temperature derivatives consumed by `SoilFluxesMod`
and `SoilTemperatureMod` are evaluated against that common node rather than
duplicating a separate node for every host patch. The option is false by
default.

This remains an experimental first coupled stage. Direct and diffuse
radiation are not yet solved as a conservative sequential tree-shrub-moss
system, and moss still uses the existing lower-surface temperature contract.
The option currently aborts under OpenACC rather than reading device-resident
patch arrays from an unsupported host-side grouping loop.
The next implementation step is therefore an enabled short-run water and
energy balance test followed by the layered radiation connection. The option
must not be used for science simulations until those checks pass.

The legacy pathway remains authoritative until that complete conservation
contract is implemented and tested. The new branch must retain BFB behavior
when the future runtime option is disabled and must pass a gate-on restart
test before the moss water store is migrated from host patches to a single
column owner.

For the SPRUCE bog, replace the horizontally exclusive 36% evergreen-tree,
14% deciduous-tree, 25% shrub, and 25% moss-only patch mix with a vascular
overstory mosaic of 48%, 18.6666667%, and 33.3333333%, respectively. Every
vascular patch has a moss understory covering its entire ground surface. The
three overstory weights still sum to one; the moss layer is vertically paired
with each patch and contributes no additional land-area weight. Fen columns
retain their existing 100% moss patch with no vascular overstory.

Scale the prescribed overstory LAI and initial per-patch biomass of each
vascular type by 0.75 when converting a mature mosaic state, so its initial
column-area leaf area and biomass remain unchanged. The existing bog moss
patch has LAI 5 on 25% of the column. Give each bog understory moss subpatch
LAI 1.25, conserving the initial column-area moss leaf area while distributing
it across the entire bog surface. Fen moss LAI stays at its prior value. Map
the old bog moss water state to each host patch at 0.25 of the old per-patch
density; this preserves column-area water while the host water stores evolve
under different microclimates. Map old moss C/N/P stocks to one PFT-18
biological patch per eligible soil column, accounting for the old patch area.

PFT 18 remains the moss **trait identity** used to look up photosynthesis,
water, respiration, and allocation parameters. In bog columns it is not an
additional weighted surface PFT. Keep the host-specific moss water and flux
records on vascular patches, but own prognostic moss C/N/P biomass on one
biological patch associated with each soil column. The prescribed moss LAI
stream must be read into host flux records even though no separate moss-only
bog PFT remains. Moss cover is
specified per eligible soil column, independently of LAI, and equals one for
this prototype. Existing PFT-18 fields on fen moss-only columns map to the
same moss diagnostics.

On the PFT history tape, emit paired `VASC_FPSN` and `MOSS_FPSN` (and paired
NPP, respiration, water, and energy diagnostics) on each host patch row. The
standard `FPSN` on that row is the **patch total**
`VASC_FPSN + MOSS_FPSN`, preserving ordinary patch-to-column aggregation.
These values are per unit host-patch area. `host_itype` distinguishes moss
beneath tree and shrub patches; `moss_itype=18` identifies its parameter set.
The column/topounit moss total is the sum of `MOSS_FPSN` and companion moss
fields multiplied by host patch weights. OLMT must use `VASC_FPSN` for shrub
and tree productivity plots, and can present the weighted moss sum as a
derived PFT-18 row, retaining the individual host-patch rows for diagnosis.
Do not label the standard patch-total `FPSN` as shrub-only productivity or
add `MOSS_FPSN` to it a second time. On fen moss-only patches,
`VASC_FPSN=0` and `MOSS_FPSN=FPSN`. Apply the same identity to water and
energy fluxes. Moss C/N/P stocks belong to the column's biological moss
patch and must not be replicated on host patch rows or added again during
physical patch-to-column aggregation.

The coupled flux sequence passes overstory-transmitted radiation, throughfall,
and below-canopy air conditions to each moss subpatch. Moss evaporation draws
from its water store; peat-to-moss capillary exchange supplies that store.
Direct soil evaporation is limited to the uncovered fraction, while exposed
pond water and snow retain explicit pathways. The moss lower-surface energy
balance passes heat to the peat and fluxes to the atmosphere. Each timestep
must close patch/column water and energy budgets before any SP or CNP
calibration. The new option defaults off, preserving the existing mosaic and
its BFB behavior.

### Prognostic C/N/P on one biological moss patch per soil column

The ordinary C/N/P phenology and allocation kernels operate on vegetation
patches. Reuse their PFT-18 plant pools by assigning **one moss biological
patch to each eligible soil column**, rather than making a second C/N/P state
inside every vascular host patch or adding moss pools to the soil-column
state. A topounit may contain several landunits and soil columns; each moss
patch has exactly one parent column and exchanges nutrients and litter with
that column. Fen columns that already have an ordinary PFT-18 moss patch must
not receive a second moss biological patch.

The biological moss patch has two distinct area roles. Its physical surface
weight is zero because the vascular host weights already sum to one and the
moss surface is solved beneath those hosts. Its **biogeochemical weight** is
one per unit soil-column area for the current full-cover prototype. Ordinary
vascular patches retain their usual weights for both roles. An internal
`is_moss_bgc_overlay` flag identifies the moss patch; a separate
`bgc_wtcol` supplies the biological weight. If moss cover becomes partial,
its patch pools and fluxes must use a documented per-cover or per-column-area
convention and a matching biological weight. Do not change the meaning of
`veg_pp%wtcol` or let overlapping biological weights enter the existing
physical sum-to-one checks.

A zero-physical-weight patch is currently inactive in `subgridWeightsMod`,
and existing soil-patch filters follow that active flag. Therefore the moss
patch needs a **biological active mask/filter** while staying out of ordinary
radiation, energy, canopy-water, and physical P2C loops. Patch-level
phenology, respiration, allocation, nutrient demand, and C13/C14 routines
must include it through this biological filter. Their direct uses of
`veg_pp%wtcol` for nutrient withdrawal, litter transfer, and C/N/P totals
must use `bgc_wtcol` for biological area accounting. Biological patch-to-
column sums are additive: vascular weights sum to one and the overlapping
moss weight adds another one. They must not pass through a generic P2C path
that assumes biological weights sum to one.

The biological weights are **additive area factors**, not a partition of
land area. With full understory moss cover, the vascular weights sum to one
and the moss weight is another one, so their total is two. This is valid for
plant stocks, productivity, nutrient demand, and litter input per unit column
area. Keep `wtcol` and its sum-to-one invariant for radiation, water, energy,
fire exposure, and gas transport. Do not replace every occurrence of
`wtcol` in a biogeochemistry source file: some terms represent physical
surface area or transport geometry. Audit each use by the flux it weights.

Host-specific moss photosynthesis and water fluxes are first aggregated with
**physical host weights** into the parent column. The resulting
`MOSS_UNDERSTORY_FPSN_COL` is supplied as the single moss biological patch's
GPP input; host vascular GPP remains on its own patches. PFT-18 phenology and
allocation then update moss C/N/P/isotope pools at patch level. Moss and
vascular nutrient demands compete against that column's shared N and P
inventory before withdrawals. Moss litterfall and mortality transfer once
to the parent column using `bgc_wtcol`; no host patch repeats that transfer.
Moss leaf C and SLA provide the common LAI for its hosts in the next canopy
solve, while host-specific moss water stores can differ with microclimate.
Carbon, N, P, water, and isotope balances must close at column level.

For a mature-restart conversion, multiply old moss C/N/P/isotope stocks by
the old moss patch fraction (0.25) if the new biological patch uses a weight
of one. Host moss-water stores receive the same per-area density so their
physical host-weighted sum preserves initial column water. Scale vascular
per-patch stocks by 0.75 when their weights are renormalized from the old
0.75 total. Restart and history distinguish the biological moss patch from
physical host patches and never count it a second time in physical area
aggregation. Shrub and tree productivity use their vascular patch values;
moss productivity uses the biological patch or the independently summed host
fluxes, not both.

### Dynamic land-cover changes

Changing vascular PFT fractions within one soil column leaves the moss
biological patch's C/N/P mass per column area unchanged, but host-specific
moss water stores need conservative remapping. Changing the soil column's
area or landunit type requires an explicit fate for its moss C/N/P/isotopes
and for the peat. Existing dynamic subgrid code treats patch and column area
changes separately; the moss biological patch must participate in the
appropriate mass-conserving path. The first coupled C/N/P implementation may
require static land cover for moss-bearing columns and reject unsupported
transitions before regional transient use.

### Moss presence and biological activation

SPRUCE's S1 bog has nearly complete Sphagnum cover. For the first test with
`use_moss_understory`, set `bgc_active` on the PFT-18 patch of every active
peat soil column (`peat_depth > 0`), including patches with zero physical
weight. Such an overlay receives `bgc_wtcol=1`; a PFT-18 patch with positive
physical cover retains that cover as its biological weight and is not
duplicated. Ordinary `veg_pp%active` and `veg_pp%wtcol` remain physical.
This is a temporary peatland-wide biological-presence assumption, not a
regional vegetation rule. Do not infer a PFT-18 moss layer from peat depth
alone in later regional runs:
peat soils can support sedges, brown mosses, or little living moss. Replace
the temporary rule with an explicit moss-cover input. A fen column with an
ordinary PFT-18 patch uses that patch rather than an overlay. The biological
active flag must not set `veg_pp%active` globally, because that flag is also
used by physical surface filters. The patch slot alone must not create moss
biomass or flux when future moss cover is zero.

### SP-first implementation boundary

The first implementation uses prescribed LAI and prognostic moss water, with
no separate moss C/N/P states or old-restart conversion. Its immediate test
is a cold-start SPRUCE SP run with vascular patch fractions renormalized to
48%, 18.6666667%, and 33.3333333%; per-patch vascular LAI is 0.75 of the
prior stream, and understory moss LAI is 1.25 on each bog host patch. Fen
moss remains at its existing prescribed LAI and 100% cover. The moss trait
lookup remains PFT 18 without adding its area to patch weights.

The live moss is a continuous **lower surface**, not another sparse leaf
canopy above exposed soil. Host-canopy radiation is solved first; transmitted
shortwave and longwave reach the moss surface, which partitions them among
moss latent/sensible heat, heat passed to peat, and reflection. The unponded
ground-vapor boundary is the moss water store, supplied from upper peat by
the existing capillary-exchange operator. For moss cover one, direct
unponded-soil evaporation is zero. Snow and water overtopping the living
moss retain explicit surface pathways. Merely changing `site_pft_fractions`
or LAI does **not** provide this behavior: existing `QSOIL` would continue
to evaporate directly from the peat.

Precipitation passes through two surfaces in vertical order, with the
atmospheric input applied only once. Existing `CanopyHydrology` first
intercepts rain and snow on the vascular host. Its
`qflx_prec_grnd_rain = qflx_through_rain + rain-part(qflx_candrip)` is the
**input** to the moss layer, not yet the soil input. Preserve that host output
as a diagnostic, then partition it into moss interception and residual rain
to the peat/pond/snow surface. On a snow-free patch, retained liquid enters
the separate moss water store up to its biomass-based holding capacity;
excess passes through without being counted as intercepted water. The moss
must never read `forc_rain` directly or intercept water that the host
already retained. If snow covers the moss, route post-host rain and snow
through the existing snowpack paths and suppress moss interception until
the living surface is exposed. Host `qflx_dirct_rain` and `qflx_leafdrip`
remain host-canopy diagnostics, not additional water inputs.

For a snow-free patch, each timestep must satisfy
`host_rain_to_moss = moss_interception + rain_to_ground` and
`atmospheric_rain = change_in_host_canopy_water/dt + host_canopy_evaporation
+ host_rain_to_moss` (with dew and any prior stored-water release included
in the full budget). Moss storage then changes by interception plus
peat-to-moss capillary supply minus moss evaporation and overflow. Update
the existing column water-balance bookkeeping to include this new store and
interception exactly once; do not hide moss evaporation in `QSOIL` or
count host throughfall as a second atmospheric input. The same lower-surface
energy solve must supply the latent heat for moss evaporation.

The SP acceptance run must write per-host transmitted radiation, moss
interception, moss-store evaporation, soil-to-moss transfer, direct soil
evaporation, pond/snow evaporation, moss storage, and energy residual.
`QSOIL` on unponded 100%-moss patches should be zero by construction while
total ET and the water/energy budgets remain conservative. Moss GPP is
calculated for each host using PFT-18 traits and its own light/water state;
the host's vascular GPP and the moss GPP remain separately visible.

### Initial flux prototype and remaining coupling

The default-off `use_moss_understory` prototype now reads prescribed
understory LAI, intercepts post-host throughfall, carries a separate moss
water store on vascular host patches, limits the lower-surface vapor
conductance by moss water content, and routes evaporation, dew, snow, and
soil-water exchange through that store. A one-year SPRUCE SP smoke test
completed with the standard water and energy balance checks active. The
host's existing ground temperature, radiation absorption, and humidity
boundary are still used. The experiment isolates water-source routing and
vapor-conductance feedback; it does not yet represent a separate moss
surface energy solve. An attempted direct
moss-saturation humidity boundary failed the strict soil-energy check and
was removed pending a coupled temperature/flux treatment.

The current prototype treats any positive understory LAI as full moss
cover on the host patch. A later implementation needs a distinct moss
cover fraction, ideally prescribed independently from LAI in SP mode.
Moss LAI sets tissue and water capacity; cover partitions exposed ground
into moss and bare-soil evaporation, dew, heat, and throughfall. A thin
continuous moss carpet can have low LAI while retaining full cover.
The SP prototype now diagnoses separate understory-moss gross photosynthesis
**after the host canopy iteration converges**. `MOSS_UNDERSTORY_FPSN` uses
PFT-18 C3 traits, host-transmitted visible PAR (`MOSS_UNDERSTORY_PAR`), the
understory moss water state, and the temperature of the first soil layer
(`t_soisno(c,1)`), rather than the host vegetation temperature. A provisional
single-layer optical extinction coefficient of 2.0 partitions that PAR over
moss LAI; this approximation needs calibration or replacement by a coupled
understory radiation solve. The host's standard `FPSN`, carbon, water, and
energy budgets are unchanged in SP mode. The new diagnostic is gross uptake,
not NPP, and is not added to the SP carbon budget.
`MOSS_UNDERSTORY_FPSN_COL` now sums this diagnostic over each soil column's
host patches with their `wtcol` weights. This filtered P2C result is the
flux interface for the PFT-18 biological patch belonging to that column.
P2C itself does not own or advance persistent pools. With
`use_moss_understory` in CN, the PFT-18 patch receives this gross carbon input
through the standard CN allocation, phenology, and mortality pathways.

The biological `bgcsoilp` filter now includes the zero-physical-area moss
patch in CN allocation, phenology, litter transfer, and vegetation summaries.
Additive C/N/P stocks and fluxes use `bgc_wtcol`; surface radiation, water,
energy, and transport still use physical `wtcol`. An isolated two-day SPRUCE
CNP cold-start test and a 40-year accelerated spinup completed with column
balance checks active. The first 40-year run exposed a missing root profile
on the zero-physical-area moss patches: their nitrogen and phosphorus pools
became negative. Root initialization and its profile check now use biological
activity for those patches. The corrected 40-year run has normalized root
profiles, finite positive C/N/P pools, and valid moss LAI in both bog columns.
PFT history writing uses biological activity with this option and records
both physical and biological patch activity and weights. Standard column
`TLAI` retains its physical-area meaning; the bog understory moss LAI is
available on the PFT history tape. A two-day branch from the year-41 restart
preserved and advanced moss LAI and C/N/P pools without a balance error.

The 40-year run does not demonstrate stable bog moss productivity. Its first
25 years were carbon-only (`nyears_ad_carbon_only = 25`), so the early moss
decline preceded nutrient limitation. Bog moss LAI rose to about 1 around
year 15, fell below 0.06 around year 24, and
partly recovered to 0.26 and 0.10 in the two bog columns by year 40. In a
year-41 diagnostic continuation, the vascular canopy transmitted only about
2–6% of summer incident visible light to bog moss. Moss water content was
near the modeled capacity and its nitrogen and phosphorus pools were
positive. This points to dense vascular-canopy shading as the principal
current limitation. A matched 40-year run with the same executable and inputs
but `nyears_ad_carbon_only = 10` retained much less vascular canopy. In the
two bog columns at year 40, vascular LAI was 0.81 and 1.65 instead of 3.13
and 3.31, while moss LAI was 1.15 and 0.63 instead of 0.26 and 0.10.
Year-40 moss NPP was 108 and 60 instead of 29 and 12 gC m-2 yr-1. This
strong response supports canopy competition as a key cause of moss decline;
the two configurations still need comparison with observed vascular and moss
productivity before selecting a spinup strategy.

A 100-year accelerated plus 10-year final SPRUCE test used the 10-year
carbon-only interval. The final case began as a startup with `finidat` from
the year-101 accelerated restart; ELM logged the conversion of accelerated
SOM, deadwood, nitrogen, and phosphorus pools. An initial version exposed a
separate RD allocation bookkeeping defect: `suplphos='ALL'` allowed P
allocation in the carbon-only interval, but the RD path did not credit its
supplemental P input to `PPOOL`. Moss P pools became negative even though the
column balance checks passed. The experimental fix credits the supplemental
N/P fluxes in RD when `use_moss_understory` is active and exposes them
as history variables. In the corrected year-110 restart, moss P pools were
positive in the fen, hollow, and hummock (1.56, 0.18, and 0.29 gP m-2).

The corrected final decade's hummock/hollow weighted NPP was 90.6 evergreen
tree, 18.1 deciduous tree, 48.1 shrub, and 67.8 moss gC m-2 yr-1 (224.5
total). At year 110, moss LAI was 1.36 in the hollow and 0.41 in the hummock;
the hummock had a denser vascular canopy. The P bookkeeping correction
changed decade-mean total NPP by only about -1.3 gC m-2 yr-1 relative to
the defective run, so it does not resolve the remaining productivity gap.
The year-110 hummock/hollow weighted SOM stock was about 112.2 kgC m-2;
soil plus litter plus DOM was about 146.0 kgC m-2. The upper and middle
profile approaches the prescribed peat density, while the deepest layers
remain below target after this 100-year accelerated phase. These results
are a model behavior check, not a validated SPRUCE spinup.

A five-case leaf-orientation (`xl`) sensitivity restarted the corrected
year-111 state and continued each case for 10 years on separate CPUs. The
baseline retained `xl = 0.01, 0.01, 0.25` for evergreen tree, deciduous tree,
and peatland shrub; other cases set all three to -0.3, 0, 0.3, or 0.6.
Over years 118–120, hummock June–August PAR transmission was 0.145 in the
baseline and 0.180 with `xl = -0.3`, but bog moss NPP was essentially
unchanged (63.1 versus 63.3 gC m-2 yr-1). At `xl = 0.6`, transmission fell
to 0.130 while bog moss NPP rose to 66.0 and vascular NPP fell from 150.2
to 143.9. Hummock vascular LAI varied only from 2.68 to 2.76 across the
sweep. This non-monotonic response shows that leaf orientation changes the
coupled host and moss state, not just light reaching moss. `xl` is therefore
a weak single-parameter remedy for the productivity difference. The active
non-FATES ELM radiation scheme has no separate leaf clumping parameter;
FATES has `fates_rad_leaf_clumping_index`, but these runs do not use FATES.
C13 and FATES remain unsupported with this experimental option.

A matched 2015 SPRUCE SP radiation audit saved incoming visible light and
the direct and diffuse components reaching moss. The component sum closes
against `MOSS_UNDERSTORY_PAR` within 3e-6 W/m2 and exactly reproduces the
previous PAR history. In June–August, host-weighted incoming visible light
was 111 W/m2 and moss-surface light was 7.1 W/m2 (6.4% transmission).
Transmission by evergreen tree, deciduous tree, and shrub patches was
6.4%, 8.1%, and 5.4%, respectively. These are daily means including
nighttime, and the moss calculation does not split sunlit and shaded
parts of its own mat. From 15 September to 15 October, modeled shrub-patch
light was 0.57 mol photons/m2/day, between the 0.24 and 1.27 values
reported for heavy and moderate shrub shade at SPRUCE by
[Norby et al. (2023)](https://doi.org/10.1002/ece3.10542).
Thus the low PAR is not a transmission-code error, though actual
sunflecks and subpatch canopy gaps remain unresolved. At prescribed moss
LAI 1.25, the initial extinction of 0.5 and PFT-18 visible absorptance
of 0.84 captured only 39% of PAR arriving at the moss surface. The
revised diagnostic extinction of 2.0 captures 77%; the remaining 23%
misses the moss layer or is reflected/transmitted by its leaves. In a
matched 2015 SP continuation, this change raised diagnosed gross moss
uptake from 157 to 263 g C/m2/yr in the hollow and from 153 to 248 in
the hummock. Host FPSN, moss-surface PAR, water table, water fluxes, and
moss storage were bit-for-bit identical. This diagnostic absorption does
not yet divert shortwave energy from the original soil/snow surface
energy balance. A coupled C/N/P moss layer must reconcile moss and soil
absorption before using this flux prognostically. Whole-mat measurements suggest much
stronger attenuation in the top 1–2 cm of Sphagnum
([Hajek et al. 2009](https://kebr.prf.jcu.cz/hajek/pdf/HajektAl2009-Light_responses-mire_mosses.pdf)),
but the appropriate capture fraction for photosynthetically active
tissue still needs validation.

For snow-free columns, `SurfaceRadiationMod` puts absorbed ground
shortwave in `sabg_lyr(p,1)`, and `SoilTemperatureMod` delivers it to the
top soil thermal solve. Sharing `t_soisno(c,1)` with moss photosynthesis
does not by itself adjust this energy partition. A coupled one-temperature
moss/soil surface should use the same optical interception in radiation
and photosynthesis. For visible flux `I` below the vascular canopy, let
`f = 1 - exp(-k * moss_lai)`, leaf reflectance `r`, transmittance `tau`,
absorptance `a = 1-r-tau`, and underlying soil albedo `alpha_s`. A
single-pass conservative partition is
`moss_abs = I*f*a`, `soil_incident = I*(1-f+f*tau)`,
`soil_abs = soil_incident*(1-alpha_s)`, and
`reflected = I*f*r + soil_incident*alpha_s`.
The absorbed moss and soil terms can enter the same top soil thermal node
while remaining separate history diagnostics; their sum plus reflection
equals `I`. Ground albedo used by the vascular canopy transfer must also
reflect this moss/soil combination. Snow-covered and ponded fractions need
their existing separate radiation and energy pathways. This coupled
partition is a future step; the present SP photosynthesis sensitivity
leaves ELM's ground absorption and energy balance unchanged.

The separate scalar photosynthesis calculation is intended as the entry
point for a later C/N/P implementation that credits moss GPP to a prognostic
moss C pool, drives allocation, turnover, and LAI, and withdraws nutrients
from the shared soil column exactly once. Carbon accounting must keep host
and moss FPSN and biomass disjoint even though the two share a ground-area
weight. The vapor and CO2 conductance responses should share the same
moss-water calibration before treatment analysis; coupling moss CO2
conductance to water or energy fluxes requires a separate balance-checked
solve.

An ambient-only SPRUCE SP run completed a 2006–2014 hydrologic lead-in and
the 2015–2023 TAMB continuation with hourly coupling and the standard water
and energy balance checks. The lead-in cycles the available 2015–2023
meteorology, so its calendar years are equilibration labels rather than
historical forcing years. The long test exposed a pond/snow corner case:
when snow plus ponded water fully cover a patch, moss water routing must
leave the ground vapor paths unchanged. The 2015–2023 mean gross moss vapor
loss was 47.7 mm/yr for bog understory and 233.7 mm/yr for the existing
fen moss PFT; the corresponding net fluxes after dew were 47.3 and
193.8 mm/yr. These values are exploratory SP fluxes, not calibrated ET.
Fen `QSOIL` remained 35.7 mm/yr net even with a 100%-moss PFT fraction,
reinforcing the need for a distinct moss-cover surface treatment.

### Paired-bog layered shortwave experiment

The default-off `use_paired_bog_multicanopy` experiment replaces the
disjoint-patch shortwave geometry only when a gridcell contains exactly two
active, positive-area, peat-bearing bog topounits. Elevation identifies the
lower hollow and upper hummock. Fen, upland, lone-bog, and ambiguous layouts
retain the legacy radiation and canopy-flux paths.

The experimental optical sequence is incoming direct/diffuse shortwave,
shared tree layer over the hummock/hollow pair, topounit-local vascular
understory, and continuous moss/ground lower surface. Evergreen and deciduous
tree PFTs partition a shared tree-covered fraction with the configured canopy
gap. Shrub and other low vascular leaf area is conserved while its optical
depth is spread over the receiving topounit; this avoids creating foliage
when converting patch-area LAI to a shared understory layer. Each vascular PFT
retains its own photosynthesis, conductance, temperature, phenology, and C/N/P
state. The radiation remaining after both vascular layers drives both moss
FPSN and lower-surface absorbed shortwave.

Existing ELM two-stream coefficients include ground-reflection feedback and
cannot be stacked directly as independent layers. The experiment converts
their patch transmission to leaf-area-weighted optical depth, reconstructs
conservative layer transfer coefficients, and carries direct and diffuse
sources separately. Tree and understory absorption are normalized back onto
their biological host patches. Because those PFT patches are disjoint while
the canopy layers overlap vertically, the mapped flux density on an individual
host patch can exceed the incoming flux density per unit topounit area.
Lower-surface absorption and a common nonnegative reflection are then assigned
consistently to all physical patches. Exact shortwave closure is enforced on
the area-weighted topounit budget; individual patch budgets intentionally
contain the redistribution needed to attach energy and photosynthesis
responses to the PFT that owns them. The exported surface albedo and the
`SABV`, `SABG`, `FSA`, and `FSR` fields are updated consistently.

The first annual US-SPR cold-start smoke used CNP, Microbe methane, C14, and
all water/energy/carbon budget checks. It completed without a balance error;
the maximum multilayer shortwave residual was 2.7e-14 W m-2. Multicanopy
diagnostics were exactly zero on the fen. With the switch disabled, the new
code was bit-for-bit identical to the preceding control. The cold-start test
showed large transient winter differences in first-layer soil temperature,
so it validates accounting and topology but not the physical temperature
response. Evaluation must continue from a mature restart with seasonal
shortwave partition, moss PAR, lower-surface energy, `TSOI1`, and evaporation
reported together.

Moss PAR is evaluated only where ELM's exposed-vegetation filter is active.
When snow fully covers a host patch, the physical snow/ground surface still
receives the conservative lower-boundary shortwave, but exposed-moss PAR and
FPSN remain zero. During snow-free days 121--300 of the smoke test, PAR passed
to moss photosynthesis matched the layered lower-surface PAR to 7.7e-6 W m-2,
the precision of the daily history output. The physical moss calculation also
explicitly excludes the zero-area PFT-18 BGC overlay, whose states are updated
later through the column-to-overlay biological mapping.

This is a one-way shortwave cascade, not yet a complete three-temperature
canopy model. The native vascular solves use a shared canopy-air state within
each paired topounit, while moss and soil share the existing lower-surface
thermal node. Upward shortwave multiple scattering between explicit layers,
separate tree/shrub air nodes, and a prognostic moss skin temperature remain
future refinements if the simpler conservative coupling is inadequate.
