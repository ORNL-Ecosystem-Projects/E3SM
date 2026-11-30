module CanopyFluxesMod

#include "shr_assert.h"

  !------------------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Performs calculation of leaf temperature and surface fluxes.
  ! SoilFluxes then determines soil/snow and ground temperatures and updates the surface
  ! fluxes for the new ground temperature.
  !
  ! !USES:
  use shr_sys_mod           , only : shr_sys_flush
  use shr_kind_mod          , only : r8 => shr_kind_r8
  use shr_log_mod           , only : errMsg => shr_log_errMsg
  use abortutils            , only : endrun
  use elm_varctl            , only : iulog, use_cn, use_lch4, use_c13, use_c14, use_fates, use_humhol
  use elm_varctl            , only : use_prognostic_moss_water, use_moss_understory, &
       use_shared_bog_tree_moss_shading, use_shared_bog_shrub_moss_shading, &
       use_paired_bog_multicanopy, bog_tree_gap_fraction
  use elm_varctl            , only : use_hydrstress, use_finetop_rad
  use elm_varpar            , only : nlevgrnd, nlevsno
  use elm_varcon            , only : namep
  use elm_varcon            , only : mm_epsilon
  use elm_varcon            , only : pa_to_kpa
  use pftvarcon             , only : crop, nfixer, blower_u0, blower_lambda, pftname
  use decompMod             , only : bounds_type
  use PhotosynthesisMod     , only : Photosynthesis, PhotosynthesisTotal, Fractionation, &
       PhotoSynthesisHydraulicStress, MossUnderstoryFPSN
  use PeatlandCanopyFluxesMod, only : solve_shared_canopy_air, &
       find_paired_bog_topounits
  use SoilMoistStressMod    , only : calc_effective_soilporosity, calc_volumetric_h2oliq
  use SoilMoistStressMod    , only : calc_root_moist_stress, set_perchroot_opt
  use SurfaceResistanceMod  , only : do_soilevap_beta
  use VegetationPropertiesType        , only : veg_vp
  use atm2lndType           , only : atm2lnd_type
  use CanopyStateType       , only : canopystate_type, perchroot, perchroot_alt
  use CNStateType           , only : cnstate_type
  use EnergyFluxType        , only : energyflux_type
  use FrictionvelocityType  , only : frictionvel_type
  use SoilStateType         , only : soilstate_type
  use SolarAbsorbedType     , only : solarabs_type
  use SurfaceAlbedoType     , only : surfalb_type
  use CH4Mod                , only : ch4_type
  use PhotosynthesisType    , only : photosyns_type
  use GridcellType          , only : grc_pp
  use TopounitDataType      , only : top_as, top_af
  use ColumnType            , only : col_pp
  use ColumnDataType        , only : col_es, col_ef, col_ws
  use VegetationType        , only : veg_pp
  use VegetationDataType    , only : veg_es, veg_ef, veg_ws, veg_wf, veg_cs, &
       moss_overlay_dry_mass_kg

  !!! using elm_instMod messes with the compilation order
  use elm_instMod           , only : alm_fates, soil_water_retention_curve
  use TemperatureType , only : temperature_vars
  use perfMod_GPU
  use timeinfoMod
  use spmdmod          , only: masterproc
  !
  ! !PUBLIC TYPES:
  implicit none
  save
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: CanopyFluxes

contains

  !------------------------------------------------------------------------------
  subroutine CanopyFluxes(bounds,  num_nolakeurbanp, filter_nolakeurbanp, &
       atm2lnd_vars, canopystate_vars, cnstate_vars, energyflux_vars, &
       frictionvel_vars, soilstate_vars, solarabs_vars, surfalb_vars, &
       ch4_vars, photosyns_vars)
    ! !DESCRIPTION:
    ! 1. Calculates the leaf temperature:
    ! 2. Calculates the leaf fluxes, transpiration, photosynthesis and
    !    updates the dew accumulation due to evaporation.
    !
    ! Method:
    ! Use the Newton-Raphson iteration to solve for the foliage
    ! temperature that balances the surface energy budget:
    !
    ! f(t_veg) = Net radiation - Sensible - Latent = 0
    ! f(t_veg) + d(f)/d(t_veg) * dt_veg = 0     (*)
    !
    ! Note:
    ! (1) In solving for t_veg, t_grnd is given from the previous timestep.
    ! (2) The partial derivatives of aerodynamical resistances, which cannot
    !     be determined analytically, are ignored for d(H)/dT and d(LE)/dT
    ! (3) The weighted stomatal resistance of sunlit and shaded foliage is used
    ! (4) Canopy air temperature and humidity are derived from => Hc + Hg = Ha
    !                                                          => Ec + Eg = Ea
    ! (5) Energy loss is due to: numerical truncation of energy budget equation
    !     (*); and "ecidif" (see the code) which is dropped into the sensible
    !     heat
    ! (6) The convergence criteria: the difference, del = t_veg(n+1)-t_veg(n)
    !     and del2 = t_veg(n)-t_veg(n-1) less than 0.01 K, and the difference
    !     of water flux from the leaf between the iteration step (n+1) and (n)
    !     less than 0.1 W/m2; or the iterative steps over 40.
    !
    ! !USES:
      !$acc routine seq
    use shr_const_mod      , only : SHR_CONST_TKFRZ, SHR_CONST_RGAS
    use shr_flux_mod       , only : shr_flux_update_stress
    use elm_varcon         , only : sb, cpair, hvap, vkc, grav, denice
    use elm_varcon         , only : denh2o, tfrz, csoilc, tlsai_crit, alpha_aero
    use elm_varcon         , only : isecspday, degpsec
    use pftvarcon          , only : irrigated, slatop, vwc_moss_offset
    use SharedParamsMod    , only : moss_water_saturated_suction, &
         moss_water_clapp_hornberger_b, &
         moss_water_content_min, moss_water_content_max, &
         moss_carbon_fraction_dry_mass, moss_water_initial_content, &
         moss_dry_mass_from_lai, moss_water_drainage_threshold, &
         moss_understory_litter_resistance_fraction, moss_emerged_pond_fraction
    use elm_varcon         , only : c14ratio
    use elm_time_manager   , only : get_curr_date
    use shr_const_mod      , only : SHR_CONST_PI

    !NEW
    use elm_varsur         , only : firrig
    use TopounitType       , only : top_pp
    use QSatMod            , only : QSat
    use FrictionVelocityMod, only : FrictionVelocity, MoninObukIni, &
         implicit_stress, atm_gustiness, force_land_gustiness
    use SoilWaterRetentionCurveMod, only : soil_water_retention_curve_type
    use SurfaceResistanceMod, only : getlblcef
    use PhotosynthesisType, only : photosyns_vars_TimeStepInit
    !
    ! !ARGUMENTS:
    type(bounds_type)         , intent(in)    :: bounds
    integer                   , intent(in)    :: num_nolakeurbanp       ! number of column non-lake, non-urban points in pft filter
    integer                   , intent(in)    :: filter_nolakeurbanp(:) ! patch filter for non-lake, non-urban points
    type(atm2lnd_type)        , intent(inout) :: atm2lnd_vars
    type(canopystate_type)    , intent(inout) :: canopystate_vars
    type(cnstate_type)        , intent(inout) :: cnstate_vars
    type(energyflux_type)     , intent(inout) :: energyflux_vars
    type(frictionvel_type)    , intent(inout) :: frictionvel_vars
    type(solarabs_type)       , intent(inout) :: solarabs_vars
    type(surfalb_type)        , intent(inout) :: surfalb_vars
    type(soilstate_type)      , intent(inout) :: soilstate_vars
    type(ch4_type)            , intent(inout) :: ch4_vars
    type(photosyns_type)      , intent(inout) :: photosyns_vars
    real(r8) :: dtime
    integer  ::  time
    !
    ! !LOCAL VARIABLES:
    real(r8), pointer   :: bsun(:)          ! sunlit canopy transpiration wetness factor (0 to 1)
    real(r8), pointer   :: bsha(:)          ! shaded canopy transpiration wetness factor (0 to 1)
    real(r8), parameter :: btran0 = 0.0_r8  ! initial value
    real(r8), parameter :: zii = 1000.0_r8  ! convective boundary layer height [m]
    real(r8), parameter :: beta = 1.0_r8    ! coefficient of convective velocity [-]
    real(r8), parameter :: delmax = 1.0_r8  ! maxchange in  leaf temperature [K]
    real(r8), parameter :: dlemin = 0.1_r8  ! max limit for energy flux convergence [w/m2]
    real(r8), parameter :: dtmin = 0.01_r8  ! max limit for temperature convergence [K]
    real(r8), parameter :: dqmin = 1.e-8_r8 ! max canopy-air humidity change [kg/kg]
    real(r8), parameter :: dtaumin = 0.01_r8! max limit for stress convergence [Pa]
    integer , parameter :: itmax = 41       ! maximum number of iteration [-]
    integer , parameter :: itmin = 3        ! minimum number of iteration [-]
    real(r8), parameter :: irrig_min_lai = 0.0_r8           ! Minimum LAI for irrigation
    real(r8), parameter :: irrig_btran_thresh = 0.999999_r8 ! Irrigate when btran falls below 0.999999 rather than 1 to allow for round-off error
    integer , parameter :: irrig_start_time = isecspday/4   ! (6AM) Time of day to check whether we need irrigation, seconds (0 = midnight).

    ! We start applying the irrigation in the time step FOLLOWING this time,
    ! since we won't begin irrigating until the next call to CanopyHydrology
    ! Desired amount of time to irrigate per day (sec). Actual time may
    ! differ if this is not a multiple of dtime. Irrigation won't work properly
    ! if dtime > secsperday

    integer , parameter :: irrig_length = isecspday/6     ! 4 hours irrigation

    ! Determines target soil moisture level for irrigation. If h2osoi_liq_so
    ! is the soil moisture level at which stomata are fully open and
    ! h2osoi_liq_sat is the soil moisture level at saturation (eff_porosity),
    ! then the target soil moisture level is
    !     (h2osoi_liq_so + irrig_factor*(h2osoi_liq_sat - h2osoi_liq_so)).
    ! A value of 0 means that the target soil moisture level is h2osoi_liq_so.

    ! A value of 1 means that the target soil moisture level is h2osoi_liq_sat
    real(r8), parameter :: irrig_factor = 0.7_r8

    !added by K.Sakaguchi for litter resistance
    real(r8), parameter :: lai_dl = 0.5_r8           ! placeholder for (dry) plant litter area index (m2/m2)
    real(r8), parameter :: z_dl = 0.05_r8            ! placeholder for (dry) litter layer thickness (m)

    !added by K.Sakaguchi for stability formulation
    real(r8), parameter :: ria  = 0.5_r8             ! free parameter for stable formulation (currently = 0.5, "gamma" in Sakaguchi&Zeng,2008)

    real(r8) :: zldis(bounds%begp:bounds%endp)       ! reference height "minus" zero displacement height [m]
    real(r8) :: wc                                   ! convective velocity [m/s]
    real(r8) :: ugust_total(bounds%begp:bounds%endp) ! gustiness including convective velocity [m/s]
    real(r8) :: ublow(bounds%begp:bounds%endp)       ! treatment blower contribution [m/s]
    real(r8) :: dth(bounds%begp:bounds%endp)         ! diff of virtual temp. between ref. height and surface
    real(r8) :: dthv(bounds%begp:bounds%endp)        ! diff of vir. poten. temp. between ref. height and surface
    real(r8) :: dqh(bounds%begp:bounds%endp)         ! diff of humidity between ref. height and surface
    real(r8) :: ur(bounds%begp:bounds%endp)          ! wind speed at reference height [m/s]
    real(r8) :: temp1(bounds%begp:bounds%endp)       ! relation for potential temperature profile
    real(r8) :: temp12m(bounds%begp:bounds%endp)     ! relation for potential temperature profile applied at 2-m
    real(r8) :: temp2(bounds%begp:bounds%endp)       ! relation for specific humidity profile
    real(r8) :: temp22m(bounds%begp:bounds%endp)     ! relation for specific humidity profile applied at 2-m
    real(r8) :: tstar                                ! temperature scaling parameter
    real(r8) :: qstar                                ! moisture scaling parameter
    real(r8) :: thvstar                              ! virtual potential temperature scaling parameter
    real(r8) :: taf(bounds%begp:bounds%endp)         ! air temperature within canopy space [K]
    real(r8) :: qaf(bounds%begp:bounds%endp)         ! humidity of canopy air [kg/kg]
    real(r8) :: rpp                                  ! fraction of potential evaporation from leaf [-]
    real(r8) :: rppdry                               ! fraction of potential evaporation through transp [-]
    real(r8) :: cf                                   ! heat transfer coefficient from leaves [-]
    real(r8) :: cf_bare                              ! heat transfer coefficient from bare ground [-]
    real(r8) :: rb(bounds%begp:bounds%endp)          ! leaf boundary layer resistance [s/m]
    real(r8) :: rah(bounds%begp:bounds%endp,2)       ! thermal resistance [s/m]
    real(r8) :: raw(bounds%begp:bounds%endp,2)       ! moisture resistance [s/m]
    real(r8) :: wta                                  ! heat conductance for air [m/s]
    real(r8) :: wtg(bounds%begp:bounds%endp)         ! heat conductance for ground [m/s]
    real(r8) :: wtl                                  ! heat conductance for leaf [m/s]
    real(r8) :: wta0(bounds%begp:bounds%endp)        ! normalized heat conductance for air [-]
    real(r8) :: wtl0(bounds%begp:bounds%endp)        ! normalized heat conductance for leaf [-]
    real(r8) :: wtg0                                 ! normalized heat conductance for ground [-]
    real(r8) :: wtal(bounds%begp:bounds%endp)        ! normalized heat conductance for air and leaf [-]
    real(r8) :: wtga                                 ! normalized heat cond. for air and ground  [-]
    real(r8) :: wtaq                                 ! latent heat conductance for air [m/s]
    real(r8) :: wtlq                                 ! latent heat conductance for leaf [m/s]
    real(r8) :: wtgq(bounds%begp:bounds%endp)        ! latent heat conductance for ground [m/s]
    real(r8) :: wtaq0(bounds%begp:bounds%endp)       ! normalized latent heat conductance for air [-]
    real(r8) :: wtlq0(bounds%begp:bounds%endp)       ! normalized latent heat conductance for leaf [-]
    real(r8) :: wtgq0                                ! normalized heat conductance for ground [-]
    real(r8) :: wtalq(bounds%begp:bounds%endp)       ! normalized latent heat cond. for air and leaf [-]
    real(r8) :: wtgaq                                ! normalized latent heat cond. for air and ground [-]
    real(r8) :: el(bounds%begp:bounds%endp)          ! vapor pressure on leaf surface [pa]
    real(r8) :: deldT                                ! derivative of "el" on "t_veg" [pa/K]
    real(r8) :: qsatl(bounds%begp:bounds%endp)       ! leaf specific humidity [kg/kg]
    real(r8) :: qsatldT(bounds%begp:bounds%endp)     ! derivative of "qsatl" on "t_veg"
    real(r8) :: e_ref2m                              ! 2 m height surface saturated vapor pressure [Pa]
    real(r8) :: de2mdT                               ! derivative of 2 m height surface saturated vapor pressure on t_ref2m
    real(r8) :: qsat_ref2m                           ! 2 m height surface saturated specific humidity [kg/kg]
    real(r8) :: dqsat2mdT                            ! derivative of 2 m height surface saturated specific humidity on t_ref2m
    real(r8) :: air(bounds%begp:bounds%endp)         ! atmos. radiation temporay set
    real(r8) :: bir(bounds%begp:bounds%endp)         ! atmos. radiation temporay set
    real(r8) :: cir(bounds%begp:bounds%endp)         ! atmos. radiation temporay set
    real(r8) :: dc1,dc2                              ! derivative of energy flux [W/m2/K]
    real(r8) :: delt                                 ! temporary
    real(r8) :: delq(bounds%begp:bounds%endp)        ! temporary
    real(r8) :: qg_lower(bounds%begp:bounds%endp)    ! lower-surface humidity seen by host canopy
    real(r8) :: qg_lower_soil(bounds%begp:bounds%endp) ! exposed moss/soil component humidity
    real(r8) :: moss_vapor_factor(bounds%begp:bounds%endp)
    real(r8) :: moss_exposed(bounds%begp:bounds%endp)
    real(r8) :: moss_mass
    real(r8) :: moss_leaf_n_g, moss_leaf_n_per_lai
    real(r8) :: moss_par, moss_par_local, moss_par_direct, moss_par_diffuse
    real(r8) :: moss_par_gap, moss_par_shade, moss_gap_direct, moss_gap_diffuse
    real(r8) :: moss_shade_direct, moss_shade_diffuse
    real(r8) :: moss_fpsn_gap, moss_fpsn_shade
    real(r8) :: moss_soil_water_total, moss_liquid_fraction
    real(r8) :: bog_area(bounds%begg:bounds%endg)
    real(r8) :: tree_beam_tau(bounds%begg:bounds%endg)
    real(r8) :: tree_direct_tau(bounds%begg:bounds%endg)
    real(r8) :: tree_diffuse_tau(bounds%begg:bounds%endg)
    real(r8) :: shrub_beam_tau(bounds%begt:bounds%endt)
    real(r8) :: shrub_direct_tau(bounds%begt:bounds%endt)
    real(r8) :: shrub_diffuse_tau(bounds%begt:bounds%endt)
    real(r8) :: shrub_beam_tau_bog(bounds%begg:bounds%endg)
    real(r8) :: shrub_direct_tau_bog(bounds%begg:bounds%endg)
    real(r8) :: shrub_diffuse_tau_bog(bounds%begg:bounds%endg)
    real(r8) :: tree_beam_trans(bounds%begg:bounds%endg)
    real(r8) :: tree_direct_trans(bounds%begg:bounds%endg)
    real(r8) :: tree_diffuse_trans(bounds%begg:bounds%endg)
    real(r8) :: shrub_beam_trans(bounds%begt:bounds%endt)
    real(r8) :: shrub_direct_trans(bounds%begt:bounds%endt)
    real(r8) :: shrub_diffuse_trans(bounds%begt:bounds%endt)
    real(r8) :: tree_scattered, shrub_scattered
    logical  :: paired_bog_topounit(bounds%begt:bounds%endt)
    logical  :: paired_bog_column(bounds%begc:bounds%endc)
    logical  :: paired_bog_needs_iteration(bounds%begc:bounds%endc)
    logical  :: paired_bog_pair_needs_iteration(bounds%begg:bounds%endg)
    logical  :: multicanopy_tree_patch(bounds%begp:bounds%endp)
    logical  :: bog_pair_found
    integer  :: hollow_position
    integer  :: hummock_position
    integer  :: topounit_count
    integer  :: topounit_first
    integer  :: paired_patch_count
    integer  :: paired_first_patch
    real(r8) :: paired_bog_area(bounds%begg:bounds%endg)
    real(r8) :: paired_patch_weight(bounds%begp:bounds%endp)
    real(r8) :: paired_heat_conductance(bounds%begp:bounds%endp)
    real(r8) :: paired_vapor_conductance(bounds%begp:bounds%endp)
    real(r8) :: paired_leaf_temperature(bounds%begp:bounds%endp)
    real(r8) :: paired_leaf_humidity(bounds%begp:bounds%endp)
    real(r8) :: paired_air_heat_conductance
    real(r8) :: paired_air_vapor_conductance
    real(r8) :: paired_air_temperature
    real(r8) :: paired_air_humidity
    real(r8) :: paired_lower_heat_conductance
    real(r8) :: paired_lower_vapor_conductance
    real(r8) :: paired_lower_temperature
    real(r8) :: paired_lower_humidity
    real(r8) :: shared_canopy_temperature
    real(r8) :: shared_canopy_humidity
    real(r8) :: shared_heat_residual
    real(r8) :: shared_vapor_residual
    real(r8) :: paired_heat_total_conductance
    real(r8) :: paired_vapor_total_conductance
    real(r8) :: shared_tree_temperature(bounds%begg:bounds%endg)
    real(r8) :: shared_tree_humidity(bounds%begg:bounds%endg)
    real(r8) :: shared_tree_temperature_change(bounds%begg:bounds%endg)
    real(r8) :: shared_tree_humidity_change(bounds%begg:bounds%endg)
    real(r8) :: local_canopy_temperature(bounds%begc:bounds%endc)
    real(r8) :: local_canopy_humidity(bounds%begc:bounds%endc)
    real(r8) :: local_connection_heat(bounds%begc:bounds%endc)
    real(r8) :: local_connection_vapor(bounds%begc:bounds%endc)
    real(r8) :: shared_heat_ground_factor(bounds%begc:bounds%endc)
    real(r8) :: shared_vapor_ground_factor(bounds%begc:bounds%endc)
    real(r8) :: shared_air_temperature_change(bounds%begc:bounds%endc)
    real(r8) :: shared_air_humidity_change(bounds%begc:bounds%endc)
    real(r8) :: multicanopy_wta(bounds%begp:bounds%endp)
    real(r8) :: multicanopy_wtl(bounds%begp:bounds%endp)
    real(r8) :: multicanopy_wtaq(bounds%begp:bounds%endp)
    real(r8) :: multicanopy_wtlq(bounds%begp:bounds%endp)
    real(r8) :: del(bounds%begp:bounds%endp)         ! absolute change in leaf temp in current iteration [K]
    real(r8) :: del2(bounds%begp:bounds%endp)        ! change in leaf temperature in previous iteration [K]
    real(r8) :: dele(bounds%begp:bounds%endp)        ! change in latent heat flux from leaf [K]
    real(r8) :: dels                                 ! change in leaf temperature in current iteration [K]
    real(r8) :: det(bounds%begp:bounds%endp)         ! maximum leaf temp. change in two consecutive iter [K]
    real(r8) :: efeb(bounds%begp:bounds%endp)        ! latent heat flux from leaf (previous iter) [mm/s]
    real(r8) :: efeold                               ! latent heat flux from leaf (previous iter) [mm/s]
    real(r8) :: efpot                                ! potential latent energy flux [kg/m2/s]
    real(r8) :: efe(bounds%begp:bounds%endp)         ! water flux from leaf [mm/s]
    real(r8) :: efsh                                 ! sensible heat from leaf [mm/s]
    real(r8) :: obuold(bounds%begp:bounds%endp)      ! Obukhov length scale from previous iteration
    real(r8) :: tlbef(bounds%begp:bounds%endp)       ! leaf temperature from previous iteration [K]
    real(r8) :: ecidif                               ! excess energies [W/m2]
    real(r8) :: err(bounds%begp:bounds%endp)         ! balance error
    real(r8) :: erre                                 ! balance error
    real(r8) :: co2(bounds%begp:bounds%endp)         ! atmospheric co2 partial pressure (pa)
    real(r8) :: c13o2(bounds%begp:bounds%endp)       ! atmospheric c13o2 partial pressure (pa)
    real(r8) :: o2(bounds%begp:bounds%endp)          ! atmospheric o2 partial pressure (pa)
    real(r8) :: svpts(bounds%begp:bounds%endp)       ! saturation vapor pressure at t_veg (pa)
    real(r8) :: eah(bounds%begp:bounds%endp)         ! canopy air vapor pressure (pa)
    real(r8) :: s_node                               ! vol_liq/eff_porosity
    real(r8) :: smp_node                             ! matrix potential
    real(r8) :: smp_node_lf                          ! F. Li and S. Levis
    real(r8) :: vol_liq                              ! partial volume of liquid water in layer
    integer  :: itlef                                ! counter for leaf temperature iteration [-]
    integer  :: iter_final                           ! number of iterations used
    integer  :: nmozsgn(bounds%begp:bounds%endp)     ! number of times stability changes sign
    real(r8) :: w                                    ! exp(-LSAI)
    real(r8) :: csoilcn                              ! interpolated csoilc for less than dense canopies
    real(r8) :: fm(bounds%begp:bounds%endp)          ! needed for BGC only to diagnose 10m wind speed
    real(r8) :: wtshi                                ! sensible heat resistance for air, grnd and leaf [-]
    real(r8) :: wtsqi                                ! latent heat resistance for air, grnd and leaf [-]
    integer  :: j                                    ! soil/snow level index
    integer  :: p                                    ! patch index
    integer  :: c                                    ! column index
    integer  :: l                                    ! landunit index
    integer  :: t                                    ! topounit index
    integer  :: tpu_ind                                      ! index of topounit to grid
    integer  :: g                                    ! gridcell index
    integer  :: fp                                   ! lake filter pft index
    integer  :: fn_noveg                             ! number of values in bare ground pft filter
    integer  :: filterp_noveg(bounds%endp-bounds%begp+1) ! bare ground pft filter
    integer  :: fn                                   ! number of values in vegetated pft filter
    integer  :: filterp(bounds%endp-bounds%begp+1)   ! vegetated pft filter
    integer  :: fnorig                               ! number of values in pft filter copy
    integer  :: fporig(bounds%endp-bounds%begp+1)    ! temporary filter
    integer  :: fnold                                ! temporary copy of pft count
    integer  :: f                                    ! filter index
    logical  :: found                                ! error flag for canopy above forcing hgt
    integer  :: error_pft_index                      ! patch index for error
    real(r8) :: egvf                                 ! effective green vegetation fraction
    real(r8) :: lt                                   ! elai+esai
    real(r8) :: ri                                   ! stability parameter for under canopy air (unitless)
    real(r8) :: csoilb                               ! turbulent transfer coefficient over bare soil (unitless)
    real(r8) :: ricsoilc                             ! modified transfer coefficient under dense canopy (unitless)
    real(r8) :: snow_depth_c                         ! critical snow depth to cover plant litter (m)
    real(r8) :: rdl                                  ! dry litter layer resistance for water vapor  (s/m)
    real(r8) :: rdl_lower                            ! effective lower-surface litter resistance (s/m)
    real(r8) :: elai_dl                              ! exposed (dry) plant litter area index
    real(r8) :: fsno_dl                              ! effective snow cover over plant litter
    real(r8) :: dayl_factor(bounds%begp:bounds%endp) ! scalar (0-1) for daylength effect on Vcmax
    ! If no unfrozen layers, put all in the top layer.
    real(r8) :: rootsum(bounds%begp:bounds%endp)
    real(r8) :: delt_snow
    real(r8) :: delt_soil
    real(r8) :: delt_h2osfc
    real(r8) :: lw_grnd
    real(r8) :: delq_snow
    real(r8) :: delq_soil
    real(r8) :: delq_h2osfc
    integer  :: local_time                               ! local time at start of time step (seconds after solar midnight)
    integer  :: seconds_since_irrig_start_time
    integer  :: irrig_nsteps_per_day                     ! number of time steps per day in which we irrigate
    logical  :: check_for_irrig(bounds%begp:bounds%endp) ! where do we need to check soil moisture to see if we need to irrigate?
    logical  :: frozen_soil(bounds%begp:bounds%endp)     ! set to true if we have encountered a frozen soil layer
    real(r8) :: vol_liq_so                               ! partial volume of liquid water in layer for which smp_node = smpso
    real(r8) :: h2osoi_liq_so                            ! liquid water corresponding to vol_liq_so for this layer [kg/m2]
    real(r8) :: h2osoi_liq_sat                           ! liquid water corresponding to eff_porosity for this layer [kg/m2]
    real(r8) :: deficit                                  ! difference between desired soil moisture level for this layer and
                                                         ! current soil moisture level [kg/m2]
    real(r8) :: dt_veg(bounds%begp:bounds%endp)          ! change in t_veg, last iteration (Kelvin)
    integer  :: jtop(bounds%begc:bounds%endc)            ! lbning
    integer  :: filterc_tmp(bounds%endp-bounds%begp+1)   ! temporary variable
    integer  :: ft                                       ! plant functional type index
    real(r8) :: temprootr
    real(r8) :: dt_veg_temp(bounds%begp:bounds%endp)
    integer  :: iv
    real(r8) :: wind_speed0(bounds%begp:bounds%endp) ! Wind speed from atmosphere at start of iteration
    real(r8) :: wind_speed_adj(bounds%begp:bounds%endp) ! Adjusted wind speed for iteration
    real(r8) :: tau(bounds%begp:bounds%endp)      ! Stress used in iteration
    real(r8) :: tau_diff(bounds%begp:bounds%endp) ! Difference from previous iteration tau
    real(r8) :: prev_tau(bounds%begp:bounds%endp) ! Previous iteration tau
    real(r8) :: prev_tau_diff(bounds%begp:bounds%endp) ! Previous difference in iteration tau
    real(r8) :: liquid_vol_3, liquid_vol_4, vwc_moss
    real(r8) :: moss_storage_min, moss_saturation
    real(r8) :: moss_biomass_kg, moss_water_ratio
    real(r8) :: moss_water_legacy, moss_evap_before_limit
    integer  :: yr, mon, day, sec
    real(r8) :: slope_rad, deg2rad
    character(len=64) :: event !! timing event

    ! Indices for raw and rah
    integer, parameter :: above_canopy = 1         ! Above canopy
    integer, parameter :: below_canopy = 2         ! Below canopy

    ! Lower bound for VPD (based on CLM)
    real(r8), parameter :: vpd_min = 50._r8
    !------------------------------------------------------------------------------

    associate(                                                               &
         snl                  => col_pp%snl                                   , & ! Input:  [integer  (:)   ]  number of snow layers
         dayl                 => grc_pp%dayl                                  , & ! Input:  [real(r8) (:)   ]  daylength (s)
         max_dayl             => grc_pp%max_dayl                              , & ! Input:  [real(r8) (:)   ]  maximum daylength for this grid cell (s)
         slope_deg            => grc_pp%slope_deg                             , &

         forc_lwrad           => top_af%lwrad                              , & ! Input:  [real(r8) (:)   ]  downward infrared (longwave) radiation (W/m**2)                       
         forc_q               => top_as%qbot                               , & ! Input:  [real(r8) (:)   ]  atmospheric specific humidity (kg/kg)                                 
         forc_pbot            => top_as%pbot                               , & ! Input:  [real(r8) (:)   ]  atmospheric pressure (Pa)                                             
         forc_th              => top_as%thbot                              , & ! Input:  [real(r8) (:)   ]  atmospheric potential temperature (Kelvin)                            
         forc_rho             => top_as%rhobot                             , & ! Input:  [real(r8) (:)   ]  air density (kg/m**3)                                                     
         forc_t               => top_as%tbot                               , & ! Input:  [real(r8) (:)   ]  atmospheric temperature (Kelvin)                                      
         forc_u               => top_as%ubot                               , & ! Input:  [real(r8) (:)   ]  atmospheric wind speed in east direction (m/s)                        
         forc_v               => top_as%vbot                               , & ! Input:  [real(r8) (:)   ]  atmospheric wind speed in north direction (m/s)                       
         wsresp               => top_as%wsresp                             , & ! Input:  [real(r8) (:)   ]  response of wind to surface stress (m/s/Pa)
         tau_est              => top_as%tau_est                            , & ! Input:  [real(r8) (:)   ]  approximate atmosphere change to zonal wind (m/s)
         ugust                => top_as%ugust                              , & ! Input:  [real(r8) (:)   ]  gustiness from atmosphere (m/s)
         forc_pco2            => top_as%pco2bot                            , & ! Input:  [real(r8) (:)   ]  partial pressure co2 (Pa)                                             
         forc_pc13o2          => top_as%pc13o2bot                          , & ! Input:  [real(r8) (:)   ]  partial pressure c13o2 (Pa)                                           
         forc_po2             => top_as%po2bot                             , & ! Input:  [real(r8) (:)   ]  partial pressure o2 (Pa)                                              

         dleaf                => veg_vp%dleaf                          , & ! Input:  [real(r8) (:)   ]  characteristic leaf dimension (m)
         smpso                => veg_vp%smpso                          , & ! Input:  [real(r8) (:)   ]  soil water potential at full stomatal opening (mm)
         smpsc                => veg_vp%smpsc                          , & ! Input:  [real(r8) (:)   ]  soil water potential at full stomatal closure (mm)

         htvp                 => col_ef%htvp                  , & ! Input:  [real(r8) (:)   ]  latent heat of evaporation (/sublimation) [J/kg] (constant)

         sabv                 => solarabs_vars%sabv_patch                  , & ! Input:  [real(r8) (:)   ]  solar radiation absorbed by vegetation (W/m**2)

         lbl_rsc_h2o          => canopystate_vars%lbl_rsc_h2o_patch        , & ! Output: [real(r8) (:)   ] laminar boundary layer resistance for h2o
         frac_veg_nosno       => canopystate_vars%frac_veg_nosno_patch     , & ! Input:  [integer  (:)   ]  fraction of vegetation not covered by snow (0 OR 1) [-]
         elai                 => canopystate_vars%elai_patch               , & ! Input:  [real(r8) (:)   ]  one-sided leaf area index with burying by snow
         tlai                 => canopystate_vars%tlai_patch               , & ! Input:  [real(r8) (:)   ]  one-sided leaf area index without snow burial
         esai                 => canopystate_vars%esai_patch               , & ! Input:  [real(r8) (:)   ]  one-sided stem area index with burying by snow
         laisun               => canopystate_vars%laisun_patch             , & ! Input:  [real(r8) (:)   ]  sunlit leaf area
         laisha               => canopystate_vars%laisha_patch             , & ! Input:  [real(r8) (:)   ]  shaded leaf area
         displa               => canopystate_vars%displa_patch             , & ! Input:  [real(r8) (:)   ]  displacement height (m)
         htop                 => canopystate_vars%htop_patch               , & ! Input:  [real(r8) (:)   ]  canopy top(m)
         altmax_lastyear_indx => canopystate_vars%altmax_lastyear_indx_col , & ! Input:  [integer  (:)   ]  prior year maximum annual depth of thaw
         altmax_indx          => canopystate_vars%altmax_indx_col          , & ! Input:  [integer  (:)   ]  maximum annual depth of thaw

         dleaf_patch          => canopystate_vars%dleaf_patch                 , & ! Output: [real(r8) (:)   ]  mean leaf diameter for this patch/pft
         watsat               => soilstate_vars%watsat_col                 , & ! Input:  [real(r8) (:,:) ]  volumetric soil water at saturation (porosity)   (constant)
         watdry               => soilstate_vars%watdry_col                 , & ! Input:  [real(r8) (:,:) ]  btran parameter for btran=0                      (constant)
         watopt               => soilstate_vars%watopt_col                 , & ! Input:  [real(r8) (:,:) ]  btran parameter for btran=1                      (constant)
         eff_porosity         => soilstate_vars%eff_porosity_col           , & ! Output: [real(r8) (:,:) ]  effective soil porosity

         sucsat               => soilstate_vars%sucsat_col                 , & ! Input:  [real(r8) (:,:) ]  minimum soil suction (mm)                        (constant)
         bsw                  => soilstate_vars%bsw_col                    , & ! Input:  [real(r8) (:,:) ]  Clapp and Hornberger "b"                         (constant)
         rootfr               => soilstate_vars%rootfr_patch               , & ! Input:  [real(r8) (:,:) ]  fraction of roots in each soil layer
         soilbeta             => soilstate_vars%soilbeta_col               , & ! Input:  [real(r8) (:)   ]  soil wetness relative to field capacity
         rootr                => soilstate_vars%rootr_patch                , & ! Output: [real(r8) (:,:) ]  effective fraction of roots in each soil layer

         forc_hgt_u_patch     => frictionvel_vars%forc_hgt_u_patch         , & ! Input:  [real(r8) (:)   ]  observational height of wind at pft level [m]
         z0mg                 => frictionvel_vars%z0mg_col                 , & ! Input:  [real(r8) (:)   ]  roughness length of ground, momentum [m]
         ram1                 => frictionvel_vars%ram1_patch               , & ! Output: [real(r8) (:)   ]  aerodynamical resistance (s/m)
         z0mv                 => frictionvel_vars%z0mv_patch               , & ! Output: [real(r8) (:)   ]  roughness length over vegetation, momentum [m]
         z0hv                 => frictionvel_vars%z0hv_patch               , & ! Output: [real(r8) (:)   ]  roughness length over vegetation, sensible heat [m]
         z0qv                 => frictionvel_vars%z0qv_patch               , & ! Output: [real(r8) (:)   ]  roughness length over vegetation, latent heat [m]
         rb1                  => frictionvel_vars%rb1_patch                , & ! Output: [real(r8) (:)   ]  boundary layer resistance (s/m)
         num_iter             => frictionvel_vars%num_iter_patch           , & ! Output: number of iterations required

         t_h2osfc             => col_es%t_h2osfc             , & ! Input:  [real(r8) (:)   ]  surface water temperature
         t_soisno             => col_es%t_soisno             , & ! Input:  [real(r8) (:,:) ]  soil temperature (Kelvin)
         t_grnd               => col_es%t_grnd               , & ! Input:  [real(r8) (:)   ]  ground surface temperature [K]
         thv                  => col_es%thv                  , & ! Input:  [real(r8) (:)   ]  virtual potential temperature (kelvin)
         thm                  => veg_es%thm                  , & ! Input:  [real(r8) (:)   ]  intermediate variable (forc_t+0.0098*forc_hgt_t_patch)
         emv                  => veg_es%emv                  , & ! Input:  [real(r8) (:)   ]  vegetation emissivity
         emg                  => col_es%emg                  , & ! Input:  [real(r8) (:)   ]  vegetation emissivity
         t_veg                => veg_es%t_veg                , & ! Output: [real(r8) (:)   ]  vegetation temperature (Kelvin)
         t_ref2m              => veg_es%t_ref2m              , & ! Output: [real(r8) (:)   ]  2 m height surface air temperature (Kelvin)
         t_ref2m_r            => veg_es%t_ref2m_r            , & ! Output: [real(r8) (:)   ]  Rural 2 m height surface air temperature (Kelvin)

         frac_h2osfc          => col_ws%frac_h2osfc           , & ! Input:  [real(r8) (:)   ]  fraction of surface water
         h2osfc               => col_ws%h2osfc                , & ! Input:  [real(r8) (:)   ]  pond depth (mm)
         fwet                 => veg_ws%fwet                , & ! Input:  [real(r8) (:)   ]  fraction of canopy that is wet (0 to 1)
         fdry                 => veg_ws%fdry                , & ! Input:  [real(r8) (:)   ]  fraction of foliage that is green and dry [-]
         frac_sno             => col_ws%frac_sno_eff          , & ! Input:  [real(r8) (:)   ]  fraction of ground covered by snow (0 to 1)
         snow_depth           => col_ws%snow_depth            , & ! Input:  [real(r8) (:)   ]  snow height (m)
         qg_snow              => col_ws%qg_snow               , & ! Input:  [real(r8) (:)   ]  specific humidity at snow surface [kg/kg]
         qg_soil              => col_ws%qg_soil               , & ! Input:  [real(r8) (:)   ]  specific humidity at soil surface [kg/kg]
         qg_h2osfc            => col_ws%qg_h2osfc             , & ! Input:  [real(r8) (:)   ]  specific humidity at h2osfc surface [kg/kg]
         qg                   => col_ws%qg                    , & ! Input:  [real(r8) (:)   ]  specific humidity at ground surface [kg/kg]
         dqgdT                => col_ws%dqgdT                 , & ! Input:  [real(r8) (:)   ]  temperature derivative of "qg"
         h2osoi_ice           => col_ws%h2osoi_ice            , & ! Input:  [real(r8) (:,:) ]  ice lens (kg/m2)
         h2osoi_vol           => col_ws%h2osoi_vol            , & ! Input:  [real(r8) (:,:) ]  volumetric soil water (0<=h2osoi_vol<=watsat) [m3/m3] by F. Li and S. Levis
         h2osoi_liq           => col_ws%h2osoi_liq            , & ! Input:  [real(r8) (:,:) ]  liquid water (kg/m2)
         h2osoi_liqvol        => col_ws%h2osoi_liqvol         , & ! Output: [real(r8) (:,:) ]  volumetric liquid water (v/v)

         h2ocan               => veg_ws%h2ocan              , & ! Output: [real(r8) (:)   ]  canopy water (mm H2O)
         q_ref2m              => veg_ws%q_ref2m             , & ! Output: [real(r8) (:)   ]  2 m height surface specific humidity (kg/kg)
         rh_ref2m_r           => veg_ws%rh_ref2m_r          , & ! Output: [real(r8) (:)   ]  Rural 2 m height surface relative humidity (%)
         rh_ref2m             => veg_ws%rh_ref2m            , & ! Output: [real(r8) (:)   ]  2 m height surface relative humidity (%)
         rhaf                 => veg_ws%rh_af               , & ! Output: [real(r8) (:)   ]  fractional humidity of canopy air [dimensionless]
         h2o_moss_inter       => veg_ws%h2o_moss_inter      , & ! Output: [real(r8) (:)   ]  internal moss water content
         h2o_moss_wc          => veg_ws%h2o_moss_wc         , & ! Output: [real(r8) (:)   ]  total moss water content
         h2o_moss_storage     => veg_ws%h2o_moss_storage    , & ! Output: [real(r8) (:)   ]  prognostic moss water store
         moss_water_potential => veg_ws%moss_water_potential, & ! Output: [real(r8) (:)   ]  moss matric potential

         !pgwgt                => veg_pp%wtgcell              , & ! Input:  [integer  (:)   ]  pft's weight in gridcell
         n_irrig_steps_left   => veg_wf%n_irrig_steps_left   , & ! Output: [integer  (:)   ]  number of time steps for which we still need to irrigate today
         irrig_rate           => veg_wf%irrig_rate           , & ! Output: [real(r8) (:)   ]  current irrigation rate [mm/s]
         qflx_tran_veg        => veg_wf%qflx_tran_veg        , & ! Output: [real(r8) (:)   ]  vegetation transpiration (mm H2O/s) (+ = to atm)
         qflx_evap_veg        => veg_wf%qflx_evap_veg        , & ! Output: [real(r8) (:)   ]  vegetation evaporation (mm H2O/s) (+ = to atm)
         qflx_evap_soi        => veg_wf%qflx_evap_soi        , & ! Output: [real(r8) (:)   ]  soil evaporation (mm H2O/s) (+ = to atm)
         qflx_ev_snow         => veg_wf%qflx_ev_snow         , & ! Output: [real(r8) (:)   ]  evaporation flux from snow (W/m**2) [+ to atm]
         qflx_ev_soil         => veg_wf%qflx_ev_soil         , & ! Output: [real(r8) (:)   ]  evaporation flux from soil (W/m**2) [+ to atm]
         qflx_ev_h2osfc       => veg_wf%qflx_ev_h2osfc       , & ! Output: [real(r8) (:)   ]  evaporation flux from h2osfc (W/m**2) [+ to atm]

         rssun                => photosyns_vars%rssun_patch                , & ! Output: [real(r8) (:)   ]  leaf sunlit stomatal resistance (s/m) (output from Photosynthesis)
         rssha                => photosyns_vars%rssha_patch                , & ! Output: [real(r8) (:)   ]  leaf shaded stomatal resistance (s/m) (output from Photosynthesis)

         grnd_ch4_cond        => ch4_vars%grnd_ch4_cond_patch              , & ! Output: [real(r8) (:)   ]  tracer conductance for boundary layer [m/s]

         btran2               => energyflux_vars%btran2_patch              , & ! Output: [real(r8) (:)   ]  F. Li and S. Levis
         btran                => energyflux_vars%btran_patch               , & ! Output: [real(r8) (:)   ]  transpiration wetness factor (0 to 1)
         rresis               => energyflux_vars%rresis_patch              , & ! Output: [real(r8) (:,:) ]  root resistance by layer (0-1)  (nlevgrnd)
         taux                 => veg_ef%taux                , & ! Output: [real(r8) (:)   ]  wind (shear) stress: e-w (kg/m/s**2)
         tauy                 => veg_ef%tauy                , & ! Output: [real(r8) (:)   ]  wind (shear) stress: n-s (kg/m/s**2)
         canopy_cond          => energyflux_vars%canopy_cond_patch         , & ! Output: [real(r8) (:)   ]  tracer conductance for canopy [m/s]
         cgrnds               => veg_ef%cgrnds              , & ! Output: [real(r8) (:)   ]  deriv. of soil sensible heat flux wrt soil temp [w/m2/k]
         cgrndl               => veg_ef%cgrndl              , & ! Output: [real(r8) (:)   ]  deriv. of soil latent heat flux wrt soil temp [w/m**2/k]
         dlrad                => veg_ef%dlrad               , & ! Output: [real(r8) (:)   ]  downward longwave radiation below the canopy [W/m2]
         ulrad                => veg_ef%ulrad               , & ! Output: [real(r8) (:)   ]  upward longwave radiation above the canopy [W/m2]
         cgrnd                => veg_ef%cgrnd               , & ! Output: [real(r8) (:)   ]  deriv. of soil energy flux wrt to soil temp [w/m2/k]
         eflx_sh_snow         => veg_ef%eflx_sh_snow        , & ! Output: [real(r8) (:)   ]  sensible heat flux from snow (W/m**2) [+ to atm]
         eflx_sh_h2osfc       => veg_ef%eflx_sh_h2osfc      , & ! Output: [real(r8) (:)   ]  sensible heat flux from soil (W/m**2) [+ to atm]
         eflx_sh_soil         => veg_ef%eflx_sh_soil        , & ! Output: [real(r8) (:)   ]  sensible heat flux from soil (W/m**2) [+ to atm]
         eflx_sh_veg          => veg_ef%eflx_sh_veg         , & ! Output: [real(r8) (:)   ]  sensible heat flux from leaves (W/m**2) [+ to atm]
         eflx_sh_grnd         => veg_ef%eflx_sh_grnd        , & ! Output: [real(r8) (:)   ]  sensible heat flux from ground (W/m**2) [+ to atm]
         rah_above            => frictionvel_vars%rah_above_patch , & ! Output: [real(r8) (:)   ]  above-canopy sensible heat flux resistance [s/m]
         rah_below            => frictionvel_vars%rah_above_patch , & ! Output: [real(r8) (:)   ]  below-canopy sensible heat flux resistance [s/m]
         raw_above            => frictionvel_vars%raw_below_patch , & ! Output: [real(r8) (:)   ]  above-canopy water vapour flux resistance [s/m]
         raw_below            => frictionvel_vars%raw_below_patch , & ! Output: [real(r8) (:)   ]  below-canopy water vapour flux resistance [s/m]
         ustar                => frictionvel_vars%ustar_patch     , & ! Output: [real(r8) (:)   ]  friction velocity [m/s]
         um                   => frictionvel_vars%um_patch        , & ! Output: [real(r8) (:)   ]  wind speed including the stablity effect [m/s]
         uaf                  => frictionvel_vars%uaf_patch       , & ! Output: [real(r8) (:)   ]  canopy air wind speed [m/s]
         taf                  => frictionvel_vars%taf_patch       , & ! Output: [real(r8) (:)   ]  canopy air temperature [K]
         qaf                  => frictionvel_vars%qaf_patch       , & ! Output: [real(r8) (:)   ]  canopy air specific humidity [kg/kg]
         obu                  => frictionvel_vars%obu_patch       , & ! Output: [real(r8) (:)   ]  Obukhov length scale [m]
         zeta                 => frictionvel_vars%zeta_patch      , & ! Output: [real(r8) (:)   ]  dimensionless stability parameter 
         vpd                  => frictionvel_vars%vpd_patch       , & ! Output: [real(r8) (:)   ]  vapour pressure deficit [kPa]
         begp                 => bounds%begp                               , &
         endp                 => bounds%endp                                 &
         )
      if (use_hydrstress) then
        bsun                    => energyflux_vars%bsun_patch ! Output:[real(r8) (:)   ]  sunlit canopy transpiration wetness factor (0 to 1)
        bsha                    => energyflux_vars%bsha_patch ! Output:[real(r8) (:)   ]  sunlit canopy transpiration wetness factor (0 to 1)
      end if
      ! Determine step size
      dtime = dtime_mod
      call get_curr_date(yr, mon, day, sec)
      !yr = year_curr; mon = mon_curr; day = day_curr;
      time = secs_curr;

#ifdef _OPENACC
      if (use_paired_bog_multicanopy) then
         call endrun('use_paired_bog_multicanopy is not yet supported with OpenACC')
      end if
#endif

      irrig_nsteps_per_day = ((irrig_length + (dtime - 1))/dtime)  ! round up
      ! First - set the following values over points where frac vegetation covered by snow is zero
      ! (e.g. btran, t_veg, rootr, rresis)
      do fp = 1,num_nolakeurbanp
         p = filter_nolakeurbanp(fp)
         c = veg_pp%column(p)
         t = veg_pp%topounit(p)
         if (frac_veg_nosno(p) == 0) then
            btran(p) = 0._r8
            t_veg(p) = forc_t(t)
            cf_bare  = forc_pbot(t)/(SHR_CONST_RGAS*0.001_r8*thm(p))*1.e06_r8
            rssun(p) = 1._r8/1.e15_r8 * cf_bare
            rssha(p) = 1._r8/1.e15_r8 * cf_bare
            lbl_rsc_h2o(p)=0._r8
            do j = 1, nlevgrnd
               rootr(p,j)  = 0._r8
               rresis(p,j) = 0._r8
            end do
         end if
      end do
      ! -----------------------------------------------------------------
      ! Time step initialization of photosynthesis variables
      ! -----------------------------------------------------------------

      call photosyns_vars_TimeStepInit(photosyns_vars,bounds)

      ! -----------------------------------------------------------------
      ! Filter patches where frac_veg_nosno IS NON-ZERO
      ! -----------------------------------------------------------------
      fn = 0
      do fp = 1,num_nolakeurbanp
         p = filter_nolakeurbanp(fp)
         if (frac_veg_nosno(p) /= 0) then
            fn = fn + 1
            filterp(fn) = p
         end if
      end do

#ifndef _OPENACC
      if (use_fates) then
         call alm_fates%prep_canopyfluxes( bounds )
      end if
#endif

      deg2rad = SHR_CONST_PI/180._r8
      ! Initialize
      do f = 1, fn
         p = filterp(f)
         del(p)    = 0._r8  ! change in leaf temperature from previous iteration
         efeb(p)   = 0._r8  ! latent head flux from leaf for previous iteration
         wtlq0(p)  = 0._r8
         wtalq(p)  = 0._r8
         wtgq(p)   = 0._r8
         wtaq0(p)  = 0._r8
         obuold(p) = 0._r8
         btran(p)  = btran0
         btran2(p)  = btran0
      end do

      ! calculate daylength control for Vcmax
      do f = 1, fn
         p=filterp(f)
         g=veg_pp%gridcell(p)
         ! calculate dayl_factor as the ratio of (current:max dayl)^2
         ! set a minimum of 0.01 (1%) for the dayl_factor
         dayl_factor(p)=min(1._r8,max(0.01_r8,(dayl(g)*dayl(g))/(max_dayl(g)*max_dayl(g))))
      end do

      rb1(begp:endp) = 0._r8
      !assign the temporary filter
      do f = 1, fn
         p = filterp(f)
         filterc_tmp(f)=veg_pp%column(p)
      enddo

      !compute effective soil porosity
      call calc_effective_soilporosity(bounds,                          &
           ubj = nlevgrnd,                                              &
           numf = fn,                                                   &
           filter = filterc_tmp(1:fn),                                  &
           watsat = watsat(bounds%begc:bounds%endc, 1:nlevgrnd),        &
           h2osoi_ice = h2osoi_ice(bounds%begc:bounds%endc,1:nlevgrnd), &
           denice = denice,                                             &
           eff_por=eff_porosity(bounds%begc:bounds%endc, 1:nlevgrnd) )

      !compute volumetric liquid water content
      jtop(bounds%begc:bounds%endc) = 1

      call calc_volumetric_h2oliq(bounds,                                    &
           jtop = jtop(bounds%begc:bounds%endc),                             &
           lbj = 1,                                                          &
           ubj = nlevgrnd,                                                   &
           numf = fn,                                                        &
           filter = filterc_tmp(1:fn),                                       &
           eff_porosity = eff_porosity(bounds%begc:bounds%endc, 1:nlevgrnd), &
           h2osoi_liq = h2osoi_liq(bounds%begc:bounds%endc, 1:nlevgrnd),     &
           denh2o = denh2o,                                                  &
           vol_liq = h2osoi_liqvol(bounds%begc:bounds%endc, 1:nlevgrnd) )

      !set up perchroot options
      call set_perchroot_opt(perchroot, perchroot_alt)
      ! --------------------------------------------------------------------------
      ! if this is a FATES simulation
      ! ask fates to calculate btran functions and distribution of uptake
      ! this will require boundary conditions from CLM, boundary conditions which
      ! may only be available from a smaller subset of patches that meet the
      ! exposed veg.
      ! calc_root_moist_stress already calculated root soil water stress 'rresis'
      ! this is the input boundary condition to calculate the transpiration
      ! wetness factor btran and the root weighting factors for FATES.  These
      ! values require knowledge of the belowground root structure.
      ! --------------------------------------------------------------------------

      if(use_fates)then
#ifndef _OPENACC
         call alm_fates%wrap_btran(bounds, fn, filterc_tmp(1:fn), soilstate_vars, &
               energyflux_vars, soil_water_retention_curve)
#endif
      else
         !calculate root moisture stress
         call calc_root_moist_stress(bounds,     &
              nlevgrnd = nlevgrnd,               &
              fn = fn,                           &
              filterp = filterp,                 &
              canopystate_vars=canopystate_vars, &
              energyflux_vars=energyflux_vars,   &
              soilstate_vars=soilstate_vars      &
              )

      end if !use_fates
      ! Determine if irrigation is needed (over irrigated soil columns)

      ! First, determine in what grid cells we need to bother 'measuring' soil water, to see if we need irrigation
      ! Also set n_irrig_steps_left for these grid cells
      ! n_irrig_steps_left(p) > 0 is ok even if irrig_rate(p) ends up = 0
      ! in this case, we'll irrigate by 0 for the given number of time steps

      do f = 1, fn
         p = filterp(f)
         c = veg_pp%column(p)
         g = veg_pp%gridcell(p)
         if ( .not.veg_pp%is_fates(p)             .and. &
              irrigated(veg_pp%itype(p)) == 1._r8 .and. &
              elai(p) > irrig_min_lai          .and. &
              btran(p) < irrig_btran_thresh ) then

            ! see if it's the right time of day to start irrigating:
            local_time = modulo(time + nint(grc_pp%londeg(g)/degpsec), isecspday)
            seconds_since_irrig_start_time = modulo(local_time - irrig_start_time, isecspday)
            if (seconds_since_irrig_start_time < dtime) then
               ! it's time to start irrigating
               check_for_irrig(p)    = .true.
               n_irrig_steps_left(p) = irrig_nsteps_per_day
               irrig_rate(p)         = 0._r8  ! reset; we'll add to this later
            else
               check_for_irrig(p)    = .false.
            end if
         else  ! non-irrig pft or elai<=irrig_min_lai or btran>irrig_btran_thresh
            check_for_irrig(p)       = .false.
         end if

      end do


      ! Now 'measure' soil water for the grid cells identified above and see if the
      ! soil is dry enough to warrant irrigation
      ! (Note: frozen_soil could probably be a column-level variable, but that would be
      ! slightly less robust to potential future modifications)
      ! This should not be operating on FATES patches (see is_fates filter above, pushes
      ! check_for_irrig = false
      frozen_soil(bounds%begp : bounds%endp) = .false.
      do j = 1,nlevgrnd
         do f = 1, fn
            p = filterp(f)
            c = veg_pp%column(p)
            t = veg_pp%topounit(p)
            tpu_ind = top_pp%topo_grc_ind(t)  !Get topounit index on the grid
            g = veg_pp%gridcell(p)
            if (check_for_irrig(p) .and. .not. frozen_soil(p)) then
               ! if level L was frozen, then we don't look at any levels below L
               if (t_soisno(c,j) <= SHR_CONST_TKFRZ) then
                  frozen_soil(p) = .true.
               else if (rootfr(p,j) > 0._r8) then
                  ! determine soil water deficit in this layer:

                  ! Calculate vol_liq_so - i.e., vol_liq at which smp_node = smpso - by inverting the above equations
                  ! for the root resistance factors
                  vol_liq_so   = eff_porosity(c,j) * (-smpso(veg_pp%itype(p))/sucsat(c,j))**(-1/bsw(c,j))

                  ! Translate vol_liq_so and eff_porosity into h2osoi_liq_so and h2osoi_liq_sat and calculate deficit
                  h2osoi_liq_so  = vol_liq_so * denh2o * col_pp%dz(c,j)
                  h2osoi_liq_sat = eff_porosity(c,j) * denh2o * col_pp%dz(c,j)
                  deficit        = max((h2osoi_liq_so + firrig(g,tpu_ind)*(h2osoi_liq_sat - h2osoi_liq_so)) - h2osoi_liq(c,j), 0._r8)

                  ! Add deficit to irrig_rate, converting units from mm to mm/sec
                  irrig_rate(p)  = irrig_rate(p) + deficit/(dtime*irrig_nsteps_per_day)

               end if  ! else if (rootfr(p,j) > 0)
            end if     ! if (check_for_irrig(p) .and. .not. frozen_soil(p))
         end do        ! do f
      end do           ! do j

      ! Modify aerodynamic parameters for sparse/dense canopy (X. Zeng)
      do f = 1, fn
         p = filterp(f)
         c = veg_pp%column(p)

         lt = min(elai(p)+esai(p), tlsai_crit)
         egvf =(1._r8 - alpha_aero * exp(-lt)) / (1._r8 - alpha_aero * exp(-tlsai_crit))
         displa(p) = egvf * displa(p)
         z0mv(p)   = exp(egvf * log(z0mv(p)) + (1._r8 - egvf) * log(z0mg(c)))
         z0hv(p)   = z0mv(p)
         z0qv(p)   = z0mv(p)
      end do

      found = .false.
      do f = 1, fn
         p = filterp(f)
         c = veg_pp%column(p)
         t = veg_pp%topounit(p)
         g = veg_pp%gridcell(p)

         qg_lower(p) = qg(c)
         qg_lower_soil(p) = qg_soil(c)
         moss_vapor_factor(p) = 1._r8
         moss_exposed(p) = 0._r8
         if (use_moss_understory .and. veg_pp%is_on_soil_col(p) .and. &
              top_pp%peat_depth(t) > 0._r8 .and. &
              nint(veg_vp%nonvascular(veg_pp%itype(p))) /= 1 .and. &
              canopystate_vars%moss_understory_lai_patch(p) > 0._r8) then
            ! frac_sno aliases frac_sno_eff in this routine, matching
            ! the effective snow fraction used by the water budget.
            moss_exposed(p) = max(0._r8,1._r8-frac_sno(c)-frac_h2osfc(c)) + &
                 moss_emerged_pond_fraction(frac_h2osfc(c), h2osfc(c), col_pp%micro_sigma(c))
            if (use_cn) then
               moss_mass = moss_overlay_dry_mass_kg(c)
            else
               moss_mass = moss_dry_mass_from_lai( &
                    canopystate_vars%moss_understory_lai_patch(p),slatop(18), &
                    veg_vp%froot_leaf(18))
            end if
            ! The host is vascular, so the stand-alone moss water-content
            ! branch below does not run. Diagnose its separate moss content
            ! directly from the understory store and prescribed SP dry mass.
            h2o_moss_wc(p) = min(moss_water_content_max, &
                 max(0._r8,h2o_moss_storage(p)) / max(moss_mass,1.e-12_r8))
            ! Keep the ELM ground humidity boundary while the coupled
            ! moss/soil vapor partition is developed. The living-moss
            ! water store still controls the lower-surface conductance.
            qg_lower_soil(p) = qg_soil(c)
            qg_lower(p) = qg(c)
            moss_vapor_factor(p) = max(0._r8,min(1._r8, &
                 veg_ws%h2o_moss_storage(p) / &
                 max(1.e-12_r8,moss_mass*moss_water_drainage_threshold)))
            if (t_soisno(c,1) < tfrz) moss_vapor_factor(p) = 0._r8
         end if

         ! Net absorbed longwave radiation by canopy and ground
         ! =air+bir*t_veg**4+cir*t_grnd(c)**4

         air(p) =   emv(p) * (1._r8+(1._r8-emv(p))*(1._r8-emg(c))) * forc_lwrad(t)
         bir(p) = - (2._r8-emv(p)*(1._r8-emg(c))) * emv(p) * sb
         cir(p) =   emv(p)*emg(c)*sb

         if (use_finetop_rad) then
            slope_rad = slope_deg(g) * deg2rad
            bir(p) = bir(p) / cos(slope_rad)
            cir(p) = cir(p) / cos(slope_rad)
         endif
         ! Saturated vapor pressure, specific humidity, and their derivatives
         ! at the leaf surface

         call QSat (t_veg(p), forc_pbot(t), el(p), deldT, qsatl(p), qsatldT(p))

         ! Determine atmospheric co2 and o2

         co2(p) = forc_pco2(t)
         o2(p)  = forc_po2(t)

         if ( use_c13 ) then
            c13o2(p) = forc_pc13o2(t)
         end if

         ! Initialize flux profile

         nmozsgn(p) = 0

         taf(p) = (t_grnd(c) + thm(p))/2._r8
         qaf(p) = (forc_q(t)+qg_lower(p))/2._r8

         ! Initialize winds for iteration.
         ublow(p) = 0._r8
         if (use_humhol .and. blower_u0 > 0._r8 .and. yr >= 2015) then
            ublow(p) = blower_u0 * exp(-min(htop(p), &
                 max(0._r8, forc_hgt_u_patch(p) - displa(p))) / &
                 max(blower_lambda, 1.e-6_r8))
         end if
         if (implicit_stress) then
            wind_speed0(p) = max(0.01_r8, hypot(forc_u(t), forc_v(t)))
            wind_speed_adj(p) = wind_speed0(p)
            ur(p) = max(1.0_r8, sqrt(wind_speed_adj(p)**2 + ugust(t)**2 + ublow(p)**2))

            prev_tau(p) = tau_est(t)
         else
            ur(p) = max(1.0_r8,sqrt(forc_u(t)*forc_u(t)+forc_v(t)*forc_v(t)+ &
                 ugust(t)*ugust(t)+ublow(p)*ublow(p)))
         end if
         tau_diff(p) = 1.e100_r8
         ugust_total(p) = sqrt(ugust(t)**2 + ublow(p)**2)

         dth(p) = thm(p)-taf(p)
         dqh(p) = forc_q(t)-qaf(p)
         delq(p) = qg_lower(p) - qaf(p)
         dthv(p) = dth(p)*(1._r8+0.61_r8*forc_q(t))+0.61_r8*forc_th(t)*dqh(p)
         zldis(p) = forc_hgt_u_patch(p) - displa(p)


         ! Check to see if the forcing height is below the canopy height
         if (zldis(p) < 0._r8) then
            found = .true.
            error_pft_index = p
         end if

      end do

      if (found) then
         if ( .not. use_fates ) then
#ifndef _OPENACC
            write(iulog,*)'Error: Forcing height is below canopy height for pft index '
            call endrun(decomp_index=error_pft_index, elmlevel=namep, msg=errmsg(__FILE__, __LINE__))
#endif
         end if
      end if

      do f = 1, fn
         p = filterp(f)
         c = veg_pp%column(p)

         ! Initialize Obukhov length scale and wind speed

         call MoninObukIni(ur(p), thv(c), dthv(p), zldis(p), z0mv(p), um(p), obu(p))
         num_iter(p) = 0._r8
         
      end do

      ! Set counter for leaf temperature iteration (itlef)

      itlef = 1
      fnorig = fn
      fporig(1:fn) = filterp(1:fn)

      ! Build the multi-canopy topology from the full active patch set before
      ! the convergence filter starts removing patches. The new pathway is
      ! restricted to an unambiguous pair of peat-bearing bog topounits;
      ! fen, upland, isolated-bog, and multi-bog configurations retain the
      ! legacy patch-local solve.
      paired_bog_topounit = .false.
      paired_bog_column = .false.
      paired_bog_area = 0._r8
      if (use_paired_bog_multicanopy) then
         do g = bounds%begg, bounds%endg
            topounit_first = grc_pp%topi(g)
            topounit_count = grc_pp%topf(g) - topounit_first + 1
            if (topounit_count <= 0) cycle
            call find_paired_bog_topounits(topounit_count, &
                 top_pp%active(topounit_first:grc_pp%topf(g)), &
                 top_pp%is_bog(topounit_first:grc_pp%topf(g)), &
                 top_pp%peat_depth(topounit_first:grc_pp%topf(g)) > 0._r8, &
                 top_pp%wtgcell(topounit_first:grc_pp%topf(g)), &
                 top_pp%elevation(topounit_first:grc_pp%topf(g)), &
                 bog_pair_found, hollow_position, hummock_position)
            if (bog_pair_found) then
               paired_bog_topounit(topounit_first+hollow_position-1) = .true.
               paired_bog_topounit(topounit_first+hummock_position-1) = .true.
               paired_bog_area(g) = &
                    top_pp%wtgcell(topounit_first+hollow_position-1) + &
                    top_pp%wtgcell(topounit_first+hummock_position-1)
            end if
         end do
         do c = bounds%begc, bounds%endc
            t = col_pp%topounit(c)
            paired_bog_column(c) = paired_bog_topounit(t)
         end do
      end if
      multicanopy_tree_patch = .false.
      do f = 1, fnorig
         p = fporig(f)
         c = veg_pp%column(p)
         if (.not. paired_bog_column(c)) cycle
         multicanopy_tree_patch(p) = &
              veg_vp%woody(veg_pp%itype(p)) == 1._r8 .and. &
              index(trim(pftname(veg_pp%itype(p))), '_tree') > 0
      end do
      multicanopy_wta = 0._r8
      multicanopy_wtl = 0._r8
      multicanopy_wtaq = 0._r8
      multicanopy_wtlq = 0._r8
      shared_heat_ground_factor = 1._r8
      shared_vapor_ground_factor = 1._r8
      shared_air_temperature_change = 0._r8
      shared_air_humidity_change = 0._r8
      shared_tree_temperature_change = 0._r8
      shared_tree_humidity_change = 0._r8
      local_connection_heat = 0._r8
      local_connection_vapor = 0._r8
      local_canopy_temperature = 0._r8
      local_canopy_humidity = 0._r8
      shared_tree_temperature = 0._r8
      shared_tree_humidity = 0._r8
      do c = bounds%begc, bounds%endc
         if (.not. paired_bog_column(c)) cycle
         local_canopy_temperature(c) = t_grnd(c)
         p = col_pp%pfti(c)
         if (p >= bounds%begp .and. p <= bounds%endp) then
            local_canopy_humidity(c) = qg_lower(p)
         end if
      end do
      do g = bounds%begg, bounds%endg
         if (paired_bog_area(g) <= 0._r8) cycle
         do f = 1, fnorig
            p = fporig(f)
            if (veg_pp%gridcell(p) /= g .or. &
                 .not. multicanopy_tree_patch(p)) cycle
            shared_tree_temperature(g) = thm(p)
            shared_tree_humidity(g) = forc_q(veg_pp%topounit(p))
            exit
         end do
      end do

      ! Begin stability iteration
      event = 'can_iter'
      call t_start_lnd(event)
      ITERATION : do while (itlef <= itmax .and. fn > 0)

         ! Determine friction velocity, and potential temperature and humidity
         ! profiles of the surface boundary layer
         call FrictionVelocity (begp, endp, fn, filterp, &
              displa(begp:endp), z0mv(begp:endp), z0hv(begp:endp), z0qv(begp:endp), &
              obu(begp:endp), itlef, ur(begp:endp), um(begp:endp), ugust_total(begp:endp), ustar(begp:endp), &
              temp1(begp:endp), temp2(begp:endp), temp12m(begp:endp), temp22m(begp:endp), fm(begp:endp), &
              frictionvel_vars)

         do f = 1, fn
            p = filterp(f)
            c = veg_pp%column(p)
            t = veg_pp%topounit(p)
            g = veg_pp%gridcell(p)

            tlbef(p) = t_veg(p)
            del2(p) = del(p)

            ! Determine aerodynamic resistances
            ram1(p)  = 1._r8/(ustar(p)*ustar(p)/um(p))
            rah(p,above_canopy) = 1._r8/(temp1(p)*ustar(p))
            raw(p,above_canopy) = 1._r8/(temp2(p)*ustar(p))

            ! Forbid removing more than 99% of wind speed in a time step.
            ! This is mainly to avoid convergence issues since this is such a
            ! basic form of iteration in this loop...
            if (implicit_stress) then
               tau(p) = forc_rho(t)*wind_speed_adj(p)/ram1(p)
               call shr_flux_update_stress(wind_speed0(p), wsresp(t), tau_est(t), &
                    tau(p), prev_tau(p), tau_diff(p), prev_tau_diff(p), &
                    wind_speed_adj(p))
               ur(p) = max(1.0_r8, sqrt(wind_speed_adj(p)**2 + ugust(t)**2 + ublow(p)**2))
            end if

            ! Bulk boundary layer resistance of leaves

            uaf(p) = um(p)*sqrt( 1._r8/(ram1(p)*um(p)) )

            ! Use pft parameter for leaf characteristic width
            ! dleaf_patch if this is not an ed patch.
            ! Otherwise, the value has already been loaded
            ! during the FATES dynamics and/or initialization call
            if(.not.veg_pp%is_fates(p)) then
               dleaf_patch(p) = dleaf(veg_pp%itype(p))
            end if


            cf  = 0.01_r8/(sqrt(uaf(p))*sqrt( dleaf_patch(p) ))
            rb(p)  = 1._r8/(cf*uaf(p))
            rb1(p) = rb(p)

            ! Parameterization for variation of csoilc with canopy density from
            ! X. Zeng, University of Arizona

            w = exp(-(elai(p)+esai(p)))

            ! changed by K.Sakaguchi from here
            ! transfer coefficient over bare soil is changed to a local variable
            ! just for readability of the code (from line 680)
            csoilb = (vkc/(0.13_r8*(z0mg(c)*uaf(p)/1.5e-5_r8)**0.45_r8))

            !compute the stability parameter for ricsoilc  ("S" in Sakaguchi&Zeng,2008)

            ri = ( grav*htop(p) * (taf(p) - t_grnd(c)) ) / (taf(p) * uaf(p) **2.00_r8)

            !! modify csoilc value (0.004) if the under-canopy is in stable condition

            if ( (taf(p) - t_grnd(c) ) > 0._r8) then
               ! decrease the value of csoilc by dividing it with (1+gamma*min(S, 10.0))
               ! ria ("gmanna" in Sakaguchi&Zeng, 2008) is a constant (=0.5)
               ricsoilc = csoilc / (1.00_r8 + ria*min( ri, 10.0_r8) )
               csoilcn = csoilb*w + ricsoilc*(1._r8-w)
            else
               csoilcn = csoilb*w + csoilc*(1._r8-w)
            end if

            !! Sakaguchi changes for stability formulation ends here

            rah(p,below_canopy) = 1._r8/(csoilcn*uaf(p))
            raw(p,below_canopy) = rah(p,below_canopy)
            if (use_lch4) then
               grnd_ch4_cond(p) = 1._r8/(raw(p,above_canopy)+raw(p,below_canopy))
            end if

            ! Stomatal resistances for sunlit and shaded fractions of canopy.
            ! Done each iteration to account for differences in eah, tv.

            svpts(p) = el(p)                         ! Pa
            eah(p) = forc_pbot(t) * qaf(p) / mm_epsilon   ! Pa
            rhaf(p) = eah(p)/svpts(p)

            if (use_humhol .and. &
                nint(veg_vp%nonvascular(veg_pp%itype(p))) == 1) then
               ! Sphagnum internal water is diagnosed from liquid water in
               ! layers 3-4; intercepted canopy water supplies the external store.
               liquid_vol_3 = h2osoi_liq(c,3) / (denh2o * col_pp%dz(c,3))
               liquid_vol_4 = h2osoi_liq(c,4) / (denh2o * col_pp%dz(c,4))
               vwc_moss = max(0._r8, min(0.25_r8, &
                    0.5_r8 * (liquid_vol_3 + liquid_vol_4) - vwc_moss_offset))
               moss_water_legacy = -18032._r8 * vwc_moss**4 + &
                    7248.1_r8 * vwc_moss**3 - 591.74_r8 * vwc_moss**2 + &
                    6.9031_r8 * vwc_moss + 0.4945_r8
               if (use_prognostic_moss_water) then
                  ! Express the conserved water store relative to live moss
                  ! dry mass, matching the units expected by the historical
                  ! Sphagnum water-response equation.
                  moss_storage_min = 0._r8
                  if (use_cn) then
                     moss_biomass_kg = max(0._r8, veg_cs%totvegc(p)) * &
                          1.e-3_r8 / moss_carbon_fraction_dry_mass
                  else
                     moss_biomass_kg = moss_dry_mass_from_lai( &
                          tlai(p), slatop(veg_pp%itype(p)), &
                          veg_vp%froot_leaf(veg_pp%itype(p)))
                     if (h2o_moss_storage(p) < 0._r8) then
                        h2o_moss_storage(p) = moss_biomass_kg * moss_water_initial_content
                     end if
                  end if
                  if (moss_biomass_kg > 1.e-12_r8) then
                     moss_water_ratio = max(moss_storage_min, &
                          h2o_moss_storage(p)) / moss_biomass_kg
                  else
                     moss_water_ratio = 0._r8
                  end if
                  moss_saturation = (moss_water_ratio - moss_water_content_min) / &
                       (moss_water_content_max - moss_water_content_min)
                  moss_saturation = max(1.e-6_r8, min(1._r8, moss_saturation))
                  h2o_moss_inter(p) = min(moss_water_content_max, &
                       max(0._r8, moss_water_ratio))
                  moss_water_potential(p) = -moss_water_saturated_suction * &
                       moss_saturation**(-moss_water_clapp_hornberger_b)
               else
                  h2o_moss_inter(p) = moss_water_legacy
                  h2o_moss_storage(p) = 0._r8
                  moss_water_potential(p) = 0._r8
               end if
               if (use_prognostic_moss_water) then
                  ! Keep the diagnostic consistent with the biomass used by
                  ! the prognostic store, including when snow buries the LAI.
                  if (moss_biomass_kg > 1.e-12_r8) then
                     h2o_moss_wc(p) = h2o_moss_inter(p) + h2ocan(p) / moss_biomass_kg
                  else
                     h2o_moss_wc(p) = 0._r8
                  end if
               else if (elai(p) > 0._r8) then
                  h2o_moss_wc(p) = h2o_moss_inter(p) + h2ocan(p) / &
                       (elai(p) / slatop(veg_pp%itype(p)) * 2._r8 / 1000._r8)
               else
                  h2o_moss_wc(p) = 0._r8
               end if
            end if

            ! variables for history fields
            rah_above(p)  = rah(p,above_canopy)
            raw_above(p)  = raw(p,above_canopy)
            rah_below(p)  = rah(p,below_canopy)
            raw_below(p)  = raw(p,below_canopy)
            vpd(p)        = max((svpts(p) - eah(p)), vpd_min) * pa_to_kpa ! kPa
         end do

         ! Modification for shrubs proposed by X.D.Z
         ! Equivalent modification for soy following AgroIBIS
         ! NOTE: the following block of code was moved out of Photosynthesis subroutine and
         ! into here by M. Vertenstein on 4/6/2014 as part of making the photosynthesis
         ! routine a separate module. This move was also suggested by S. Levis in the previous
         ! version of the code.
         ! BUG MV 4/7/2014 - is this the correct place to have it in the iteration?
         ! THIS SHOULD BE MOVED OUT OF THE ITERATION but will change answers -

         do f = 1, fn
            p = filterp(f)
            c = veg_pp%column(p)
            if(.not.veg_pp%is_fates(p)) then
               ! soybean (crop with N fixation)
               if (crop(veg_pp%itype(p)) >= 1 .and. nfixer(veg_pp%itype(p)) == 1) then

                  btran(p) = min(1._r8, btran(p) * 1.25_r8)
               end if
            end if
         end do


         if ( use_fates ) then
#ifndef _OPENACC
            call alm_fates%wrap_photosynthesis(bounds, fn, filterp(1:fn), &
                  svpts(begp:endp), eah(begp:endp), o2(begp:endp), &
                  co2(begp:endp), rb(begp:endp), dayl_factor(begp:endp), &
                  atm2lnd_vars, canopystate_vars, photosyns_vars)
#endif
         else ! not use_fates

            if ( use_hydrstress ) then
               call PhotosynthesisHydraulicStress (bounds, fn, filterp, &
                    svpts(begp:endp), eah(begp:endp), o2(begp:endp), co2(begp:endp), rb(begp:endp), bsun(begp:endp), &
                    bsha(begp:endp), btran(begp:endp), dayl_factor(begp:endp), &
                    qsatl(begp:endp), qaf(begp:endp),     &
                    atm2lnd_vars, soilstate_vars, surfalb_vars, solarabs_vars,    &
                    canopystate_vars, photosyns_vars)
            else
               call Photosynthesis (bounds, fn, filterp, &
                        svpts(begp:endp), eah(begp:endp), o2(begp:endp), co2(begp:endp), rb(begp:endp), btran(begp:endp), &
                        dayl_factor(begp:endp), atm2lnd_vars,  surfalb_vars, solarabs_vars, &
                        canopystate_vars, photosyns_vars, 'sun')
            end if

            if ( use_c13 ) then
               call Fractionation (bounds, fn, filterp, &
                     cnstate_vars, solarabs_vars, surfalb_vars, photosyns_vars, &
                    1)
            endif

            do f = 1, fn
               p = filterp(f)
               c = veg_pp%column(p)
               ! soybean (crop with N fixation)
               if (crop(veg_pp%itype(p)) >= 1 .and. nfixer(veg_pp%itype(p)) == 1) then
                  btran(p) = min(1._r8, btran(p) * 1.25_r8)
               end if
            end do

            if ( .not. use_hydrstress ) then
              call Photosynthesis (bounds, fn, filterp, &
                   svpts(begp:endp), eah(begp:endp), o2(begp:endp), co2(begp:endp), rb(begp:endp), btran(begp:endp), &
                   dayl_factor(begp:endp), atm2lnd_vars,surfalb_vars, solarabs_vars, &
                   canopystate_vars, photosyns_vars, 'sha')
            end if


            if ( use_c13 ) then
               call Fractionation (bounds, fn, filterp,  &
                     cnstate_vars, solarabs_vars, surfalb_vars, photosyns_vars, &
                    0)
            end if

         end if ! end of if use_fates

         do f = 1, fn
            p = filterp(f)
            c = veg_pp%column(p)
            t = veg_pp%topounit(p)
            g = veg_pp%gridcell(p)

            ! Sensible heat conductance for air, leaf and ground
            ! Moved the original subroutine in-line...

            wta    = 1._r8/rah(p,above_canopy)  ! air
            wtl    = (elai(p)+esai(p))/rb(p)    ! leaf
            wtg(p) = 1._r8/rah(p,below_canopy)  ! ground
            wtshi  = 1._r8/(wta+wtl+wtg(p))
            wtl0(p) = wtl*wtshi         ! leaf
            wtg0    = wtg(p)*wtshi      ! ground
            wta0(p) = wta*wtshi         ! air

            wtga    = wta0(p)+wtg0      ! ground + air
            wtal(p) = wta0(p)+wtl0(p)   ! air + leaf

            ! Fraction of potential evaporation from leaf

            if (fdry(p) > 0._r8) then
               rppdry  = fdry(p)*rb(p)*(laisun(p)/(rb(p)+rssun(p)) + &
                    laisha(p)/(rb(p)+rssha(p)))/elai(p)
            else
               rppdry = 0._r8
            end if

            ! Calculate canopy conductance for methane / oxygen (e.g. stomatal conductance & leaf bdy cond)
            if (use_lch4) then
               canopy_cond(p) = (laisun(p)/(rb(p)+rssun(p)) + laisha(p)/(rb(p)+rssha(p)))/max(elai(p), 0.01_r8)
            end if

            efpot = forc_rho(t)*wtl*(qsatl(p)-qaf(p))
            ! When the hydraulic stress parameterization is active calculate rpp
            ! but not transpiration
            if ( use_hydrstress ) then
              if (efpot > 0._r8) then
                 if (btran(p) > btran0) then
                   rpp = rppdry + fwet(p)
                 else
                   rpp = fwet(p)
                 end if
                 !Check total evapotranspiration from leaves
                 rpp = min(rpp, (qflx_tran_veg(p)+h2ocan(p)/dtime)/efpot)
              else
                 rpp = 1._r8
              end if
            else

              if (efpot > 0._r8) then
               if (btran(p) > btran0) then
                  qflx_tran_veg(p) = efpot*rppdry
                  rpp = rppdry + fwet(p)
               else
                  !No transpiration if btran below 1.e-10
                  rpp = fwet(p)
                  qflx_tran_veg(p) = 0._r8
               end if
               !Check total evapotranspiration from leaves
               rpp = min(rpp, (qflx_tran_veg(p)+h2ocan(p)/dtime)/efpot)
              else
               !No transpiration if potential evaporation less than zero
               rpp = 1._r8
               qflx_tran_veg(p) = 0._r8
              end if
            end if
            ! Update conductances for changes in rpp
            ! Latent heat conductances for ground and leaf.
            ! Air has same conductance for both sensible and latent heat.
            ! Moved the original subroutine in-line...

            wtaq    = frac_veg_nosno(p)/raw(p,above_canopy)             ! air
            wtlq    = frac_veg_nosno(p)*(elai(p)+esai(p))/rb(p) * rpp   ! leaf

            !Litter layer resistance. Added by K.Sakaguchi
            snow_depth_c = z_dl ! critical depth for 100% litter burial by snow (=litter thickness)
            fsno_dl = snow_depth(c)/snow_depth_c    ! effective snow cover for (dry)plant litter
            elai_dl = lai_dl*(1._r8 - min(fsno_dl,1._r8)) ! exposed (dry)litter area index
            rdl = ( 1._r8 - exp(-elai_dl) ) / ( 0.004_r8*uaf(p)) ! dry litter layer resistance

            ! add litter resistance and Lee and Pielke 1992 beta
            if (delq(p) < 0._r8) then  !dew. Do not apply beta for negative flux (follow old rsoil)
               wtgq(p) = frac_veg_nosno(p)/(raw(p,below_canopy)+rdl)
            else
               if (moss_exposed(p) > 0._r8) then
                  ! A living moss carpet need not carry the full generic dry
                  ! litter resistance. Scale that resistance only over its
                  ! exposed fraction; one recovers the previous conductance.
                  rdl_lower = rdl * (1._r8 - moss_exposed(p) * &
                       (1._r8 - moss_understory_litter_resistance_fraction))
                  wtgq(p) = frac_veg_nosno(p) * &
                       (1._r8-moss_exposed(p)*(1._r8-moss_vapor_factor(p))) / &
                       (raw(p,below_canopy)+rdl_lower)
               else if (do_soilevap_beta()) then
                     wtgq(p) = soilbeta(c)*frac_veg_nosno(p)/(raw(p,below_canopy)+rdl)
               endif
            end if

            wtsqi   = 1._r8/(wtaq+wtlq+wtgq(p))

            ! Retain the dimensional conductances for the optional shared
            ! canopy-air closure. Values for converged patches remain valid
            ! while the legacy iteration filter shrinks.
            multicanopy_wta(p) = wta
            multicanopy_wtl(p) = wtl
            multicanopy_wtaq(p) = wtaq
            multicanopy_wtlq(p) = wtlq

            wtgq0    = wtgq(p)*wtsqi      ! ground
            wtlq0(p) = wtlq*wtsqi         ! leaf
            wtaq0(p) = wtaq*wtsqi         ! air

            wtgaq    = wtaq0(p)+wtgq0     ! air + ground
            wtalq(p) = wtaq0(p)+wtlq0(p)  ! air + leaf

            dc1 = forc_rho(t)*cpair*wtl
            dc2 = hvap*forc_rho(t)*wtlq

            if (paired_bog_column(c)) then
               efsh = dc1*(t_veg(p)-taf(p))
               efe(p) = dc2*(qsatl(p)-qaf(p))
            else
               efsh = dc1*(wtga*t_veg(p)-wtg0*t_grnd(c)-wta0(p)*thm(p))
               efe(p) = dc2*(wtgaq*qsatl(p)-wtgq0*qg_lower(p)-wtaq0(p)*forc_q(t))
            end if

            ! Evaporation flux from foliage

            erre = 0._r8
            if (efe(p)*efeb(p) < 0._r8) then
               efeold = efe(p)
               efe(p)  = 0.1_r8*efeold
               erre = efe(p) - efeold
            end if
            ! fractionate ground emitted longwave
            lw_grnd=(frac_sno(c)*t_soisno(c,snl(c)+1)**4 &
                 +(1._r8-frac_sno(c)-frac_h2osfc(c))*t_soisno(c,1)**4 &
                 +frac_h2osfc(c)*t_h2osfc(c)**4)

            if (paired_bog_column(c)) then
               dt_veg(p) = (sabv(p) + air(p) + bir(p)*t_veg(p)**4 + &
                    cir(p)*lw_grnd - efsh - efe(p)) / &
                    (-4._r8*bir(p)*t_veg(p)**3 + dc1 + dc2*qsatldT(p))
            else
               dt_veg(p) = (sabv(p) + air(p) + bir(p)*t_veg(p)**4 + &
                    cir(p)*lw_grnd - efsh - efe(p)) / &
                    (-4._r8*bir(p)*t_veg(p)**3 + dc1*wtga + dc2*wtgaq*qsatldT(p))
            end if
            t_veg(p) = tlbef(p) + dt_veg(p)
            dels = dt_veg(p)
            del(p)  = abs(dels)
            err(p) = 0._r8
            if (del(p) > delmax) then
               dt_veg(p) = delmax*dels/del(p)
               t_veg(p) = tlbef(p) + dt_veg(p)
               if (paired_bog_column(c)) then
                  err(p) = sabv(p) + air(p) + bir(p)*tlbef(p)**3*(tlbef(p) + &
                       4._r8*dt_veg(p)) + cir(p)*lw_grnd - &
                       (efsh + dc1*dt_veg(p)) - &
                       (efe(p) + dc2*qsatldT(p)*dt_veg(p))
               else
                  err(p) = sabv(p) + air(p) + bir(p)*tlbef(p)**3*(tlbef(p) + &
                       4._r8*dt_veg(p)) + cir(p)*lw_grnd - &
                       (efsh + dc1*wtga*dt_veg(p)) - (efe(p) + &
                       dc2*wtgaq*qsatldT(p)*dt_veg(p))
               end if
            end if

            ! Fluxes from leaves to canopy space
            ! "efe" was limited as its sign changes frequently.  This limit may
            ! result in an imbalance in "hvap*qflx_evap_veg" and
            ! "efe + dc2*wtgaq*qsatdt_veg"

            if (paired_bog_column(c)) then
               efpot = forc_rho(t)*wtl * &
                    (qsatl(p)+qsatldT(p)*dt_veg(p)-qaf(p))
            else
               efpot = forc_rho(t)*wtl*(wtgaq*(qsatl(p)+qsatldT(p)*dt_veg(p)) &
                    -wtgq0*qg_lower(p)-wtaq0(p)*forc_q(t))
            end if
            qflx_evap_veg(p) = rpp*efpot

            ! Calculation of evaporative potentials (efpot) and
            ! interception losses; flux in kg m**-2 s-1.  ecidif
            ! holds the excess energy if all intercepted water is evaporated
            ! during the timestep.  This energy is later added to the
            ! sensible heat flux.
            if ( use_hydrstress ) then
               ecidif = max(0._r8,qflx_evap_veg(p)-qflx_tran_veg(p)-h2ocan(p)/dtime)
               qflx_evap_veg(p) = min(qflx_evap_veg(p),qflx_tran_veg(p)+h2ocan(p)/dtime)
            else

              ecidif = 0._r8
              if (efpot > 0._r8 .and. btran(p) > btran0) then
               qflx_tran_veg(p) = efpot*rppdry
              else
               qflx_tran_veg(p) = 0._r8
              end if
              ecidif = max(0._r8, qflx_evap_veg(p)-qflx_tran_veg(p)-h2ocan(p)/dtime)
              qflx_evap_veg(p) = min(qflx_evap_veg(p),qflx_tran_veg(p)+h2ocan(p)/dtime)
            end if

            if (use_prognostic_moss_water .and. use_humhol .and. &
                 nint(veg_vp%nonvascular(veg_pp%itype(p))) == 1) then
               ! Moss latent loss draws from the conserved living-moss store,
               ! not directly from the soil root sink.
               moss_storage_min = 0._r8
               moss_evap_before_limit = qflx_evap_veg(p)
               qflx_tran_veg(p) = min(qflx_tran_veg(p), &
                    max(0._r8, h2o_moss_storage(p) - moss_storage_min) / dtime)
               qflx_evap_veg(p) = min(qflx_evap_veg(p), &
                    qflx_tran_veg(p) + h2ocan(p) / dtime)
               ecidif = ecidif + max(0._r8, moss_evap_before_limit - qflx_evap_veg(p))
            end if

            ! The energy loss due to above two limits is added to
            ! the sensible heat flux.
            if (paired_bog_column(c)) then
               eflx_sh_veg(p) = efsh + dc1*dt_veg(p) + err(p) + erre + hvap*ecidif
            else
               eflx_sh_veg(p) = efsh + dc1*wtga*dt_veg(p) + err(p) + erre + hvap*ecidif
            end if

            ! Re-calculate saturated vapor pressure, specific humidity, and their
            ! derivatives at the leaf surface

            call QSat(t_veg(p), forc_pbot(t), el(p), deldT, qsatl(p), qsatldT(p))

            ! Update vegetation/ground surface temperature, canopy air
            ! temperature, canopy vapor pressure, aerodynamic temperature, and
            ! Monin-Obukhov stability parameter for next iteration.

            if (.not. paired_bog_column(c)) then
               taf(p) = wtg0*t_grnd(c) + wta0(p)*thm(p) + wtl0(p)*t_veg(p)
               qaf(p) = wtlq0(p)*qsatl(p) + wtgq0*qg_lower(p) + forc_q(t)*wtaq0(p)
            end if

            ! Update Obukhov length scale and wind speed including the
            ! stability effect

            dth(p) = thm(p)-taf(p)
            dqh(p) = forc_q(t)-qaf(p)
            delq(p) = wtalq(p)*qg_lower(p)-wtlq0(p)*qsatl(p)-wtaq0(p)*forc_q(t)

            tstar = temp1(p)*dth(p)
            qstar = temp2(p)*dqh(p)

            thvstar = tstar*(1._r8+0.61_r8*forc_q(t)) + 0.61_r8*forc_th(t)*qstar
            zeta(p) = zldis(p)*vkc*grav*thvstar/(ustar(p)**2*thv(c))

            if (zeta(p) >= 0._r8) then     !stable
               zeta(p) = min(2._r8,max(zeta(p),0.01_r8))
               um(p) = max(ur(p),0.1_r8)
            else                     !unstable
               zeta(p) = max(-100._r8,min(zeta(p),-0.01_r8))
               if ((.not. atm_gustiness) .or. force_land_gustiness) then
                  wc = beta*(-grav*ustar(p)*thvstar*zii/thv(c))**0.333_r8
                  ugust_total(p) = sqrt(ugust(t)**2 + wc**2 + ublow(p)**2)
                  um(p) = sqrt(ur(p)*ur(p)+wc*wc)
               else
                  um(p) = max(ur(p),0.1_r8)
               end if
            end if
            obu(p) = zldis(p)/zeta(p)

            if (obuold(p)*obu(p) < 0._r8) nmozsgn(p) = nmozsgn(p)+1
            if (nmozsgn(p) >= 4) obu(p) = zldis(p)/(-0.01_r8)
            obuold(p) = obu(p)

         end do   ! end of filtered pft loop

         if (use_paired_bog_multicanopy) then
            ! First close a local shrub/understory air node in each paired-bog
            ! column. Tree foliage is deliberately excluded from this node.
            ! The upper boundary is the shared tree-overstory node from the
            ! previous nonlinear iteration; the lower boundary contains all
            ! local ground conductances, including the ground beneath tree
            ! host patches. This keeps soil energy local while allowing the
            ! overstory to span the complete hummock/hollow pair.
            do c = bounds%begc, bounds%endc
               if (.not. paired_bog_column(c)) cycle
               t = col_pp%topounit(c)
               g = col_pp%gridcell(c)

               paired_patch_count = 0
               paired_first_patch = 0
               paired_air_heat_conductance = 0._r8
               paired_air_vapor_conductance = 0._r8
               paired_air_temperature = 0._r8
               paired_air_humidity = 0._r8
               paired_lower_heat_conductance = 0._r8
               paired_lower_vapor_conductance = 0._r8
               paired_lower_temperature = 0._r8
               paired_lower_humidity = 0._r8

               do f = 1, fnorig
                  p = fporig(f)
                  if (veg_pp%column(p) /= c .or. veg_pp%wtcol(p) <= 0._r8) cycle
                  if (.not. multicanopy_tree_patch(p)) then
                     paired_patch_count = paired_patch_count + 1
                     if (paired_patch_count == 1) paired_first_patch = p
                     paired_patch_weight(paired_patch_count) = veg_pp%wtcol(p)
                     paired_heat_conductance(paired_patch_count) = &
                          paired_patch_weight(paired_patch_count) * multicanopy_wtl(p)
                     paired_vapor_conductance(paired_patch_count) = &
                          paired_patch_weight(paired_patch_count) * multicanopy_wtlq(p)
                     paired_leaf_temperature(paired_patch_count) = t_veg(p)
                     paired_leaf_humidity(paired_patch_count) = qsatl(p)
                     paired_air_heat_conductance = paired_air_heat_conductance + &
                          paired_patch_weight(paired_patch_count) * multicanopy_wta(p)
                     paired_air_vapor_conductance = paired_air_vapor_conductance + &
                          paired_patch_weight(paired_patch_count) * multicanopy_wtaq(p)
                  end if
                  paired_lower_heat_conductance = paired_lower_heat_conductance + &
                       veg_pp%wtcol(p) * wtg(p)
                  paired_lower_vapor_conductance = paired_lower_vapor_conductance + &
                       veg_pp%wtcol(p) * wtgq(p)
                  paired_lower_temperature = paired_lower_temperature + &
                       veg_pp%wtcol(p) * wtg(p) * &
                       t_grnd(c)
                  paired_lower_humidity = paired_lower_humidity + &
                       veg_pp%wtcol(p) * wtgq(p) * qg_lower(p)
               end do

               ! The local-to-overstory connection is accumulated once here
               ! and reused with the opposite sign in the pair-wide tree
               ! solve below. This reciprocal conductance is the conservation
               ! contract between the two canopy levels.
               local_connection_heat(c) = paired_air_heat_conductance
               local_connection_vapor(c) = paired_air_vapor_conductance
               paired_air_temperature = shared_tree_temperature(g)
               paired_air_humidity = shared_tree_humidity(g)
               if (paired_lower_heat_conductance > 0._r8) then
                  paired_lower_temperature = paired_lower_temperature / &
                       paired_lower_heat_conductance
               else
                  paired_lower_temperature = t_grnd(c)
               end if
               if (paired_lower_vapor_conductance > 0._r8) then
                  paired_lower_humidity = paired_lower_humidity / &
                       paired_lower_vapor_conductance
               else
                  paired_lower_humidity = forc_q(t)
               end if

               call solve_shared_canopy_air(paired_patch_count, &
                    paired_heat_conductance(1:paired_patch_count), &
                    paired_vapor_conductance(1:paired_patch_count), &
                    paired_leaf_temperature(1:paired_patch_count), &
                    paired_leaf_humidity(1:paired_patch_count), &
                    paired_lower_heat_conductance, paired_lower_vapor_conductance, &
                    paired_lower_temperature, paired_lower_humidity, &
                    paired_air_heat_conductance, paired_air_vapor_conductance, &
                    paired_air_temperature, paired_air_humidity, &
                    shared_canopy_temperature, shared_canopy_humidity, &
                    shared_heat_residual, shared_vapor_residual)

               shared_air_temperature_change(c) = &
                    abs(shared_canopy_temperature-local_canopy_temperature(c))
               shared_air_humidity_change(c) = &
                    abs(shared_canopy_humidity-local_canopy_humidity(c))
               local_canopy_temperature(c) = shared_canopy_temperature
               local_canopy_humidity(c) = shared_canopy_humidity
               paired_heat_total_conductance = paired_air_heat_conductance + &
                    paired_lower_heat_conductance + &
                    sum(paired_heat_conductance(1:paired_patch_count))
               paired_vapor_total_conductance = paired_air_vapor_conductance + &
                    paired_lower_vapor_conductance + &
                    sum(paired_vapor_conductance(1:paired_patch_count))
               if (paired_heat_total_conductance > 0._r8) then
                  shared_heat_ground_factor(c) = max(0._r8, min(1._r8, &
                       1._r8-paired_lower_heat_conductance/ &
                       paired_heat_total_conductance))
               end if
               if (paired_vapor_total_conductance > 0._r8) then
                  shared_vapor_ground_factor(c) = max(0._r8, min(1._r8, &
                       1._r8-paired_lower_vapor_conductance/ &
                       paired_vapor_total_conductance))
               end if
               do f = 1, fnorig
                  p = fporig(f)
                  if (veg_pp%column(p) /= c .or. veg_pp%wtcol(p) <= 0._r8 .or. &
                       multicanopy_tree_patch(p)) cycle
                  taf(p) = local_canopy_temperature(c)
                  qaf(p) = local_canopy_humidity(c)
                  dth(p) = thm(p)-taf(p)
                  dqh(p) = forc_q(t)-qaf(p)
                  delq(p) = qg_lower(p)-qaf(p)
                  dthv(p) = dth(p)*(1._r8+0.61_r8*forc_q(t)) + &
                       0.61_r8*forc_th(t)*dqh(p)
               end do
            end do

            ! Now close one tree-overstory air node across the complete
            ! hummock/hollow pair. Tree leaf and atmospheric conductances are
            ! normalized by pair area. Each local understory node enters as a
            ! lower boundary through the exact reciprocal conductance used in
            ! its local solve above; no tree energy is assigned to an
            ! arbitrary soil column.
            do g = bounds%begg, bounds%endg
               if (paired_bog_area(g) <= 0._r8) cycle
               paired_patch_count = 0
               paired_first_patch = 0
               paired_air_heat_conductance = 0._r8
               paired_air_vapor_conductance = 0._r8
               paired_air_temperature = 0._r8
               paired_air_humidity = 0._r8
               paired_lower_heat_conductance = 0._r8
               paired_lower_vapor_conductance = 0._r8
               paired_lower_temperature = 0._r8
               paired_lower_humidity = 0._r8

               do f = 1, fnorig
                  p = fporig(f)
                  if (veg_pp%gridcell(p) /= g .or. veg_pp%wtgcell(p) <= 0._r8 .or. &
                       .not. multicanopy_tree_patch(p)) cycle
                  paired_patch_count = paired_patch_count + 1
                  if (paired_patch_count == 1) paired_first_patch = p
                  paired_patch_weight(paired_patch_count) = &
                       veg_pp%wtgcell(p) / paired_bog_area(g)
                  paired_heat_conductance(paired_patch_count) = &
                       paired_patch_weight(paired_patch_count) * multicanopy_wtl(p)
                  paired_vapor_conductance(paired_patch_count) = &
                       paired_patch_weight(paired_patch_count) * multicanopy_wtlq(p)
                  paired_leaf_temperature(paired_patch_count) = t_veg(p)
                  paired_leaf_humidity(paired_patch_count) = qsatl(p)
                  paired_air_heat_conductance = paired_air_heat_conductance + &
                       paired_patch_weight(paired_patch_count) * multicanopy_wta(p)
                  paired_air_vapor_conductance = paired_air_vapor_conductance + &
                       paired_patch_weight(paired_patch_count) * multicanopy_wtaq(p)
                  paired_air_temperature = paired_air_temperature + &
                       paired_patch_weight(paired_patch_count) * multicanopy_wta(p) * thm(p)
                  paired_air_humidity = paired_air_humidity + &
                       paired_patch_weight(paired_patch_count) * multicanopy_wtaq(p) * &
                       forc_q(veg_pp%topounit(p))
               end do
               do c = bounds%begc, bounds%endc
                  if (.not. paired_bog_column(c) .or. col_pp%gridcell(c) /= g) cycle
                  paired_lower_heat_conductance = paired_lower_heat_conductance + &
                       col_pp%wtgcell(c) / paired_bog_area(g) * local_connection_heat(c)
                  paired_lower_vapor_conductance = paired_lower_vapor_conductance + &
                       col_pp%wtgcell(c) / paired_bog_area(g) * local_connection_vapor(c)
                  paired_lower_temperature = paired_lower_temperature + &
                       col_pp%wtgcell(c) / paired_bog_area(g) * &
                       local_connection_heat(c) * local_canopy_temperature(c)
                  paired_lower_humidity = paired_lower_humidity + &
                       col_pp%wtgcell(c) / paired_bog_area(g) * &
                       local_connection_vapor(c) * local_canopy_humidity(c)
               end do

               if (paired_patch_count <= 0) cycle
               if (paired_air_heat_conductance > 0._r8) then
                  paired_air_temperature = paired_air_temperature / &
                       paired_air_heat_conductance
               else
                  paired_air_temperature = thm(paired_first_patch)
               end if
               if (paired_air_vapor_conductance > 0._r8) then
                  paired_air_humidity = paired_air_humidity / &
                       paired_air_vapor_conductance
               else
                  paired_air_humidity = forc_q(veg_pp%topounit(paired_first_patch))
               end if
               if (paired_lower_heat_conductance > 0._r8) then
                  paired_lower_temperature = paired_lower_temperature / &
                       paired_lower_heat_conductance
               else
                  paired_lower_temperature = paired_air_temperature
               end if
               if (paired_lower_vapor_conductance > 0._r8) then
                  paired_lower_humidity = paired_lower_humidity / &
                       paired_lower_vapor_conductance
               else
                  paired_lower_humidity = paired_air_humidity
               end if

               call solve_shared_canopy_air(paired_patch_count, &
                    paired_heat_conductance(1:paired_patch_count), &
                    paired_vapor_conductance(1:paired_patch_count), &
                    paired_leaf_temperature(1:paired_patch_count), &
                    paired_leaf_humidity(1:paired_patch_count), &
                    paired_lower_heat_conductance, paired_lower_vapor_conductance, &
                    paired_lower_temperature, paired_lower_humidity, &
                    paired_air_heat_conductance, paired_air_vapor_conductance, &
                    paired_air_temperature, paired_air_humidity, &
                    shared_canopy_temperature, shared_canopy_humidity, &
                    shared_heat_residual, shared_vapor_residual)

               shared_tree_temperature_change(g) = &
                    abs(shared_canopy_temperature - shared_tree_temperature(g))
               shared_tree_humidity_change(g) = &
                    abs(shared_canopy_humidity - shared_tree_humidity(g))
               shared_tree_temperature(g) = shared_canopy_temperature
               shared_tree_humidity(g) = shared_canopy_humidity

               do f = 1, fnorig
                  p = fporig(f)
                  if (veg_pp%gridcell(p) /= g .or. veg_pp%wtgcell(p) <= 0._r8) cycle
                  t = veg_pp%topounit(p)
                  c = veg_pp%column(p)
                  if (multicanopy_tree_patch(p)) then
                     taf(p) = shared_canopy_temperature
                     qaf(p) = shared_canopy_humidity
                  else
                     taf(p) = local_canopy_temperature(c)
                     qaf(p) = local_canopy_humidity(c)
                  end if
                  dth(p) = thm(p) - taf(p)
                  dqh(p) = forc_q(t) - qaf(p)
                  delq(p) = qg_lower(p) - qaf(p)
                  dthv(p) = dth(p)*(1._r8+0.61_r8*forc_q(t)) + &
                       0.61_r8*forc_th(t)*dqh(p)
               end do
            end do
         end if

         do f = 1, fn
           p = filterp(f)
           t = veg_pp%topounit(p)
           lbl_rsc_h2o(p) = getlblcef(forc_rho(t),t_veg(p))*uaf(p)/(uaf(p)**2._r8+1.e-10_r8)   !laminar boundary resistance for h2o over leaf, should I make this consistent for latent heat calculation?
         enddo

         ! Test for convergence
         iter_final = itlef
         itlef = itlef+1
         if (itlef > itmin) then
            do f = 1, fn
               p = filterp(f)
               dele(p) = abs(efe(p)-efeb(p))
               efeb(p) = efe(p)
               det(p)  = max(del(p),del2(p))
               num_iter(p) = real(itlef,r8)
            end do
            fnold = fn
            paired_bog_needs_iteration = .false.
            paired_bog_pair_needs_iteration = .false.
            if (use_paired_bog_multicanopy) then
               do f = 1, fnold
                  p = filterp(f)
                  c = veg_pp%column(p)
                  if (.not. paired_bog_column(c)) cycle
                  if (.not. (det(p) < dtmin .and. dele(p) < dlemin) .or. &
                       (implicit_stress .and. abs(tau_diff(p)) >= dtaumin)) then
                     paired_bog_needs_iteration(c) = .true.
                  end if
               end do
               do c = bounds%begc, bounds%endc
                  if (.not. paired_bog_column(c)) cycle
                  if (shared_air_temperature_change(c) >= dtmin .or. &
                       shared_air_humidity_change(c) >= dqmin) then
                     paired_bog_needs_iteration(c) = .true.
                  end if
               end do
               do g = bounds%begg, bounds%endg
                  if (paired_bog_area(g) <= 0._r8) cycle
                  if (shared_tree_temperature_change(g) >= dtmin .or. &
                       shared_tree_humidity_change(g) >= dqmin) then
                     paired_bog_pair_needs_iteration(g) = .true.
                  end if
               end do
               do c = bounds%begc, bounds%endc
                  if (.not. paired_bog_column(c)) cycle
                  if (paired_bog_pair_needs_iteration(col_pp%gridcell(c))) &
                       paired_bog_needs_iteration(c) = .true.
               end do
            end if
            fn = 0
            do f = 1, fnold
               p = filterp(f)
               c = veg_pp%column(p)
               if ((paired_bog_column(c) .and. paired_bog_needs_iteration(c)) .or. &
                    (.not. paired_bog_column(c) .and. &
                    (.not. (det(p) < dtmin .and. dele(p) < dlemin) .or. &
                    (implicit_stress .and. abs(tau_diff(p)) >= dtaumin)))) then
                  fn = fn + 1
                  filterp(fn) = p
               end if
            end do
         end if

      end do ITERATION     ! End stability iteration
      call t_stop_lnd(event)

      fn = fnorig
      filterp(1:fn) = fporig(1:fn)

      do f = 1, fn
         p = filterp(f)
         c = veg_pp%column(p)
         t = veg_pp%topounit(p)
         g = veg_pp%gridcell(p)

         ! Energy balance check in canopy

         lw_grnd=(frac_sno(c)*t_soisno(c,snl(c)+1)**4 &
              +(1._r8-frac_sno(c)-frac_h2osfc(c))*t_soisno(c,1)**4 &
              +frac_h2osfc(c)*t_h2osfc(c)**4)

         err(p) = sabv(p) + air(p) + bir(p)*tlbef(p)**3*(tlbef(p) + 4._r8*dt_veg(p)) &
                                !+ cir(p)*t_grnd(c)**4 - eflx_sh_veg(p) - hvap*qflx_evap_veg(p)
              + cir(p)*lw_grnd - eflx_sh_veg(p) - hvap*qflx_evap_veg(p)

         ! Fluxes from ground to canopy space

         if (paired_bog_column(c)) then
            delt = t_grnd(c) - local_canopy_temperature(c)
         else
            delt = wtal(p)*t_grnd(c)-wtl0(p)*t_veg(p)-wta0(p)*thm(p)
         end if
         taux(p) = -forc_rho(t)*forc_u(t)/ram1(p)
         tauy(p) = -forc_rho(t)*forc_v(t)/ram1(p)
         if (implicit_stress) then
            taux(p) = taux(p) * (wind_speed_adj(p) / wind_speed0(p))
            tauy(p) = tauy(p) * (wind_speed_adj(p) / wind_speed0(p))
         end if
         eflx_sh_grnd(p) = cpair*forc_rho(t)*wtg(p)*delt

         ! compute individual sensible heat fluxes
         if (paired_bog_column(c)) then
            delt_snow = t_soisno(c,snl(c)+1) - local_canopy_temperature(c)
         else
            delt_snow = wtal(p)*t_soisno(c,snl(c)+1)-wtl0(p)*t_veg(p)-wta0(p)*thm(p)
         end if
         eflx_sh_snow(p) = cpair*forc_rho(t)*wtg(p)*delt_snow

         if (paired_bog_column(c)) then
            delt_soil = t_soisno(c,1) - local_canopy_temperature(c)
         else
            delt_soil = wtal(p)*t_soisno(c,1)-wtl0(p)*t_veg(p)-wta0(p)*thm(p)
         end if
         eflx_sh_soil(p) = cpair*forc_rho(t)*wtg(p)*delt_soil

         if (paired_bog_column(c)) then
            delt_h2osfc = t_h2osfc(c) - local_canopy_temperature(c)
         else
            delt_h2osfc = wtal(p)*t_h2osfc(c)-wtl0(p)*t_veg(p)-wta0(p)*thm(p)
         end if
         eflx_sh_h2osfc(p) = cpair*forc_rho(t)*wtg(p)*delt_h2osfc
         if (paired_bog_column(c)) then
            qflx_evap_soi(p) = forc_rho(t)*wtgq(p)* &
                 (qg_lower(p)-local_canopy_humidity(c))
         else
            qflx_evap_soi(p) = forc_rho(t)*wtgq(p)*delq(p)
         end if

         ! compute individual latent heat fluxes
         if (paired_bog_column(c)) then
            delq_snow = qg_snow(c) - local_canopy_humidity(c)
         else
            delq_snow = wtalq(p)*qg_snow(c)-wtlq0(p)*qsatl(p)-wtaq0(p)*forc_q(t)
         end if
         qflx_ev_snow(p) = forc_rho(t)*wtgq(p)*delq_snow

         if (paired_bog_column(c)) then
            delq_soil = qg_lower_soil(p) - local_canopy_humidity(c)
         else
            delq_soil = wtalq(p)*qg_lower_soil(p)-wtlq0(p)*qsatl(p)-wtaq0(p)*forc_q(t)
         end if
         qflx_ev_soil(p) = forc_rho(t)*wtgq(p)*delq_soil

         if (paired_bog_column(c)) then
            delq_h2osfc = qg_h2osfc(c) - local_canopy_humidity(c)
         else
            delq_h2osfc = wtalq(p)*qg_h2osfc(c)-wtlq0(p)*qsatl(p)-wtaq0(p)*forc_q(t)
         end if
         qflx_ev_h2osfc(p) = forc_rho(t)*wtgq(p)*delq_h2osfc

         ! 2 m height air temperature

         t_ref2m(p) = thm(p) + temp1(p)*dth(p)*(1._r8/temp12m(p) - 1._r8/temp1(p))
         t_ref2m_r(p) = t_ref2m(p)

         ! 2 m height specific humidity

         q_ref2m(p) = forc_q(t) + temp2(p)*dqh(p)*(1._r8/temp22m(p) - 1._r8/temp2(p))

         ! 2 m height relative humidity

         call QSat(t_ref2m(p), forc_pbot(t), e_ref2m, de2mdT, qsat_ref2m, dqsat2mdT)
         rh_ref2m(p) = min(100._r8, q_ref2m(p) / qsat_ref2m * 100._r8)
         rh_ref2m_r(p) = rh_ref2m(p)

         ! Downward longwave radiation below the canopy

         if (use_finetop_rad) then
            slope_rad = slope_deg(g) * deg2rad
            dlrad(p) = (1._r8-emv(p))*emg(c)*forc_lwrad(t) + &
                  emv(p)*emg(c)*sb*tlbef(p)**3*(tlbef(p) + 4._r8*dt_veg(p))/cos(slope_rad)
         else
            dlrad(p) = (1._r8-emv(p))*emg(c)*forc_lwrad(t) + &
                  emv(p)*emg(c)*sb*tlbef(p)**3*(tlbef(p) + 4._r8*dt_veg(p))
         endif
         ! Upward longwave radiation above the canopy
         if (use_finetop_rad) then
            slope_rad = slope_deg(g) * deg2rad
            ulrad(p) = ((1._r8-emg(c))*(1._r8-emv(p))*(1._r8-emv(p))*forc_lwrad(t) &
                + emv(p)*(1._r8+(1._r8-emg(c))*(1._r8-emv(p)))*sb*tlbef(p)**3*(tlbef(p) + &
                4._r8*dt_veg(p))/cos(slope_rad) + emg(c)*(1._r8-emv(p))*sb*lw_grnd/cos(slope_rad))
         else
            ulrad(p) = ((1._r8-emg(c))*(1._r8-emv(p))*(1._r8-emv(p))*forc_lwrad(t) &
                + emv(p)*(1._r8+(1._r8-emg(c))*(1._r8-emv(p)))*sb*tlbef(p)**3*(tlbef(p) + &
                4._r8*dt_veg(p)) + emg(c)*(1._r8-emv(p))*sb*lw_grnd)
         endif
         ! Derivative of soil energy flux with respect to soil temperature

         if (paired_bog_column(c)) then
            cgrnds(p) = cgrnds(p) + cpair*forc_rho(t)*wtg(p) * &
                 shared_heat_ground_factor(c)
            cgrndl(p) = cgrndl(p) + forc_rho(t)*wtgq(p) * &
                 shared_vapor_ground_factor(c)*dqgdT(c)
         else
            cgrnds(p) = cgrnds(p) + cpair*forc_rho(t)*wtg(p)*wtal(p)
            cgrndl(p) = cgrndl(p) + forc_rho(t)*wtgq(p)*wtalq(p)*dqgdT(c)
         end if
         cgrnd(p)  = cgrnds(p) + cgrndl(p)*htvp(c)

         ! Update dew accumulation (kg/m2)

         h2ocan(p) = max(0._r8,h2ocan(p)+(qflx_tran_veg(p)-qflx_evap_veg(p))*dtime)

         ! Check for convergence of stress.
         if (implicit_stress .and. abs(tau_diff(p)) > dtaumin) then
            if (nstep_mod > 0) then ! Suppress common warnings on the first time step.
               write(iulog,*)'WARNING: Stress did not converge for canopy ',&
                    ' nstep = ',nstep_mod,' p= ',p,' prev_tau_diff= ',prev_tau_diff(p),&
                    ' tau_diff= ',tau_diff(p),' tau= ',tau(p),&
                    ' wind_speed_adj= ',wind_speed_adj(p),' iter_final= ',iter_final
            end if
         end if

      end do

      if ( use_fates ) then

#ifndef _OPENACC
        call alm_fates%wrap_accumulatefluxes(bounds,fn,filterp(1:fn))
        call alm_fates%wrap_hydraulics_drive(bounds,fn,filterp(1:fn),soilstate_vars, &
             solarabs_vars,energyflux_vars)
#endif
      else

         ! Determine total photosynthesis
         call PhotosynthesisTotal(fn, filterp, &
              atm2lnd_vars, cnstate_vars, canopystate_vars, photosyns_vars)

         if (use_moss_understory) then
            if (use_shared_bog_tree_moss_shading) then
               ! Spread tree optical depth over the bog and shrub optical
               ! depth over each topounit. This approximates a bog-scale tree
               ! canopy above a topounit-scale shrub canopy for moss only.
               ! Host and ground radiation retain their local solve.
               bog_area = 0._r8
               tree_beam_tau = 0._r8
               tree_direct_tau = 0._r8
               tree_diffuse_tau = 0._r8
               shrub_beam_tau = 0._r8
               shrub_direct_tau = 0._r8
               shrub_diffuse_tau = 0._r8
               if (use_shared_bog_shrub_moss_shading) then
                  shrub_beam_tau_bog = 0._r8
                  shrub_direct_tau_bog = 0._r8
                  shrub_diffuse_tau_bog = 0._r8
               end if
               do t = bounds%begt, bounds%endt
                  if (.not. top_pp%active(t) .or. .not. top_pp%is_bog(t)) cycle
                  g = top_pp%gridcell(t)
                  bog_area(g) = bog_area(g) + top_pp%wtgcell(t)
               end do
               do f = 1, fn
                  p = filterp(f)
                  t = veg_pp%topounit(p)
                  if (.not. top_pp%is_bog(t) .or. veg_pp%wtgcell(p) <= 0._r8) cycle
                  g = veg_pp%gridcell(p)
                  if (veg_vp%woody(veg_pp%itype(p)) == 1._r8 .and. &
                       index(trim(pftname(veg_pp%itype(p))), '_tree') > 0) then
                     tree_beam_tau(g) = tree_beam_tau(g) - veg_pp%wtgcell(p) * &
                          log(max(1.e-12_r8,min(1._r8,surfalb_vars%ftdd_patch(p,1))))
                     tree_direct_tau(g) = tree_direct_tau(g) - veg_pp%wtgcell(p) * &
                          log(max(1.e-12_r8,min(1._r8,surfalb_vars%ftdd_patch(p,1) + &
                          surfalb_vars%ftid_patch(p,1))))
                     tree_diffuse_tau(g) = tree_diffuse_tau(g) - veg_pp%wtgcell(p) * &
                          log(max(1.e-12_r8,min(1._r8,surfalb_vars%ftii_patch(p,1))))
                  else if (index(trim(pftname(veg_pp%itype(p))), '_shrub') > 0 .and. &
                       top_pp%wtgcell(t) > 0._r8) then
                     shrub_beam_tau(t) = shrub_beam_tau(t) - &
                          veg_pp%wtgcell(p) / top_pp%wtgcell(t) * &
                          log(max(1.e-12_r8,min(1._r8,surfalb_vars%ftdd_patch(p,1))))
                     shrub_direct_tau(t) = shrub_direct_tau(t) - &
                          veg_pp%wtgcell(p) / top_pp%wtgcell(t) * &
                          log(max(1.e-12_r8,min(1._r8,surfalb_vars%ftdd_patch(p,1) + &
                          surfalb_vars%ftid_patch(p,1))))
                     shrub_diffuse_tau(t) = shrub_diffuse_tau(t) - &
                          veg_pp%wtgcell(p) / top_pp%wtgcell(t) * &
                          log(max(1.e-12_r8,min(1._r8,surfalb_vars%ftii_patch(p,1))))
                     if (use_shared_bog_shrub_moss_shading) then
                        shrub_beam_tau_bog(g) = shrub_beam_tau_bog(g) - &
                             veg_pp%wtgcell(p) * &
                             log(max(1.e-12_r8,min(1._r8,surfalb_vars%ftdd_patch(p,1))))
                        shrub_direct_tau_bog(g) = shrub_direct_tau_bog(g) - &
                             veg_pp%wtgcell(p) * &
                             log(max(1.e-12_r8,min(1._r8,surfalb_vars%ftdd_patch(p,1) + &
                             surfalb_vars%ftid_patch(p,1))))
                        shrub_diffuse_tau_bog(g) = shrub_diffuse_tau_bog(g) - &
                             veg_pp%wtgcell(p) * &
                             log(max(1.e-12_r8,min(1._r8,surfalb_vars%ftii_patch(p,1))))
                     end if
                  end if
               end do
               tree_beam_trans = 1._r8
               tree_direct_trans = 1._r8
               tree_diffuse_trans = 1._r8
               do g = bounds%begg, bounds%endg
                  if (bog_area(g) <= 0._r8) cycle
                  tree_beam_trans(g) = exp(-tree_beam_tau(g) / bog_area(g))
                  tree_direct_trans(g) = exp(-tree_direct_tau(g) / bog_area(g))
                  tree_diffuse_trans(g) = exp(-tree_diffuse_tau(g) / bog_area(g))
               end do
               if (use_shared_bog_shrub_moss_shading) then
                  do t = bounds%begt, bounds%endt
                     if (.not. top_pp%active(t) .or. .not. top_pp%is_bog(t)) cycle
                     g = top_pp%gridcell(t)
                     if (bog_area(g) <= 0._r8) cycle
                     shrub_beam_tau(t) = shrub_beam_tau_bog(g) / bog_area(g)
                     shrub_direct_tau(t) = shrub_direct_tau_bog(g) / bog_area(g)
                     shrub_diffuse_tau(t) = shrub_diffuse_tau_bog(g) / bog_area(g)
                  end do
               end if
               shrub_beam_trans = exp(-shrub_beam_tau)
               shrub_direct_trans = exp(-shrub_direct_tau)
               shrub_diffuse_trans = exp(-shrub_diffuse_tau)
            end if
            ! Diagnose a disjoint moss photosynthesis flux after the host
            ! energy and photosynthesis iteration has converged. The canopy
            ! filter is restored to its original membership above; patches
            ! excluded by snow cover intentionally retain zero exposed-moss
            ! PAR and FPSN. The host canopy's standard FPSN is unchanged.
            do f = 1, fn
               p = filterp(f)
               c = veg_pp%column(p)
               t = veg_pp%topounit(p)
               if (.not. veg_pp%is_on_soil_col(p) .or. &
                    veg_pp%is_moss_bgc_overlay(p) .or. &
                    top_pp%peat_depth(t) <= 0._r8 .or. &
                    nint(veg_vp%nonvascular(veg_pp%itype(p))) == 1) cycle
               moss_par_local = max(0._r8,top_af%solad(t,1)) * &
                    max(0._r8,surfalb_vars%ftdd_patch(p,1) + &
                    surfalb_vars%ftid_patch(p,1)) + &
                    max(0._r8,top_af%solai(t,1)) * &
                    max(0._r8,surfalb_vars%ftii_patch(p,1))
               photosyns_vars%moss_understory_par_local_patch(p) = moss_par_local
               moss_par_direct = max(0._r8,top_af%solad(t,1) * surfalb_vars%ftdd_patch(p,1))
               moss_par_diffuse = max(0._r8,top_af%solad(t,1) * surfalb_vars%ftid_patch(p,1) + &
                    top_af%solai(t,1) * surfalb_vars%ftii_patch(p,1))
               moss_par_gap = moss_par_local
               moss_par_shade = moss_par_local
               if (use_paired_bog_multicanopy .and. paired_bog_column(c)) then
                  ! The paired-bog radiation operator has already propagated
                  ! direct and diffuse shortwave through the shared tree layer
                  ! and the topounit-local vascular understory. Use that same
                  ! lower-boundary radiation for moss FPSN that is used by the
                  ! moss/ground surface-energy solve.
                  moss_par_direct = max(0._r8, &
                       solarabs_vars%mc_lower_par_direct_patch(p))
                  moss_par_diffuse = max(0._r8, &
                       solarabs_vars%mc_lower_par_diffuse_patch(p))
                  moss_par_gap = moss_par_direct + moss_par_diffuse
                  moss_par_shade = moss_par_gap
               else if (use_shared_bog_tree_moss_shading .and. top_pp%is_bog(t)) then
                  g = veg_pp%gridcell(p)
                  tree_scattered = max(0._r8,tree_direct_trans(g)-tree_beam_trans(g))
                  shrub_scattered = max(0._r8,shrub_direct_trans(t)-shrub_beam_trans(t))
                  moss_shade_direct = max(0._r8,top_af%solad(t,1) * &
                       tree_beam_trans(g) * shrub_beam_trans(t))
                  moss_shade_diffuse = max(0._r8,top_af%solad(t,1) * &
                       (tree_beam_trans(g) * shrub_scattered + &
                       tree_scattered * shrub_diffuse_trans(t)) + &
                       top_af%solai(t,1) * tree_diffuse_trans(g) * shrub_diffuse_trans(t))
                  moss_par_shade = moss_shade_direct + moss_shade_diffuse
                  moss_gap_direct = max(0._r8,top_af%solad(t,1) * shrub_beam_trans(t))
                  moss_gap_diffuse = max(0._r8,top_af%solad(t,1) * shrub_scattered + &
                       top_af%solai(t,1) * shrub_diffuse_trans(t))
                  moss_par_gap = moss_gap_direct + moss_gap_diffuse
                  moss_par_direct = (1._r8-bog_tree_gap_fraction) * &
                       moss_shade_direct + &
                       bog_tree_gap_fraction * moss_gap_direct
                  moss_par_diffuse = (1._r8-bog_tree_gap_fraction) * &
                       moss_shade_diffuse + &
                       bog_tree_gap_fraction * moss_gap_diffuse
               end if
               moss_par = moss_par_local
               if ((use_paired_bog_multicanopy .and. paired_bog_column(c)) .or. &
                    (use_shared_bog_tree_moss_shading .and. top_pp%is_bog(t))) &
                    moss_par = moss_par_direct + moss_par_diffuse
               photosyns_vars%moss_understory_par_patch(p) = moss_par
               photosyns_vars%moss_understory_par_top_patch(p) = &
                    max(0._r8,top_af%solad(t,1)) + &
                    max(0._r8,top_af%solai(t,1))
               photosyns_vars%moss_understory_par_direct_patch(p) = moss_par_direct
               photosyns_vars%moss_understory_par_diffuse_patch(p) = moss_par_diffuse
               if (canopystate_vars%moss_understory_lai_patch(p) <= 0._r8) cycle
               moss_soil_water_total = max(0._r8,h2osoi_liq(c,1)) + &
                    max(0._r8,h2osoi_ice(c,1))
               moss_liquid_fraction = 1._r8
               if (moss_soil_water_total > 1.e-12_r8) then
                  moss_liquid_fraction = max(0._r8,h2osoi_liq(c,1)) / &
                       moss_soil_water_total
               end if
               if (use_cn) then
                  moss_mass = moss_overlay_dry_mass_kg(c, moss_leaf_n_g)
                  moss_leaf_n_per_lai = moss_leaf_n_g / &
                       max(canopystate_vars%moss_understory_lai_patch(p),1.e-12_r8)
               else
                  moss_leaf_n_per_lai = 1._r8 / &
                       (veg_vp%slatop(18)*veg_vp%leafcn(18))
               end if
               if (.not. (use_paired_bog_multicanopy .and. paired_bog_column(c)) .and. &
                    use_shared_bog_tree_moss_shading .and. top_pp%is_bog(t) .and. &
                    bog_tree_gap_fraction > 0._r8) then
                  moss_fpsn_shade = MossUnderstoryFPSN(18, &
                       canopystate_vars%moss_understory_lai_patch(p),moss_par_shade, &
                       t_soisno(c,1),veg_es%t_a10(p),h2o_moss_wc(p), &
                       moss_liquid_fraction,eah(p),forc_pbot(t), &
                       co2(p),o2(p),rb(p),dayl_factor(p),thm(p), &
                       moss_leaf_n_per_lai, &
                       photosyns_vars%moss_understory_leaf_mr_patch(p))
                  moss_fpsn_gap = MossUnderstoryFPSN(18, &
                       canopystate_vars%moss_understory_lai_patch(p),moss_par_gap, &
                       t_soisno(c,1),veg_es%t_a10(p),h2o_moss_wc(p), &
                       moss_liquid_fraction,eah(p),forc_pbot(t), &
                       co2(p),o2(p),rb(p),dayl_factor(p),thm(p), &
                       moss_leaf_n_per_lai, &
                       photosyns_vars%moss_understory_leaf_mr_patch(p))
                  photosyns_vars%moss_understory_fpsn_patch(p) = moss_exposed(p) * &
                       ((1._r8-bog_tree_gap_fraction)*moss_fpsn_shade + &
                       bog_tree_gap_fraction*moss_fpsn_gap)
               else
                  photosyns_vars%moss_understory_fpsn_patch(p) = &
                       moss_exposed(p) * MossUnderstoryFPSN(18, &
                       canopystate_vars%moss_understory_lai_patch(p),moss_par, &
                       t_soisno(c,1),veg_es%t_a10(p),h2o_moss_wc(p), &
                       moss_liquid_fraction,eah(p),forc_pbot(t), &
                       co2(p),o2(p),rb(p),dayl_factor(p),thm(p), &
                       moss_leaf_n_per_lai, &
                       photosyns_vars%moss_understory_leaf_mr_patch(p))
               end if
            end do
         end if

         ! Filter out patches which have small energy balance errors; report others

         fnold = fn
         fn = 0
         do f = 1, fnold
            p = filterp(f)
            if (abs(err(p)) > 0.1_r8) then
               fn = fn + 1
               filterp(fn) = p
            end if
         end do

         do f = 1, fn
            p = filterp(f)
            write(iulog,*) 'energy balance in canopy ',p,', err=',err(p)
         end do

      end if

    end associate


  end subroutine CanopyFluxes

end module CanopyFluxesMod
