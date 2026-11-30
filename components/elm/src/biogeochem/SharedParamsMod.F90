module SharedParamsMod

  !-----------------------------------------------------------------------
  !
  ! !USES:
  use shr_kind_mod , only: r8 => shr_kind_r8
  implicit none
  save

  ! ParamsShareInst.  PGI wants the type decl. public but the instance
  ! is indeed protected.  A generic private statement at the start of the module
  ! overrides the protected functionality with PGI

  type, public :: ParamsShareType

      real(r8), pointer :: Q10_mr                => null() ! temperature dependence for maintenance respiraton
      real(r8), pointer :: Q10_hr                => null() ! temperature dependence for heterotrophic respiration
      real(r8), pointer :: Q10_hr_peat           => null() ! peat-topounit override
      real(r8), pointer :: minpsi                => null() ! minimum soil water potential for heterotrophic resp
      real(r8), pointer :: cwd_fcel              => null() ! cellulose fraction of coarse woody debris
      real(r8), pointer :: cwd_flig              => null() ! lignin fraction of coarse woody debris
      real(r8), pointer :: froz_q10              => null() ! separate q10 for frozen soil respiration rates
      real(r8), pointer :: decomp_depth_efolding => null() ! e-folding depth for reduction in decomposition (m)
      real(r8), pointer :: decomp_depth_efolding_peat => null() ! peat-topounit override (m)
      real(r8), pointer :: mino2lim              => null() ! minimum anaerobic decomposition rate as a fraction of potential aerobic rate
      real(r8), pointer :: mino2lim_peat         => null() ! peat-topounit override
      real(r8), pointer :: organic_max           => null() ! organic matter content (kg/m3) where soil is assumed to act like peat

  end type ParamsShareType

  type(ParamsShareType),protected :: ParamsShareInst

  !$acc declare create(ParamsShareInst)
  logical, public :: anoxia_wtsat = .false.
  integer, public :: nlev_soildecomp_standard = 5
  real(r8), public :: moss_capillary_max_demand_fraction = 0.10_r8
  real(r8), public :: moss_capillary_connectivity_timescale_days = 30._r8
  real(r8), public :: moss_water_layer_thickness = 0.05_r8
  real(r8), public :: moss_water_saturated_suction = 10._r8
  real(r8), public :: moss_water_clapp_hornberger_b = 3.5_r8
  real(r8), public :: moss_water_hydraulic_conductivity_sat = 1.5_r8
  real(r8), public :: moss_water_conductivity_exponent = 5._r8
  real(r8), public :: moss_initial_carbon = 10._r8
  real(r8), public :: moss_carbon_fraction_dry_mass = 0.5_r8
  real(r8), public :: moss_water_initial_content = 5._r8
  real(r8), public :: moss_water_content_min = 0.5_r8
  real(r8), public :: moss_water_content_max = 8._r8
  real(r8), public :: moss_water_drainage_threshold = 8.5_r8
  ! Height of the SP understory moss carpet above the peat surface (m).
  real(r8), public :: moss_understory_height = 0.10_r8
  ! Fraction of the generic dry-litter vapor resistance retained beneath
  ! a living moss understory (1 preserves the existing flux calculation).
  real(r8), public :: moss_understory_litter_resistance_fraction = 1._r8
  ! Optional SPRUCE shade-response half-saturation of incident moss PAR
  ! (umol photons/m2/s). Zero retains the C3 electron-transport curve.
  real(r8), public :: moss_understory_light_half_saturation = 0._r8
  real(r8), public :: moss_water_substrate_rewetting_timescale_days = 1._r8
  ! Experimental leaf-MR response, independent of the photosynthesis/VPD scalar.
  real(r8), public :: moss_leaf_mr_dry_fraction = 0.4_r8
  real(r8), public :: moss_leaf_mr_full_water_content = 6._r8
  real(r8), public :: peat_compaction_surface_density = 20._r8
  real(r8), public :: peat_compaction_deep_density = 90._r8
  real(r8), public :: peat_compaction_initial_acrotelm_depth = 0.25_r8
  real(r8), public :: peat_compaction_transition_width = 0.10_r8
  real(r8), public :: peat_compaction_zwt_running_mean_days = 30._r8
  real(r8), public :: peat_compaction_zwt_smoothing_years = 10._r8
  real(r8), public :: peat_compaction_growing_season_start_doy = 121._r8
  real(r8), public :: peat_compaction_growing_season_end_doy = 305._r8
  real(r8), public :: peat_compaction_timescale_years = 1._r8
  real(r8), public :: soil_ice_impedance_exponent = 6._r8
  ! Peat lateral liquid exchange can close at a different rate than vertical flow.
  ! When absent from the parameter file, retain the existing shared exponent.
  real(r8), public :: peat_lateral_ice_impedance_exponent = 6._r8
  ! Experimental upper-peat liquid pathway during partial freezing; zero disables it.
  real(r8), public :: peat_partial_ice_liquid_kmax = 0._r8 ! mm/s
  real(r8), public :: peat_hydraulic_b_max = 12._r8
  real(r8), public :: peat_hydraulic_b_surface = 2.7_r8
  real(r8), public :: peat_hydraulic_sucsat_surface = 10.3_r8
  real(r8), public :: peat_hydraulic_sucsat_deep = 10.1_r8
  real(r8), public :: peat_hydraulic_hksat_min = 1.e-4_r8
  real(r8), public :: peat_hydraulic_hksat_scale = 1._r8
  real(r8), public :: peat_jules_sucsat_scale = 1._r8
  real(r8), public :: peat_jules_b_scale = 1._r8
  ! Event-driven infiltration through connected large pores in low-density peat.
  ! Zero fraction disables the fast path and preserves the matrix water solve.
  real(r8), public :: peat_connected_pore_fraction_max = 0._r8
  real(r8), public :: peat_connected_pore_density_cutoff = 170._r8 ! kg dry matter/m3
  real(r8), public :: peat_connected_pore_radius_ratio = 10._r8
  real(r8), public :: peat_connected_pore_infiltration_scale = 1.e-5_r8 ! mm/s
  ! Zero preserves the surface-data fdrain decay depth (1/fdrain).
  real(r8), public :: peat_drainage_decay_depth = 0._r8
  ! Additional bog-only saturated drainage; zero preserves existing behavior (mm/day).
  real(r8), public :: peat_bog_deep_seepage_rate = 0._r8
  real(r8), public :: peat_hydraulic_carbon_fraction = 0.56_r8
  real(r8), public :: peat_hydraulic_particle_density = 1260._r8
  real(r8), public :: peat_hydraulic_bulk_density_min = 35._r8
  real(r8), public :: peat_hydraulic_bulk_density_max = 210._r8
  !$acc declare create(anoxia_wtsat)
  !$acc declare create(nlev_soildecomp_standard)
  !$acc declare copyin(moss_capillary_max_demand_fraction)
  !$acc declare copyin(moss_capillary_connectivity_timescale_days)
  !$acc declare copyin(moss_water_layer_thickness)
  !$acc declare copyin(moss_water_saturated_suction)
  !$acc declare copyin(moss_water_clapp_hornberger_b)
  !$acc declare copyin(moss_water_hydraulic_conductivity_sat)
  !$acc declare copyin(moss_water_conductivity_exponent)
  !$acc declare copyin(moss_initial_carbon)
  !$acc declare copyin(moss_carbon_fraction_dry_mass)
  !$acc declare copyin(moss_water_initial_content)
  !$acc declare copyin(moss_water_content_min)
  !$acc declare copyin(moss_water_content_max)
  !$acc declare copyin(moss_water_drainage_threshold)
  !$acc declare copyin(moss_understory_height)
  !$acc declare copyin(moss_understory_litter_resistance_fraction)
  !$acc declare copyin(moss_understory_light_half_saturation)
  !$acc declare copyin(moss_water_substrate_rewetting_timescale_days)
  !$acc declare copyin(moss_leaf_mr_dry_fraction)
  !$acc declare copyin(moss_leaf_mr_full_water_content)
  !$acc declare copyin(peat_compaction_surface_density)
  !$acc declare copyin(peat_compaction_deep_density)
  !$acc declare copyin(peat_compaction_initial_acrotelm_depth)
  !$acc declare copyin(peat_compaction_transition_width)
  !$acc declare copyin(peat_compaction_zwt_running_mean_days)
  !$acc declare copyin(peat_compaction_zwt_smoothing_years)
  !$acc declare copyin(peat_compaction_growing_season_start_doy)
  !$acc declare copyin(peat_compaction_growing_season_end_doy)
  !$acc declare copyin(peat_compaction_timescale_years)
  !$acc declare copyin(soil_ice_impedance_exponent)
  !$acc declare copyin(peat_lateral_ice_impedance_exponent)
  !$acc declare copyin(peat_partial_ice_liquid_kmax)
  !$acc declare copyin(peat_hydraulic_b_max)
  !$acc declare copyin(peat_hydraulic_b_surface)
  !$acc declare copyin(peat_hydraulic_sucsat_surface)
  !$acc declare copyin(peat_hydraulic_sucsat_deep)
  !$acc declare copyin(peat_hydraulic_hksat_min)
  !$acc declare copyin(peat_hydraulic_hksat_scale)
  !$acc declare copyin(peat_jules_sucsat_scale)
  !$acc declare copyin(peat_jules_b_scale)
  !$acc declare copyin(peat_connected_pore_fraction_max)
  !$acc declare copyin(peat_connected_pore_density_cutoff)
  !$acc declare copyin(peat_connected_pore_radius_ratio)
  !$acc declare copyin(peat_connected_pore_infiltration_scale)
  !$acc declare copyin(peat_drainage_decay_depth)
  !$acc declare copyin(peat_bog_deep_seepage_rate)
  !$acc declare copyin(peat_hydraulic_carbon_fraction)
  !$acc declare copyin(peat_hydraulic_particle_density)
  !$acc declare copyin(peat_hydraulic_bulk_density_min)
  !$acc declare copyin(peat_hydraulic_bulk_density_max)

  !-----------------------------------------------------------------------

contains

  pure real(r8) function moss_emerged_pond_fraction(pond_fraction, pond_depth_mm, micro_sigma) result(area)
    ! Flat peat topounits can have ponded water beneath exposed moss shoots.
    ! Return the fraction of the entire patch occupied by emerged moss above
    ! the pond. Preserve the existing inundation mapping for uneven surfaces.
    real(r8), intent(in) :: pond_fraction, pond_depth_mm, micro_sigma
    area = 0._r8
    if (micro_sigma <= 1.e-6_r8) then
       area = max(0._r8, min(1._r8, pond_fraction)) * &
            max(0._r8, 1._r8 - max(0._r8, pond_depth_mm) / &
            (1000._r8 * moss_understory_height))
    end if
  end function moss_emerged_pond_fraction

  pure real(r8) function moss_dry_mass_from_lai(lai, sla, froot_leaf) result(mass)
    ! SP has no prognostic vegetation carbon. Infer patch-scale dry mass
    ! (kg m-2) from prescribed leaf area and SLA (m2 gC-1). Include the
    ! fine-root-equivalent carbon implied by the moss froot_leaf ratio.
    real(r8), intent(in) :: lai, sla, froot_leaf
    mass = max(0._r8, lai) / max(sla, 1.e-12_r8) * &
         max(0._r8, 1._r8 + froot_leaf) * &
         1.e-3_r8 / moss_carbon_fraction_dry_mass
  end function moss_dry_mass_from_lai

  !-----------------------------------------------------------------------
   subroutine ParamsReadShared(ncid)
     !
     use ncdio_pio   , only : file_desc_t,ncd_io
     use abortutils  , only : endrun
     use shr_log_mod , only : errMsg => shr_log_errMsg
     use elm_varctl  , only : use_humhol, iulog
     use spmdMod     , only : masterproc
     !
     implicit none
     type(file_desc_t),intent(inout) :: ncid   ! pio netCDF file id
     !
     character(len=32)  :: subname = 'ParamsReadShared'
     character(len=100) :: errCode = '-Error reading in CN and BGC shared params file. Var:'
     logical            :: readv ! has variable been read in or not
     real(r8)           :: tempr ! temporary to read in parameter
     character(len=100) :: tString ! temp. var for reading
     !-----------------------------------------------------------------------
     !
     ! netcdf read here
     !
     allocate(ParamsShareInst%Q10_mr               )
     allocate(ParamsShareInst%Q10_hr               )
     allocate(ParamsShareInst%Q10_hr_peat          )
     allocate(ParamsShareInst%minpsi               )
     allocate(ParamsShareInst%cwd_fcel             )
     allocate(ParamsShareInst%cwd_flig             )
     allocate(ParamsShareInst%froz_q10             )
     allocate(ParamsShareInst%decomp_depth_efolding)
     allocate(ParamsShareInst%decomp_depth_efolding_peat)
     allocate(ParamsShareInst%mino2lim             )
     allocate(ParamsShareInst%mino2lim_peat        )
     allocate(ParamsShareInst%organic_max          )
     tString='q10_mr'
     call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
     if ( .not. readv ) call endrun(msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
     ParamsShareInst%Q10_mr=tempr

     tString='q10_hr'
     call ncd_io(varname=trim(tString),data=tempr, flag='read', ncid=ncid, readvar=readv)
     if ( .not. readv ) call endrun(msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
     ParamsShareInst%Q10_hr=tempr
     ParamsShareInst%Q10_hr_peat=tempr
     if (use_humhol) then
        tString='q10_hr_peat'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv, posNOTonfile=.true.)
        if (readv) ParamsShareInst%Q10_hr_peat=tempr
     end if


     tString='minpsi_hr'
     call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
     if ( .not. readv ) call endrun(msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
     ParamsShareInst%minpsi=tempr

     tString='cwd_fcel'
     call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
     if ( .not. readv ) call endrun(msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
     ParamsShareInst%cwd_fcel=tempr

     tString='cwd_flig'
     call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
     if ( .not. readv ) call endrun(msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
     ParamsShareInst%cwd_flig=tempr

     tString='froz_q10'
     call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
     if ( .not. readv ) call endrun(msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
     ParamsShareInst%froz_q10=tempr

     tString='decomp_depth_efolding'
     call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
     if ( .not. readv ) call endrun(msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
     ParamsShareInst%decomp_depth_efolding=tempr
     ParamsShareInst%decomp_depth_efolding_peat=tempr
     if (use_humhol) then
        tString='decomp_depth_efolding_peat'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv, posNOTonfile=.true.)
        if (readv) ParamsShareInst%decomp_depth_efolding_peat=tempr
     end if

     tString='mino2lim'
     call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
     if ( .not. readv ) call endrun(msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
     ParamsShareInst%mino2lim=tempr
     ParamsShareInst%mino2lim_peat=tempr
     if (use_humhol) then
        tString='mino2lim_peat'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv, posNOTonfile=.true.)
        if (readv) ParamsShareInst%mino2lim_peat=tempr
     end if
     !ParamsShareInst%mino2lim=0.2_r8

     tString='organic_max'
     call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
     if ( .not. readv ) call endrun(msg=trim(errCode)//trim(tString)//errMsg(__FILE__, __LINE__))
     ParamsShareInst%organic_max=tempr

     ! These parameters only affect runtime-gated peatland processes.  Read
     ! them from the standard ELM parameter file for HUMHOL cases, while
     ! retaining the established non-peatland values for BFB compatibility.
     if (use_humhol) then
        ! Preserve the previous generated HUMHOL default for old parameter
        ! files that predate this migration.
        soil_ice_impedance_exponent = 8._r8

        tString='moss_capillary_max_demand_fraction'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_capillary_max_demand_fraction=tempr

        tString='moss_capillary_connectivity_timescale_days'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_capillary_connectivity_timescale_days=tempr

        tString='moss_water_layer_thickness'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_water_layer_thickness=tempr

        tString='moss_understory_height'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv, posNOTonfile=.true.)
        if (readv) moss_understory_height=tempr

        tString='moss_water_saturated_suction'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_water_saturated_suction=tempr

        tString='moss_water_clapp_hornberger_b'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_water_clapp_hornberger_b=tempr

        tString='moss_water_hydraulic_conductivity_sat'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_water_hydraulic_conductivity_sat=tempr

        tString='moss_water_conductivity_exponent'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_water_conductivity_exponent=tempr

        tString='moss_initial_carbon'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_initial_carbon=tempr

        tString='moss_carbon_fraction_dry_mass'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_carbon_fraction_dry_mass=tempr

        tString='moss_water_initial_content'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_water_initial_content=tempr

        tString='moss_water_content_min'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_water_content_min=tempr

        tString='moss_water_content_max'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_water_content_max=tempr

        tString='moss_water_drainage_threshold'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_water_drainage_threshold=tempr

        tString='moss_understory_litter_resistance_fraction'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv, posNOTonfile=.true.)
        if (readv) moss_understory_litter_resistance_fraction=tempr

        tString='moss_understory_light_half_saturation'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv, posNOTonfile=.true.)
        if (readv) moss_understory_light_half_saturation=tempr


        tString='moss_water_substrate_rewetting_timescale_days'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_water_substrate_rewetting_timescale_days=tempr

        tString='moss_leaf_mr_dry_fraction'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_leaf_mr_dry_fraction=tempr

        tString='moss_leaf_mr_full_water_content'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) moss_leaf_mr_full_water_content=tempr


        tString='peat_compaction_surface_density'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_compaction_surface_density=tempr

        tString='peat_compaction_deep_density'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_compaction_deep_density=tempr

        tString='peat_compaction_initial_acrotelm_depth'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) then
           peat_compaction_initial_acrotelm_depth=tempr
        else
           ! Backward-compatible interpretation of the former fixed-profile
           ! e-folding depth while parameter files transition to the
           ! hydrologically diagnosed acrotelm boundary.
           tString='peat_compaction_efolding_depth'
           call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
           if (readv) peat_compaction_initial_acrotelm_depth=tempr
        end if

        tString='peat_compaction_transition_width'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_compaction_transition_width=tempr

        tString='peat_compaction_zwt_running_mean_days'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_compaction_zwt_running_mean_days=tempr

        tString='peat_compaction_zwt_smoothing_years'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_compaction_zwt_smoothing_years=tempr

        tString='peat_compaction_growing_season_start_doy'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_compaction_growing_season_start_doy=tempr

        tString='peat_compaction_growing_season_end_doy'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_compaction_growing_season_end_doy=tempr

        tString='peat_compaction_timescale_years'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_compaction_timescale_years=tempr

        tString='soil_ice_impedance_exponent'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) soil_ice_impedance_exponent=tempr

        peat_lateral_ice_impedance_exponent = soil_ice_impedance_exponent
        tString='peat_lateral_ice_impedance_exponent'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv, posNOTonfile=.true.)
        if (readv) peat_lateral_ice_impedance_exponent=tempr

        tString='peat_partial_ice_liquid_kmax'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv, posNOTonfile=.true.)
        if (readv) peat_partial_ice_liquid_kmax=tempr

        tString='peat_hydraulic_b_max'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_hydraulic_b_max=tempr

        tString='peat_hydraulic_b_surface'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv, posNOTonfile=.true.)
        if (readv) peat_hydraulic_b_surface=tempr

        tString='peat_hydraulic_sucsat_surface'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv, posNOTonfile=.true.)
        if (readv) peat_hydraulic_sucsat_surface=tempr

        tString='peat_hydraulic_sucsat_deep'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv, posNOTonfile=.true.)
        if (readv) peat_hydraulic_sucsat_deep=tempr

        tString='peat_hydraulic_hksat_min'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_hydraulic_hksat_min=tempr

        tString='peat_hydraulic_hksat_scale'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_hydraulic_hksat_scale=tempr

        tString='peat_jules_sucsat_scale'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_jules_sucsat_scale=tempr

        tString='peat_jules_b_scale'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_jules_b_scale=tempr

        tString='peat_connected_pore_fraction_max'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_connected_pore_fraction_max=tempr

        tString='peat_connected_pore_density_cutoff'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_connected_pore_density_cutoff=tempr

        tString='peat_connected_pore_radius_ratio'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_connected_pore_radius_ratio=tempr

        tString='peat_connected_pore_infiltration_scale'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_connected_pore_infiltration_scale=tempr

        tString='peat_drainage_decay_depth'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_drainage_decay_depth=tempr

        tString='peat_bog_deep_seepage_rate'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_bog_deep_seepage_rate=tempr

        tString='peat_hydraulic_carbon_fraction'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_hydraulic_carbon_fraction=tempr

        tString='peat_hydraulic_particle_density'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_hydraulic_particle_density=tempr

        tString='peat_hydraulic_bulk_density_min'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_hydraulic_bulk_density_min=tempr

        tString='peat_hydraulic_bulk_density_max'
        call ncd_io(trim(tString),tempr, 'read', ncid, readvar=readv)
        if (readv) peat_hydraulic_bulk_density_max=tempr

        if (moss_capillary_max_demand_fraction < 0._r8 .or. &
             moss_capillary_max_demand_fraction > 1._r8) then
           call endrun(msg=' ERROR: moss_capillary_max_demand_fraction must be in [0,1]'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (moss_capillary_connectivity_timescale_days <= 0._r8) then
           call endrun(msg=' ERROR: moss_capillary_connectivity_timescale_days must be positive'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (moss_leaf_mr_dry_fraction < 0._r8 .or. &
             moss_leaf_mr_dry_fraction > 1._r8 .or. &
             moss_leaf_mr_full_water_content <= 0._r8) then
           call endrun(msg=' ERROR: invalid moss leaf-MR moisture parameters'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (moss_understory_height <= 0._r8 .or. &
             moss_water_layer_thickness <= 0._r8 .or. &
             moss_water_saturated_suction <= 0._r8 .or. &
             moss_water_clapp_hornberger_b <= 0._r8 .or. &
             moss_water_hydraulic_conductivity_sat <= 0._r8 .or. &
             moss_water_conductivity_exponent <= 0._r8 .or. &
             moss_initial_carbon <= 0._r8 .or. &
             moss_carbon_fraction_dry_mass <= 0._r8 .or. &
             moss_carbon_fraction_dry_mass > 1._r8 .or. &
             moss_water_initial_content < 0._r8 .or. &
             moss_water_content_min < 0._r8 .or. &
             moss_water_content_max <= moss_water_content_min .or. &
             moss_water_drainage_threshold < moss_water_content_max .or. &
             moss_water_substrate_rewetting_timescale_days <= 0._r8 .or. &
             moss_water_initial_content > moss_water_content_max) then
           call endrun(msg=' ERROR: invalid prognostic moss-water parameters'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (soil_ice_impedance_exponent < 0._r8) then
           call endrun(msg=' ERROR: soil_ice_impedance_exponent must be nonnegative'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (moss_understory_litter_resistance_fraction < 0._r8 .or. &
             moss_understory_litter_resistance_fraction > 1._r8) then
           call endrun(msg=' ERROR: moss_understory_litter_resistance_fraction must be in [0,1]'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (moss_understory_light_half_saturation < 0._r8 .or. &
             moss_understory_light_half_saturation > 1250._r8) then
           call endrun(msg=' ERROR: moss_understory_light_half_saturation must be in [0,1250]'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (peat_lateral_ice_impedance_exponent < 0._r8) then
           call endrun(msg=' ERROR: peat_lateral_ice_impedance_exponent must be nonnegative'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (peat_partial_ice_liquid_kmax < 0._r8 .or. peat_partial_ice_liquid_kmax > 0.001_r8) then
           call endrun(msg=' ERROR: peat_partial_ice_liquid_kmax must be in [0,0.001] mm/s'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (peat_hydraulic_b_surface <= 0._r8 .or. &
             peat_hydraulic_b_max < peat_hydraulic_b_surface .or. &
             peat_hydraulic_sucsat_surface <= 0._r8 .or. &
             peat_hydraulic_sucsat_deep <= 0._r8) then
           call endrun(msg=' ERROR: invalid peat ELM organic retention endpoints'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (peat_hydraulic_hksat_min <= 0._r8 .or. &
             peat_hydraulic_hksat_min > 0.28_r8) then
           call endrun(msg=' ERROR: peat_hydraulic_hksat_min must be in (0,0.28] mm/s'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (peat_hydraulic_hksat_scale <= 0._r8 .or. &
             peat_drainage_decay_depth < 0._r8) then
           call endrun(msg=' ERROR: invalid peat hydraulic Ksat scale or drainage decay depth'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (peat_bog_deep_seepage_rate < 0._r8) then
           call endrun(msg=' ERROR: peat_bog_deep_seepage_rate must be nonnegative'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (peat_jules_sucsat_scale <= 0._r8 .or. peat_jules_b_scale <= 0._r8) then
           call endrun(msg=' ERROR: JULES-Peat retention scales must be positive'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (peat_connected_pore_fraction_max < 0._r8 .or. &
             peat_connected_pore_fraction_max > 1._r8 .or. &
             peat_connected_pore_density_cutoff <= peat_hydraulic_bulk_density_min .or. &
             peat_connected_pore_radius_ratio < 1._r8 .or. &
             peat_connected_pore_infiltration_scale <= 0._r8) then
           call endrun(msg=' ERROR: invalid connected peat pore parameters'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (peat_hydraulic_carbon_fraction <= 0._r8 .or. &
             peat_hydraulic_carbon_fraction > 1._r8 .or. &
             peat_hydraulic_particle_density <= 0._r8 .or. &
             peat_hydraulic_bulk_density_min <= 0._r8 .or. &
             peat_hydraulic_bulk_density_max <= peat_hydraulic_bulk_density_min .or. &
             peat_hydraulic_bulk_density_max >= peat_hydraulic_particle_density) then
           call endrun(msg=' ERROR: invalid JULES-Peat density conversion parameters'//&
                errMsg(__FILE__, __LINE__))
        end if
        if (peat_compaction_surface_density <= 0._r8 .or. &
             peat_compaction_deep_density < peat_compaction_surface_density .or. &
             peat_compaction_initial_acrotelm_depth <= 0._r8 .or. &
             peat_compaction_transition_width <= 0._r8 .or. &
             peat_compaction_zwt_running_mean_days <= 0._r8 .or. &
             peat_compaction_zwt_smoothing_years <= 0._r8 .or. &
             peat_compaction_growing_season_start_doy < 1._r8 .or. &
             peat_compaction_growing_season_end_doy > 366._r8 .or. &
             peat_compaction_growing_season_end_doy < &
                  peat_compaction_growing_season_start_doy .or. &
             peat_compaction_timescale_years <= 0._r8) then
           call endrun(msg=' ERROR: peat compaction densities must be positive, deep density '//&
                'must be at least surface density, and hydrologic depth/time settings must be valid'//&
                errMsg(__FILE__, __LINE__))
        end if

        !$acc update device(moss_capillary_max_demand_fraction)
        !$acc update device(moss_capillary_connectivity_timescale_days)
        !$acc update device(moss_water_layer_thickness)
        !$acc update device(moss_understory_height)
        !$acc update device(moss_water_saturated_suction)
        !$acc update device(moss_water_clapp_hornberger_b)
        !$acc update device(moss_water_hydraulic_conductivity_sat)
        !$acc update device(moss_water_conductivity_exponent)
        !$acc update device(moss_initial_carbon)
        !$acc update device(moss_carbon_fraction_dry_mass)
        !$acc update device(moss_water_initial_content)
        !$acc update device(moss_water_content_min)
        !$acc update device(moss_water_content_max)
        !$acc update device(moss_water_drainage_threshold)
        !$acc update device(moss_understory_litter_resistance_fraction)
        !$acc update device(moss_understory_light_half_saturation)
        !$acc update device(moss_water_substrate_rewetting_timescale_days)
        !$acc update device(moss_leaf_mr_dry_fraction)
        !$acc update device(moss_leaf_mr_full_water_content)
        !$acc update device(peat_compaction_surface_density)
        !$acc update device(peat_compaction_deep_density)
        !$acc update device(peat_compaction_initial_acrotelm_depth)
        !$acc update device(peat_compaction_transition_width)
        !$acc update device(peat_compaction_zwt_running_mean_days)
        !$acc update device(peat_compaction_zwt_smoothing_years)
        !$acc update device(peat_compaction_growing_season_start_doy)
        !$acc update device(peat_compaction_growing_season_end_doy)
        !$acc update device(peat_compaction_timescale_years)
        !$acc update device(soil_ice_impedance_exponent)
        !$acc update device(peat_lateral_ice_impedance_exponent)
        !$acc update device(peat_partial_ice_liquid_kmax)
        !$acc update device(peat_hydraulic_b_max)
        !$acc update device(peat_hydraulic_b_surface)
        !$acc update device(peat_hydraulic_sucsat_surface)
        !$acc update device(peat_hydraulic_sucsat_deep)
        !$acc update device(peat_hydraulic_hksat_min)
        !$acc update device(peat_hydraulic_hksat_scale)
        !$acc update device(peat_jules_sucsat_scale)
        !$acc update device(peat_jules_b_scale)
        !$acc update device(peat_connected_pore_fraction_max)
        !$acc update device(peat_connected_pore_density_cutoff)
        !$acc update device(peat_connected_pore_radius_ratio)
        !$acc update device(peat_connected_pore_infiltration_scale)
        !$acc update device(peat_drainage_decay_depth)
        !$acc update device(peat_bog_deep_seepage_rate)
        !$acc update device(peat_hydraulic_carbon_fraction)
        !$acc update device(peat_hydraulic_particle_density)
        !$acc update device(peat_hydraulic_bulk_density_min)
        !$acc update device(peat_hydraulic_bulk_density_max)

        if (masterproc) then
           write(iulog,*) 'Peatland parameters read from ELM parameter file:'
           write(iulog,*) '  moss_capillary_max_demand_fraction = ', moss_capillary_max_demand_fraction
           write(iulog,*) '  moss_capillary_connectivity_timescale_days = ', &
                moss_capillary_connectivity_timescale_days
           write(iulog,*) '  moss_water_layer_thickness (m) = ', moss_water_layer_thickness
           write(iulog,*) '  moss_understory_height (m) = ', moss_understory_height
           write(iulog,*) '  moss_water saturated suction (mm) = ', &
                moss_water_saturated_suction
           write(iulog,*) '  moss_water Clapp-Hornberger b = ', &
                moss_water_clapp_hornberger_b
           write(iulog,*) '  moss_water Ksat (mm/s) and exponent = ', &
                moss_water_hydraulic_conductivity_sat, moss_water_conductivity_exponent
           write(iulog,*) '  moss initial carbon (gC/m2) and C fraction of dry mass = ', &
                moss_initial_carbon, moss_carbon_fraction_dry_mass
           write(iulog,*) '  moss initial water content (gH2O/g dry mass) = ', &
                moss_water_initial_content
           write(iulog,*) '  moss physiological water-content range (gH2O/g dry mass) = ', &
                moss_water_content_min, moss_water_content_max
           write(iulog,*) '  moss drainage threshold (gH2O/g dry mass) = ', &
                moss_water_drainage_threshold
           write(iulog,*) '  moss understory dry-litter resistance fraction = ', &
                moss_understory_litter_resistance_fraction
           write(iulog,*) '  moss understory light half-saturation (umol photons/m2/s) = ', &
                moss_understory_light_half_saturation
           write(iulog,*) '  moss substrate-rewetting timescale (days) = ', &
                moss_water_substrate_rewetting_timescale_days
           write(iulog,*) '  peat_compaction_surface_density (kg C/m3) = ', peat_compaction_surface_density
           write(iulog,*) '  peat_compaction_deep_density (kg C/m3) = ', peat_compaction_deep_density
           write(iulog,*) '  peat_compaction_initial_acrotelm_depth (m) = ', &
                peat_compaction_initial_acrotelm_depth
           write(iulog,*) '  peat_compaction_transition_width (m) = ', peat_compaction_transition_width
           write(iulog,*) '  peat_compaction_zwt_running_mean_days = ', &
                peat_compaction_zwt_running_mean_days
           write(iulog,*) '  peat_compaction_zwt_smoothing_years = ', &
                peat_compaction_zwt_smoothing_years
           write(iulog,*) '  peat_compaction growing-season DOY range = ', &
                peat_compaction_growing_season_start_doy, &
                peat_compaction_growing_season_end_doy
           write(iulog,*) '  peat_compaction_timescale_years (yr) = ', peat_compaction_timescale_years
           write(iulog,*) '  soil_ice_impedance_exponent = ', soil_ice_impedance_exponent
           write(iulog,*) '  peat_lateral_ice_impedance_exponent = ', peat_lateral_ice_impedance_exponent
           write(iulog,*) '  peat_partial_ice_liquid_kmax (mm/s) = ', peat_partial_ice_liquid_kmax
           write(iulog,*) '  peat_hydraulic_b_max = ', peat_hydraulic_b_max
           write(iulog,*) '  peat_hydraulic_b_surface = ', peat_hydraulic_b_surface
           write(iulog,*) '  peat_hydraulic_sucsat surface/deep (mm) = ', &
                peat_hydraulic_sucsat_surface, peat_hydraulic_sucsat_deep
           write(iulog,*) '  peat_hydraulic_hksat_min (mm/s) = ', peat_hydraulic_hksat_min
           write(iulog,*) '  peat_jules_sucsat_scale = ', peat_jules_sucsat_scale
           write(iulog,*) '  peat_jules_b_scale = ', peat_jules_b_scale
           write(iulog,*) '  peat_hydraulic_carbon_fraction = ', peat_hydraulic_carbon_fraction
           write(iulog,*) '  peat_hydraulic_particle_density (kg/m3) = ', &
                peat_hydraulic_particle_density
           write(iulog,*) '  peat_hydraulic_bulk_density range (kg/m3) = ', &
                peat_hydraulic_bulk_density_min, peat_hydraulic_bulk_density_max
        end if
     end if

   end subroutine ParamsReadShared

end module SharedParamsMod
