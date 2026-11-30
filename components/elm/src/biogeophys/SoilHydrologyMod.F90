module SoilHydrologyMod

  !-----------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Calculate soil hydrology
  !
  use shr_kind_mod      , only : r8 => shr_kind_r8
  use shr_log_mod       , only : errMsg => shr_log_errMsg
  use decompMod         , only : bounds_type
  use elm_varctl        , only : iulog, use_vichydro, use_humhol, use_fen_bog_drainage, &
       use_lowest_topounit_ksat_drainage, &
       use_peatland_layered_lateral_flow
  use SharedParamsMod   , only : soil_ice_impedance_exponent, peat_lateral_ice_impedance_exponent, &
       peat_drainage_decay_depth, peat_bog_deep_seepage_rate
  use elm_varctl        , only : use_lnd_rof_two_way, lnd_rof_coupling_nstep
  use elm_varctl        , only : use_modified_infil, use_ocn_lnd_one_way
  use elm_varcon        , only : denh2o, denice, rpi, spval
  use EnergyFluxType    , only : energyflux_type
  use SoilHydrologyType , only : soilhydrology_type
  use SoilStateType     , only : soilstate_type
  use WaterfluxType     , only : waterflux_type
  use TopounitType      , only : top_pp
  use TopounitDataType  , only : top_ws
  use GridcellType      , only : grc_pp
  use LandunitType      , only : lun_pp
  use ColumnType        , only : col_pp
  use ColumnDataType    , only : col_es, col_ws, col_wf
  use VegetationType    , only : veg_pp
  use VegetationDataType, only : veg_wf
  use abortutils        , only : endrun

  !
  ! !PUBLIC TYPES:
  implicit none
  save
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: SurfaceRunoff        ! Calculate surface runoff
  public :: Infiltration         ! Calculate infiltration into surface soil layer
  public :: WaterTable           ! Calculate water table before imposing drainage
  public :: Drainage             ! Calculate subsurface drainage
  public :: DrainageVSFM         ! Calculate subsurface drainage for VSFM
  public :: DiagnosePeatPerchedWaterTable ! Read-only liquid table diagnostic for frozen peat
  public :: ELMVICMap
  !-----------------------------------------------------------------------

contains

  !-----------------------------------------------------------------------
  subroutine SurfaceRunoff (bounds, num_hydrologyc, filter_hydrologyc, &
       num_urbanc, filter_urbanc, soilhydrology_vars, soilstate_vars, dtime)
    !
    ! !DESCRIPTION:
    ! Calculate surface runoff
    !
    ! !USES:
      !$acc routine seq
    use elm_varcon      , only : denice, denh2o, wimp, pondmx_urban, frac_from_uphill
    use column_varcon   , only : icol_roof, icol_sunwall, icol_shadewall
    use column_varcon   , only : icol_road_imperv, icol_road_perv
    use elm_varpar      , only : nlevsoi, nlevgrnd, maxpatch_pft
    use elm_varpar      , only : nlayer, nlayert
    use elm_varctl      , only : use_var_soil_thick, use_IM2_hillslope_hydrology
    use pftvarcon       , only : humhol_ht
    use landunit_varcon , only : istsoil
    use SoilWaterMovementMod, only : zengdecker_2009_with_var_soil_thick
    !
    ! !ARGUMENTS:
    type(bounds_type)        , intent(in)    :: bounds
    integer                  , intent(in)    :: num_hydrologyc       ! number of column soil points in column filter
    integer                  , intent(in)    :: filter_hydrologyc(:) ! column filter for soil points
    integer                  , intent(in)    :: num_urbanc           ! number of column urban points in column filter
    integer                  , intent(in)    :: filter_urbanc(:)     ! column filter for urban points
    type(soilhydrology_type) , intent(inout) :: soilhydrology_vars
    type(soilstate_type)     , intent(in)    :: soilstate_vars
    real(r8), intent(in)  :: dtime
    !
    ! !LOCAL VARIABLES:
    integer  :: c,j,fc,g,l,t,i,tpair                       !indices
    integer  :: nlevbed                                    !# levels to bedrock
    real(r8) :: xs(bounds%begc:bounds%endc)                !excess soil water above urban ponding limit
    real(r8) :: vol_ice(bounds%begc:bounds%endc,1:nlevgrnd) !partial volume of ice lens in layer
    real(r8) :: fff(bounds%begc:bounds%endc)               !decay factor (m-1)
    real(r8) :: s1                                         !variable to calculate qinmax
    real(r8) :: su                                         !variable to calculate qinmax
    real(r8) :: v                                          !variable to calculate qinmax
    real(r8) :: qinmax                                     !maximum infiltration capacity (mm/s)
    real(r8) :: A(bounds%begc:bounds%endc)                 !fraction of the saturated area
    real(r8) :: ex(bounds%begc:bounds%endc)                !temporary variable (exponent)
    real(r8) :: humhol_ht_eff                              ! local hummock-hollow relief (m)
    real(r8) :: top_moist(bounds%begc:bounds%endc)         !temporary, soil moisture in top VIC layers
    real(r8) :: top_max_moist(bounds%begc:bounds%endc)     !temporary, maximum soil moisture in top VIC layers
    real(r8) :: top_ice(bounds%begc:bounds%endc)           !temporary, ice len in top VIC layers
    character(len=32) :: subname = 'SurfaceRunoff'         !subroutine name
    !-----------------------------------------------------------------------

    associate(                                                        &
         snl              =>    col_pp%snl                             , & ! Input:  [integer  (:)   ]  minus number of snow layers
         dz               =>    col_pp%dz                              , & ! Input:  [real(r8) (:,:) ]  layer depth (m)
         nlev2bed         =>    col_pp%nlevbed                         , & ! Input:  [integer  (:)   ]  number of layers to bedrock

         sucsat           =>    soilstate_vars%sucsat_col           , & ! Input:  [real(r8) (:,:) ]  minimum soil suction (mm)
         watsat           =>    soilstate_vars%watsat_col           , & ! Input:  [real(r8) (:,:) ]  volumetric soil water at saturation (porosity)
         wtfact           =>    soilstate_vars%wtfact_col           , & ! Input:  [real(r8) (:)   ]  maximum saturated fraction for a gridcell
         hksat            =>    soilstate_vars%hksat_col            , & ! Input:  [real(r8) (:,:) ]  hydraulic conductivity at saturation (mm H2O /s)
         bsw              =>    soilstate_vars%bsw_col              , & ! Input:  [real(r8) (:,:) ]  Clapp and Hornberger "b"

         h2osoi_ice       =>    col_ws%h2osoi_ice      , & ! Input:  [real(r8) (:,:) ]  ice lens (kg/m2)
         h2osoi_liq       =>    col_ws%h2osoi_liq      , & ! Output: [real(r8) (:,:) ]  liquid water (kg/m2)

         qflx_snow_h2osfc =>    col_wf%qflx_snow_h2osfc , & ! Input:  [real(r8) (:)   ]  snow falling on surface water (mm/s)
         qflx_floodc      =>    col_wf%qflx_floodc      , & ! Input:  [real(r8) (:)   ]  column flux of flood water from RTM
         qflx_evap_grnd   =>    col_wf%qflx_evap_grnd   , & ! Input:  [real(r8) (:)   ]  ground surface evaporation rate (mm H2O/s) [+]
         qflx_top_soil    =>    col_wf%qflx_top_soil    , & ! Output: [real(r8) (:)   ]  net water input into soil from top (mm/s)
         qflx_from_uphill =>    col_wf%qflx_from_uphill , & ! Output: [real(r8) (:)   ]  water received from uphill topounit (mm/s)
         qflx_surf        =>    col_wf%qflx_surf        , & ! Output: [real(r8) (:)   ]  surface runoff (mm H2O /s)
         qflx_irrig       =>    col_wf%qflx_irrig       , & ! Input:  [real(r8) (:)   ]  irrigation flux (mm H2O /s)
         irrig_rate       =>    veg_wf%irrig_rate       , & ! Input:  [real(r8) (:)   ]  current irrigation rate (applied if !n_irrig_steps_left > 0) [mm/s]

         zwt              =>    soilhydrology_vars%zwt_col          , & ! Input:  [real(r8) (:)   ]  water table depth (m)
         max_moist        =>    soilhydrology_vars%max_moist_col    , & ! Input:  [real(r8) (:,:) ]  maximum soil moisture (ice + liq, mm)
         frost_table      =>    soilhydrology_vars%frost_table_col  , & ! Input:  [real(r8) (:)   ]  frost table depth (m)
         zwt_perched      =>    soilhydrology_vars%zwt_perched_col  , & ! Input:  [real(r8) (:)   ]  perched water table depth (m)
         b_infil          =>    soilhydrology_vars%b_infil_col      , & ! Input:  [real(r8) (:)   ]  VIC b infiltration parameter
         moist            =>    soilhydrology_vars%moist_col        , & ! Input:  [real(r8) (:,:) ]  soil moisture in each VIC layers (liq, mm)
         hkdepth          =>    soilhydrology_vars%hkdepth_col      , & ! Input:  [real(r8) (:)   ]  decay factor (m)
         fover            =>    soilhydrology_vars%fover            , & ! Input:  [real(r8) (:)   ]  decay factor for saturation fraction (m)
         origflag         =>    soilhydrology_vars%origflag         , & ! Input:  logical
         fcov             =>    soilhydrology_vars%fcov_col         , & ! Output: [real(r8) (:)   ]  fractional impermeable area
         fsat             =>    soilhydrology_vars%fsat_col         , & ! Output: [real(r8) (:)   ]  fractional area with water table at surface
         fracice          =>    soilhydrology_vars%fracice_col      , & ! Output: [real(r8) (:,:) ]  fractional impermeability (-)
         icefrac          =>    soilhydrology_vars%icefrac_col      , & ! Output: [real(r8) (:,:) ]
         ice              =>    soilhydrology_vars%ice_col          , & ! Output: [real(r8) (:,:) ]  ice len in each VIC layers(ice, mm)
         max_infil        =>    soilhydrology_vars%max_infil_col    , & ! Output: [real(r8) (:)   ]  maximum infiltration capacity in VIC (mm)
         i_0              =>    soilhydrology_vars%i_0_col            & ! Output: [real(r8) (:)   ]  column average soil moisture in top VIC layers (mm)
         )

      ! Get time step

      do fc = 1, num_hydrologyc
         c = filter_hydrologyc(fc)
         nlevbed = nlev2bed(c)
         do j = 1,nlevbed

            ! Porosity of soil, partial volume of ice and liquid, fraction of ice in each layer,
            ! fractional impermeability

            vol_ice(c,j) = min(watsat(c,j), h2osoi_ice(c,j)/(dz(c,j)*denice))
            if (origflag == 1) then
               icefrac(c,j) = min(1._r8,h2osoi_ice(c,j)/(h2osoi_ice(c,j)+h2osoi_liq(c,j)))
            else
               icefrac(c,j) = min(1._r8,vol_ice(c,j)/watsat(c,j))
            endif

            fracice(c,j) = max(0._r8,exp(-3._r8*(1._r8-icefrac(c,j)))- exp(-3._r8))/(1.0_r8-exp(-3._r8))
         end do
      end do

      ! Saturated fraction

      do fc = 1, num_hydrologyc
         c = filter_hydrologyc(fc)
         g = col_pp%gridcell(c)
         t = col_pp%topounit(c)
         humhol_ht_eff = humhol_ht
         if (use_humhol .and. top_pp%is_bog(t) .and. top_pp%peat_depth(t) > 0._r8) then
            do tpair = grc_pp%topi(g), grc_pp%topf(g)
               if (tpair /= t .and. top_pp%active(tpair) .and. top_pp%is_bog(tpair) .and. &
                    top_pp%peat_depth(tpair) > 0._r8) then
                  humhol_ht_eff = abs(top_pp%elevation(tpair) - top_pp%elevation(t))
                  exit
               end if
            end do
            if (humhol_ht_eff <= 0._r8) humhol_ht_eff = humhol_ht
         end if
         fff(c) = fover(g)
         if (zengdecker_2009_with_var_soil_thick) then
            nlevbed = nlev2bed(c)
            fff(c) = 0.5_r8 * col_pp%zi(c,nlevsoi) / min(col_pp%zi(c,nlevbed), col_pp%zi(c,nlevsoi))
         end if
         if (use_vichydro) then
            top_moist(c) = 0._r8
            top_ice(c) = 0._r8
            top_max_moist(c) = 0._r8
            do j = 1, nlayer - 1
               top_ice(c) = top_ice(c) + ice(c,j)
               top_moist(c) =  top_moist(c) + moist(c,j) + ice(c,j)
               top_max_moist(c) = top_max_moist(c) + max_moist(c,j)
            end do
            if(top_moist(c)> top_max_moist(c)) top_moist(c)= top_max_moist(c)
            top_ice(c)     = max(0._r8,top_ice(c))
            max_infil(c)   = (1._r8+b_infil(c)) * top_max_moist(c)
            ex(c)          = b_infil(c) / (1._r8 + b_infil(c))
            A(c)           = 1._r8 - (1._r8 - top_moist(c) / top_max_moist(c))**ex(c)
            i_0(c)         = max_infil(c) * (1._r8 - (1._r8 - A(c))**(1._r8/b_infil(c)))
            fsat(c)        = A(c)  !for output
         else
            fsat(c) = wtfact(c) * exp(-0.5_r8*fff(c)*zwt(c))
         end if
         if (use_humhol .and. top_pp%peat_depth(t) > 0._r8) then
            fsat(c) = exp(-3._r8*zwt(c)/humhol_ht_eff)
         end if

         ! use perched water table to determine fsat (if present)
         if ( frost_table(c) > zwt(c)) then
            if (use_vichydro) then
               fsat(c) =  A(c)
            else
               fsat(c) = wtfact(c) * exp(-0.5_r8*fff(c)*zwt(c))
            end if
            if (use_humhol .and. top_pp%peat_depth(t) > 0._r8) then
               fsat(c) = exp(-3._r8*zwt(c)/humhol_ht_eff)
            end if
         else
            if ( frost_table(c) > zwt_perched(c)) then
               fsat(c) = wtfact(c) * exp(-0.5_r8*fff(c)*zwt_perched(c))!*( frost_table(c) - zwt_perched(c))/4.0
            endif
            if (use_humhol .and. top_pp%peat_depth(t) > 0._r8) then
               fsat(c) = exp(-3._r8*zwt(c)/humhol_ht_eff)
            end if
         endif
         ! A resolved fen or bog topounit has no unresolved horizontal
         ! topography. Use only a narrow top-layer transition in effective
         ! saturation to smooth infiltration as the water table reaches the
         ! surface; surface ponding is represented separately by H2OSFC.
         if (use_humhol .and. top_pp%peat_depth(t) > 0._r8) then
            fsat(c) = max(0._r8,min(1._r8,1._r8-zwt(c)/col_pp%zi(c,1)))
         endif
         if (origflag == 1) then
            if (use_vichydro) then
#ifndef _OPENACC
               call endrun(msg="VICHYDRO is not available for origflag=1"//errmsg(__FILE__, __LINE__))
#endif
            else
               fcov(c) = (1._r8 - fracice(c,1)) * fsat(c) + fracice(c,1)
            end if
         else
            fcov(c) = fsat(c)
         endif
      end do

      do fc = 1, num_hydrologyc
         c = filter_hydrologyc(fc)
         l = col_pp%landunit(c)
         g = col_pp%gridcell(c)
         t = col_pp%topounit(c)
         ! no qflx_surf in polygonal ground
         if (lun_pp%ispolygon(l)) then
            qflx_surf(c) = 0._r8
         else if (use_humhol .and. top_pp%peat_depth(t) > 0._r8 .and. &
              grc_pp%ntopounits(g) > 1 .and. &
              (top_pp%topo_grc_ind(t) == 1 .or. top_pp%topo_grc_ind(t) == 2)) then
            ! Fen/lagg and hollow retain fast runoff as surface water;
            ! this peatland behavior is independent of the legacy origflag.
            qflx_surf(c) = 0._r8
         else if (origflag == 1) then
            ! Legacy formulation uses the ice-adjusted impermeable fraction.
            qflx_surf(c) = fcov(c) * qflx_top_soil(c)
         else
            ! Modern ELM sends saturation-excess runoff directly to streams.
            qflx_surf(c) = fsat(c) * qflx_top_soil(c)
         endif
      end do

      ! Determine water in excess of ponding limit for urban roof and impervious road.
      ! Excess goes to surface runoff. No surface runoff for sunwall and shadewall.

      do fc = 1, num_urbanc
         c = filter_urbanc(fc)
         if (col_pp%itype(c) == icol_roof .or. col_pp%itype(c) == icol_road_imperv) then

            ! If there are snow layers then all qflx_top_soil goes to surface runoff
            if (snl(c) < 0) then
               qflx_surf(c) = max(0._r8,qflx_top_soil(c))
            else
               xs(c) = max(0._r8, &
                    h2osoi_liq(c,1)/dtime + qflx_top_soil(c) - qflx_evap_grnd(c) - &
                    pondmx_urban/dtime)
               if (xs(c) > 0.) then
                  h2osoi_liq(c,1) = pondmx_urban
               else
                  h2osoi_liq(c,1) = max(0._r8,h2osoi_liq(c,1)+ &
                       (qflx_top_soil(c)-qflx_evap_grnd(c))*dtime)
               end if
               qflx_surf(c) = xs(c)
            end if
         else if (col_pp%itype(c) == icol_sunwall .or. col_pp%itype(c) == icol_shadewall) then
            qflx_surf(c) = 0._r8
         end if
         ! send flood water flux to runoff for all urban columns
         qflx_surf(c) = qflx_surf(c)  + qflx_floodc(c)

      end do

      ! remove stormflow and snow on h2osfc from qflx_top_soil
      do fc = 1, num_hydrologyc
         c = filter_hydrologyc(fc)
         t = col_pp%topounit(c)
         ! add flood water flux to qflx_top_soil
         qflx_top_soil(c) = qflx_top_soil(c) + qflx_snow_h2osfc(c) + qflx_floodc(c)
      end do

      ! when using the subgrid hillslope lateral flow mechanism (IM2 from NGEE Arctic):
      ! 1. calculate fraction of topounit flow that goes to each column
      ! 2. Calculate the weighted flux from uphill (qflx_from_uphill) and add to qflx_top_soil 
      if (use_IM2_hillslope_hydrology .or. use_humhol) then
         ! calculate the sum of column weights on each topounit for columns in the hydrologyc filter
         ! This will be the istsoil, istcrop, and icol_road_perv subset of urban columns
         ! First zero the topounit sum of weights. This zeros some multiple times, but no harm done.
         do fc = 1, num_hydrologyc
            c = filter_hydrologyc(fc)
            t = col_pp%topounit(c)
            top_pp%uphill_wt(t) = 0._r8
         end do
         ! Next sum the relevant column weights
         do fc = 1, num_hydrologyc
            c = filter_hydrologyc(fc)
            t = col_pp%topounit(c)
            top_pp%uphill_wt(t) = top_pp%uphill_wt(t) + col_pp%wttopounit(c)
         end do

         ! flow from uphill topounit goes to top of soil for soil, crop, and pervious road columns
         do fc = 1, num_hydrologyc
            c = filter_hydrologyc(fc)
            t = col_pp%topounit(c)
            if (top_pp%uphill_wt(t) > 0._r8) then
               if (use_humhol .and. top_pp%peat_depth(t) > 0._r8) then
                  qflx_from_uphill(c) = (col_pp%wttopounit(c)/top_pp%uphill_wt(t)) * top_ws%from_uphill(t) / dtime
               else
                  qflx_from_uphill(c) = (col_pp%wttopounit(c)/top_pp%uphill_wt(t)) * &
                       (frac_from_uphill * top_ws%from_uphill(t)) / dtime
               end if
               qflx_top_soil(c) = qflx_top_soil(c) + qflx_from_uphill(c)
            else
               qflx_from_uphill(c) = 0._r8
            end if
         end do
      endif

    end associate

   end subroutine SurfaceRunoff

   !-----------------------------------------------------------------------
   subroutine Infiltration(bounds, num_hydrologyc, filter_hydrologyc, num_urbanc, filter_urbanc, &
        atm2lnd_vars, ocn2lnd_vars, lnd2atm_vars, energyflux_vars, soilhydrology_vars, soilstate_vars, dtime)
     !
     ! !DESCRIPTION:
     ! Calculate infiltration into surface soil layer (minus the evaporation)
     !
     ! !USES:
      !$acc routine seq
     use shr_const_mod    , only : shr_const_pi
     use elm_varpar       , only : nlayer, nlayert
     use elm_varpar       , only : nlevsoi, nlevgrnd
     use elm_varcon       , only : denh2o, denice, roverg, wimp, mu, tfrz
     use elm_varcon       , only : pondmx, watmin
     use column_varcon    , only : icol_roof, icol_road_imperv, icol_sunwall, icol_shadewall, icol_road_perv
     use landunit_varcon  , only : istsoil, istcrop, ilowcenpoly, iflatcenpoly, ihighcenpoly
     use elm_time_manager , only : get_step_size, get_nstep
     use pftvarcon        , only : qflx_h2osfc_surfrate, peatland_fen_outlet_depth
     use atm2lndType      , only : atm2lnd_type ! land river two way coupling
     use ocn2lndType      , only : ocn2lnd_type
     use lnd2atmType      , only : lnd2atm_type
     use subgridAveMod    , only : c2g
     !
     ! !ARGUMENTS:
     type(bounds_type)        , intent(in)    :: bounds
     integer                  , intent(in)    :: num_hydrologyc       ! number of column soil points in column filter
     integer                  , intent(in)    :: filter_hydrologyc(:) ! column filter for soil points
     integer                  , intent(in)    :: num_urbanc           ! number of column urban points in column filter
     integer                  , intent(in)    :: filter_urbanc(:)     ! column filter for urban points
     type(atm2lnd_type)       , intent(in)    :: atm2lnd_vars         ! land river two way coupling
     type(ocn2lnd_type)       , intent(in)    :: ocn2lnd_vars         ! ocean land one way coupling
     type(lnd2atm_type)       , intent(in)    :: lnd2atm_vars 
     type(energyflux_type)    , intent(in)    :: energyflux_vars
     type(soilhydrology_type) , intent(inout) :: soilhydrology_vars
     type(soilstate_type)     , intent(inout) :: soilstate_vars
     real(r8), intent(in)  :: dtime
     !
     ! !LOCAL VARIABLES:
     integer  :: c,j,l,fc,g,t,topi,topf,t_ref               ! indices
     integer  :: nlevbed                                    !# levels to bedrock
     real(r8) :: s1,su,v                                    ! variable to calculate qinmax
     real(r8) :: qinmax                                     ! maximum infiltration capacity (mm/s)
     real(r8) :: vol_ice(bounds%begc:bounds%endc,1:nlevgrnd) ! partial volume of ice lens in layer
     real(r8) :: alpha_evap(bounds%begc:bounds%endc)        ! fraction of total evap from h2osfc
     real(r8) :: qflx_evap(bounds%begc:bounds%endc)         ! local evaporation array
     real(r8) :: qflx_h2osfc_drain(bounds%begc:bounds%endc) ! bottom drainage from h2osfc
     real(r8) :: qflx_in_h2osfc(bounds%begc:bounds%endc)    ! surface input to h2osfc
     real(r8) :: qflx_in_soil(bounds%begc:bounds%endc)      ! surface input to soil
     real(r8) :: qflx_infl_excess(bounds%begc:bounds%endc)  ! infiltration excess runoff -> h2osfc
     real(r8) :: frac_infclust                              ! fraction of submerged area that is connected
     real(r8) :: fsno                                       ! copy of frac_sno
     real(r8) :: k_wet                                      ! linear reservoir coefficient for h2osfc
     real(r8) :: fac                                        ! soil wetness of surface layer
     real(r8) :: psit                                       ! negative potential of soil
     real(r8) :: hr                                         ! relative humidity
     real(r8) :: wx                                         ! partial volume of ice and water of surface layer
     real(r8) :: z_avg
     real(r8) :: rho_avg
     real(r8) :: fmelt
     real(r8) :: f_sno
     real(r8) :: imped
     real(r8) :: d
     real(r8) :: h2osoi_vol
     real(r8) :: basis                                      ! temporary, variable soil moisture holding capacity
     real(r8) :: vdep                                       ! temporary, ice wedge polygon volumetric depression depth (m)
     real(r8) :: phi_eff                                    ! temporary, polygonal ground effective subsidence (maxes out at 0.4) (m)
     real(r8) :: swc                                        ! temporary, polygonal surface water content in m
     ! in top VIC layers for runoff calculation
     real(r8) :: rsurf_vic                                  ! temp VIC surface runoff
     real(r8) :: top_moist(bounds%begc:bounds%endc)         ! temporary, soil moisture in top VIC layers
     real(r8) :: top_max_moist(bounds%begc:bounds%endc)     ! temporary, maximum soil moisture in top VIC layers
     real(r8) :: top_ice(bounds%begc:bounds%endc)           ! temporary, ice len in top VIC layers
     real(r8) :: top_icefrac                                ! temporary, ice fraction in top VIC layers
     real(r8) :: h2osoi_left_vol1                           ! temporary, available volume in the first soil layer
     real(r8) :: pc                                         ! temporary, threhold for surface water storage to outflow
     real(r8) :: infil_ice_imped(1:3)                       ! frozen-soil impedance in infiltration layers
     real(r8) :: h2osfc_runoff_depth                        ! ponded water available for peat runoff (mm)
     integer  :: jwt(bounds%begc:bounds%endc)               ! layer immediately above the water table
     integer  :: natveg_col_top(bounds%begt:bounds%endt)    ! natural vegetation column for each topounit
     real(r8) :: dzmm(bounds%begc:bounds%endc,1:nlevgrnd)   ! layer thickness (mm)
     real(r8) :: ka_col(bounds%begc:bounds%endc)            ! column lateral hydraulic conductivity (mm/s)
     real(r8) :: head_depth_col(bounds%begc:bounds%endc)    ! water-surface depth below local ground (m)
     real(r8) :: ka_top(bounds%begt:bounds%endt)            ! topounit lateral hydraulic conductivity (mm/s)
     real(r8) :: head_depth_top(bounds%begt:bounds%endt)    ! topounit water-surface depth (m)
     real(r8) :: sy_top(bounds%begt:bounds%endt)            ! topounit effective specific yield (-)
     real(r8) :: qflx_lat_top(bounds%begt:bounds%endt)      ! requested lateral exchange (mm/s)
     real(r8) :: s_node                                    ! relative saturation used for conductivity
     real(r8) :: ka_ref, ka_src                            ! pair hydraulic conductivities (mm/s)
     real(r8) :: unfrozen_dzmm                            ! unfrozen saturated thickness (mm)
     real(r8) :: head_diff                                 ! hydraulic-head difference (m)
     real(r8) :: flux_pair                                 ! unscaled pair flux (mm/s)
     real(r8) :: scale_ref, scale_src                      ! pair area scaling factors (-)
     real(r8) :: cfl_denom, max_flux                       ! explicit head-response limiter terms
     logical  :: surface_aquifer_connected                 ! ponded water is connected to the main water table
     real(r8), parameter :: lateral_head_relax_frac = 0.25_r8
     real(r8), parameter :: humhol_frozen_infil_min_imped = 0.05_r8
     !-----------------------------------------------------------------------

     associate(                                                    &
          snl                  =>    col_pp%snl                  , & ! Input:  [integer  (:)   ]  minus number of snow layers
          dz                   =>    col_pp%dz                   , & ! Input:  [real(r8) (:,:) ]  layer depth (m)
          zi                   =>    col_pp%zi                   , & ! Input:  [real(r8) (:,:) ]  layer interface depth (m)
          nlev2bed             =>    col_pp%nlevbed              , & ! Input:  [integer  (:)   ]  number of layers to bedrock
          cgridcell            =>    col_pp%gridcell             , & ! Input:  [integer  (:)   ]  column's gridcell    
          wtgcell              =>    col_pp%wtgcell              , & ! Input:  [real(r8) (:)   ]  weight (relative to gridcell)
          meangradz            =>    col_pp%meangradz            , & ! Input:  [real(r8) (:)   ]  mean topographic gradient at the column level (unitless)

          t_soisno             =>    col_es%t_soisno             , & ! Input:  [real(r8) (:,:) ]  soil temperature (Kelvin)

          frac_h2osfc          =>    col_ws%frac_h2osfc          , & ! Input:  [real(r8) (:)   ]  fraction of ground covered by surface water (0 to 1)
          frac_h2osfc_act      =>    col_ws%frac_h2osfc_act      , & ! Input:  [real(r8) (:)   ]  fraction of ground covered by surface water (0 to 1) without adjustment from snow fraction
          frac_sno             =>    col_ws%frac_sno_eff         , & ! Input:  [real(r8) (:)   ]  fraction of ground covered by snow (0 to 1)
          h2osoi_ice           =>    col_ws%h2osoi_ice           , & ! Input:  [real(r8) (:,:) ]  ice lens (kg/m2)
          h2osoi_liq           =>    col_ws%h2osoi_liq           , & ! Input:  [real(r8) (:,:) ]  liquid water (kg/m2)
          h2osno               =>    col_ws%h2osno               , & ! Input:  [real(r8) (:)   ]  snow water (mm H2O)
          snow_depth           =>    col_ws%snow_depth           , & ! Input:  [real(r8) (:)   ]  snow height (m)
          h2osfc               =>    col_ws%h2osfc               , & ! Output: [real(r8) (:)   ]  surface water (mm)
          h2orof               =>    col_ws%h2orof               , & ! Output:  [real(r8) (:)   ]  floodplain inudntion volume (mm)
          frac_h2orof          =>    col_ws%frac_h2orof          , & ! Output:  [real(r8) (:)   ]  floodplain inudntion fraction (-)
          frac_h2oocn          =>    col_ws%frac_h2oocn          , & ! Output: [real(r8) (:)   ]  coastal inudntion fraction (-)
          iwp_microrel         =>    col_ws%iwp_microrel         , & ! Input:  [real(r8) (:)   ]  ice wedge polygon microtopographic relief (m)
          iwp_exclvol          =>    col_ws%iwp_exclvol          , & ! Input:  [real(r8) (:)   ]  ice wedge polygon excluded volume (m)
          iwp_ddep             =>    col_ws%iwp_ddep             , & ! Input:  [real(r8) (:)   ]  ice wedge polygon depression depth (m)
          iwp_subsidence       =>    col_ws%iwp_subsidence       , & ! Input:  [real(r8) (:)   ]  ice wedge polygon ground subsidence (m)

          qflx_ev_soil         =>    col_wf%qflx_ev_soil         , & ! Input:  [real(r8) (:)   ]  evaporation flux from soil (W/m**2) [+ to atm]
          qflx_evap_soi        =>    col_wf%qflx_evap_soi        , & ! Input:  [real(r8) (:)   ]  ground surface evaporation rate (mm H2O/s) [+]
          qflx_evap_grnd       =>    col_wf%qflx_evap_grnd       , & ! Input:  [real(r8) (:)   ]  ground surface evaporation rate (mm H2O/s) [+]
          qflx_top_soil        =>    col_wf%qflx_top_soil        , & ! Input:  [real(r8) (:)   ]  net water input into soil from top (mm/s)
          qflx_ev_h2osfc       =>    col_wf%qflx_ev_h2osfc       , & ! Input:  [real(r8) (:)   ]  evaporation flux from h2osfc (W/m**2) [+ to atm]
          qflx_surf            =>    col_wf%qflx_surf            , & ! Output: [real(r8) (:)   ]  surface runoff (mm H2O /s)
          qflx_h2osfc_surf     =>    col_wf%qflx_h2osfc_surf     , & ! Output: [real(r8) (:)   ]  surface water runoff (mm/s)
          qflx_infl            =>    col_wf%qflx_infl            , & ! Output: [real(r8) (:)   ] infiltration (mm H2O /s)
          qflx_gross_infl_soil =>    col_wf%qflx_gross_infl_soil , & ! Output: [real(r8) (:)] gross infiltration (mm H2O/s)
          qflx_gross_evap_soil =>    col_wf%qflx_gross_evap_soil , & ! Output: [real(r8) (:)] gross evaporation (mm H2O/s)
          qflx_h2orof_drain    =>    col_wf%qflx_h2orof_drain    , & ! Output: [real(r8) (:)] drainange from floodplain inundation volume (mm H2O/s) 
          qflx_h2oocn_drain    =>    col_wf%qflx_h2oocn_drain    , & ! Output: [real(r8) (:)] drainange from coastal inundation volume (mm H2O/s) 
          qflx_lat_aqu         =>    col_wf%qflx_lat_aqu         , & ! Output: [real(r8) (:)] lateral aquifer exchange (mm H2O/s)

          smpmin               =>    soilstate_vars%smpmin_col               , & ! Input:  [real(r8) (:)   ]  restriction for min of soil potential (mm)
          sucsat               =>    soilstate_vars%sucsat_col               , & ! Input:  [real(r8) (:,:) ]  minimum soil suction (mm)
          watsat               =>    soilstate_vars%watsat_col               , & ! Input:  [real(r8) (:,:) ]  volumetric soil water at saturation (porosity)
          bsw                  =>    soilstate_vars%bsw_col                  , & ! Input:  [real(r8) (:,:) ]  Clapp and Hornberger "b"
          hksat                =>    soilstate_vars%hksat_col                , & ! Input:  [real(r8) (:,:) ]  hydraulic conductivity at saturation (mm H2O /s)
          eff_porosity         =>    soilstate_vars%eff_porosity_col         , & ! Output: [real(r8) (:,:) ]  effective porosity = porosity - vol_ice

          h2osfc_thresh        =>    soilhydrology_vars%h2osfc_thresh_col    , & ! Input:  [real(r8) (:)   ]  level at which h2osfc "percolates"
          zwt                  =>    soilhydrology_vars%zwt_col              , & ! Input:  [real(r8) (:)   ]  water table depth (m)
          zwt_perched          =>    soilhydrology_vars%zwt_perched_col      , & ! Input:  [real(r8) (:)   ]  perched water table depth (m)
          fcov                 =>    soilhydrology_vars%fcov_col             , & ! Input:  [real(r8) (:)   ]  fractional area with water table at surface
          b_infil              =>    soilhydrology_vars%b_infil_col          , & ! Input:  [real(r8) (:)   ]  VIC b infiltration parameter
          frost_table          =>    soilhydrology_vars%frost_table_col      , & ! Input:  [real(r8) (:)   ]  frost table depth (m)
          fsat                 =>    soilhydrology_vars%fsat_col             , & ! Input:  [real(r8) (:)   ]  fractional area with water table at surface
          moist                =>    soilhydrology_vars%moist_col            , & ! Input:  [real(r8) (:,:) ]  soil moisture in each VIC layers (liq, mm)
          max_moist            =>    soilhydrology_vars%max_moist_col        , & ! Input:  [real(r8) (:,:) ]  maximum soil moisture (ice + liq, mm)
          max_infil            =>    soilhydrology_vars%max_infil_col        , & ! Input:  [real(r8) (:)   ]  maximum infiltration capacity in VIC (mm)
          ice                  =>    soilhydrology_vars%ice_col              , & ! Input:  [real(r8) (:,:) ]  ice len in each VIC layers(ice, mm)
          i_0                  =>    soilhydrology_vars%i_0_col              , & ! Input:  [real(r8) (:)   ]  column average soil moisture in top VIC layers (mm)
          h2osfcflag           =>    soilhydrology_vars%h2osfcflag           , & ! Input:  logical
          pc_grid              =>    soilhydrology_vars%pc                   , & ! Input:  [real(r8) (:)   ]  threshold for outflow from surface water storage
          icefrac              =>    soilhydrology_vars%icefrac_col            & ! Output: [real(r8) (:,:) ]  fraction of ice
              )


       ! Infiltration into surface soil layer (minus the evaporation)
       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          nlevbed = nlev2bed(c)
          do j = 1,nlevbed
             ! Porosity of soil, partial volume of ice and liquid
             vol_ice(c,j) = min(watsat(c,j), h2osoi_ice(c,j)/(dz(c,j)*denice))
             eff_porosity(c,j) = max(0.01_r8,watsat(c,j)-vol_ice(c,j))
             icefrac(c,j) = min(1._r8,vol_ice(c,j)/watsat(c,j))
          end do
       end do

       do fc = 1, num_hydrologyc
          c  = filter_hydrologyc(fc)
          g  = cgridcell(c)
          l = col_pp%landunit(c)
          t = col_pp%topounit(c)
          pc = pc_grid(g)
          
          ! partition moisture fluxes between soil and h2osfc
          if (col_pp%is_soil(c) .or. col_pp%is_crop(c)) then

             ! explicitly use frac_sno=0 if snl=0
             if (snl(c) >= 0) then
                fsno=0._r8
                ! if no snow layers, sublimation is removed from h2osoi_ice in drainage
                qflx_evap(c)=qflx_evap_grnd(c)
             else
                fsno=frac_sno(c)
                qflx_evap(c)=qflx_ev_soil(c)
             endif

             !0. partition grid-level floodplain/coastal inundation volume and fraction to each column
             if (use_lnd_rof_two_way) then
                if (mod(get_nstep(),lnd_rof_coupling_nstep) == 1 .or. get_nstep() <= 1 .or. lnd_rof_coupling_nstep == 1) then
                   h2orof(c)      = atm2lnd_vars%h2orof_grc(g) * wtgcell(c)
                   frac_h2orof(c) = atm2lnd_vars%frac_h2orof_grc(g) * wtgcell(c)
                endif
                ! TODO: add inundfrac from ocean 
                if ( frac_h2orof(c) > 1.0_r8 - fsno - frac_h2osfc(c) ) then
                  frac_h2orof(c) = 1.0_r8 - fsno - frac_h2osfc(c)
                endif
             endif

             if (use_ocn_lnd_one_way) then
                frac_h2oocn(c) = ocn2lnd_vars%frac_h2oocn_grc(g) * wtgcell(c)
                if ( frac_h2oocn(c) > 1.0_r8 - fsno - frac_h2osfc(c) ) then
                  frac_h2oocn(c) = 1.0_r8 - fsno - frac_h2osfc(c)
                endif
             endif

             !1. partition surface inputs between soil and h2osfc
             qflx_in_soil(c) = (1._r8 - frac_h2osfc(c)) * (qflx_top_soil(c)  - qflx_surf(c))
             qflx_in_h2osfc(c) = frac_h2osfc(c) * (qflx_top_soil(c)  - qflx_surf(c))
             qflx_gross_infl_soil(c) = (1._r8 - frac_h2osfc(c)) * (qflx_top_soil(c)  - qflx_surf(c))

             !2. remove evaporation (snow treated in SnowHydrology)
             qflx_in_soil(c) = qflx_in_soil(c) - (1.0_r8 - fsno - frac_h2osfc(c))*qflx_evap(c)
             qflx_in_h2osfc(c) = qflx_in_h2osfc(c) - frac_h2osfc(c) * qflx_ev_h2osfc(c)

             if (qflx_evap(c)>0._r8) then
                qflx_gross_evap_soil(c) = (1.0_r8 - fsno - frac_h2osfc(c))*qflx_evap(c)
             else
                qflx_gross_evap_soil(c) = 0._r8
                qflx_gross_infl_soil(c) = qflx_gross_infl_soil(c)-(1.0_r8 - fsno - frac_h2osfc(c))*qflx_evap(c)
             endif

             !3. determine maximum infiltration rate
             if (use_vichydro) then
                top_moist(c)= 0._r8
                top_ice(c)=0._r8
                top_max_moist(c)= 0._r8
                do j = 1, nlayer - 1
                   top_ice(c) = top_ice(c) + ice(c,j)
                   top_moist(c) =  top_moist(c) + moist(c,j) + ice(c,j)
                   top_max_moist(c) = top_max_moist(c) + max_moist(c,j)
                end do
                top_icefrac = min(1._r8,top_ice(c)/top_max_moist(c))
                if(qflx_in_soil(c) <= 0._r8) then
                   rsurf_vic = 0._r8
                else if(max_infil(c) <= 0._r8) then
                   rsurf_vic = qflx_in_soil(c)
                else if((i_0(c) + qflx_in_soil(c)*dtime) > max_infil(c)) then             !(Eq.(3a) Wood et al. 1992)
                   rsurf_vic = (qflx_in_soil(c)*dtime - top_max_moist(c) + top_moist(c))/dtime
                else                                                                      !(Eq.(3b) Wood et al. 1992)
                   basis = 1._r8 - (i_0(c) + qflx_in_soil(c)*dtime)/max_infil(c)
                   rsurf_vic = (qflx_in_soil(c)*dtime - top_max_moist(c) + top_moist(c)    &
                        + top_max_moist(c) * basis**(1._r8 + b_infil(c)))/dtime
                end if
                rsurf_vic = min(qflx_in_soil(c), rsurf_vic)
                qinmax = (1._r8 - fsat(c)) * &
                     10._r8**(-soil_ice_impedance_exponent*top_icefrac) * &
                     (qflx_in_soil(c) - rsurf_vic)
             else
                infil_ice_imped(1:3) = &
                     10._r8**(-soil_ice_impedance_exponent*icefrac(c,1:3))
                if (use_humhol .and. top_pp%peat_depth(t) > 0._r8) then
                   infil_ice_imped(1:3) = max(infil_ice_imped(1:3), humhol_frozen_infil_min_imped)
                end if
                if ( use_modified_infil ) then
                  qinmax=minval(infil_ice_imped(1:3)*hksat(c,1:3))
                else
                  qinmax=(1._r8 - fsat(c)) * minval(infil_ice_imped(1:3)*hksat(c,1:3))
                end if
             end if
             
             if ( use_modified_infil ) then
                ! Assume frac_h2osfc occurs on fsat
                if ( frac_h2osfc(c) >= fsat(c) ) then
                   qflx_infl_excess(c) = max(0._r8,qflx_in_soil(c) -  (1.0_r8 - frac_h2osfc(c))*qinmax)
                else
                   qflx_infl_excess(c) = max(0._r8,qflx_in_soil(c) -  (1.0_r8 - fsat(c))*qinmax)
                end if
             else
                qflx_infl_excess(c) = max(0._r8,qflx_in_soil(c) -  (1.0_r8 - frac_h2osfc(c))*qinmax)
             end if
             
             if (use_lnd_rof_two_way) then
                qflx_infl_excess(c) = max(0._r8,qflx_in_soil(c) -  (1.0_r8 - frac_h2osfc(c) - frac_h2orof(c))*qinmax)
             elseif (use_ocn_lnd_one_way) then
                qflx_infl_excess(c) = max(0._r8,qflx_in_soil(c) -  (1.0_r8 - frac_h2osfc(c) - frac_h2oocn(c))*qinmax)
             else
                qflx_infl_excess(c) = max(0._r8,qflx_in_soil(c) -  (1.0_r8 - frac_h2osfc(c))*qinmax)
             endif

             !4. soil infiltration and h2osfc "run-on"
             qflx_infl(c) = qflx_in_soil(c) - qflx_infl_excess(c)
             qflx_in_h2osfc(c) =  qflx_in_h2osfc(c) + qflx_infl_excess(c)
             qflx_gross_infl_soil(c) = qflx_gross_infl_soil(c)- qflx_infl_excess(c)

             !5. surface runoff from h2osfc
             if (h2osfcflag==1) then
                ! calculate runoff from h2osfc  -------------------------------------
                if (use_modified_infil) then
                  if (frac_h2osfc_act(c) <= pc .and. frac_h2osfc(c) <= pc) then 
                     frac_infclust=0.0_r8
                  else
                      if (frac_h2osfc(c) <= pc) then
                        frac_infclust=(frac_h2osfc_act(c)-pc)**mu
                      else
                        frac_infclust=(frac_h2osfc(c)-pc)**mu
                      endif
                  endif
                else
                  if (frac_h2osfc(c) <= pc) then
                    frac_infclust=0.0_r8
                  else
                    frac_infclust=(frac_h2osfc(c)-pc)**mu
                  endif
                endif
             endif

             if (lun_pp%ispolygon(col_pp%landunit(c))) then
                vdep = (2_r8*iwp_exclvol(c) - iwp_microrel(c)) * (iwp_ddep(c)/iwp_microrel(c))**3_r8 &
                       + (2_r8*iwp_microrel(c) - 3_r8*iwp_exclvol(c)) * (iwp_ddep(c)/iwp_microrel(c))**2_r8
                phi_eff = min(iwp_subsidence(c), 0.4_r8)  !fix this variable when available to pull from alt calculations
                swc = h2osfc(c)/1000_r8 ! convert to m
                
                if (swc >= vdep) then
                   if (lun_pp%polygontype(col_pp%landunit(c)) == ilowcenpoly) then
                      k_wet = (2890_r8*phi_eff**4_r8 - 1171.1_r8*phi_eff**3_r8 + 144.94_r8*phi_eff**2_r8 + 1.682_r8*phi_eff + 2.028_r8) &
                              * (710.3_r8*meangradz(c)**2_r8 - 28.736_r8*meangradz(c) + 12.74_r8)
                   else
                      k_wet = 24.925_r8 * (710.3_r8*meangradz(c)**2_r8 - 28.736_r8*meangradz(c) + 12.74_r8)
                   endif
                   qflx_h2osfc_surf(c) = k_wet * (swc - vdep) / 86400_r8 ! coefficients estimated for mm/day; convert from mm/day -> mm/s
                   qflx_h2osfc_surf(c) = min(qflx_h2osfc_surf(c), (swc - vdep)*1000_r8/dtime)
                else
                   qflx_h2osfc_surf(c) = 0._r8
                endif
                
             else
                ! limit runoff to value of storage above S(pc)
                if (use_humhol .and. top_pp%peat_depth(t) > 0._r8) then
                   ! Internal peatland links retain the original zero-stage routing.
                   ! At the terminal fen outlet, retain ponded water below the
                   ! prescribed outlet stage before exporting it from the gridcell.
                   if (top_pp%downhill_ti(t) == -1 .and. .not. top_pp%is_bog(t)) then
                      h2osfc_runoff_depth = max(0._r8, h2osfc(c) - peatland_fen_outlet_depth)
                   else
                      h2osfc_runoff_depth = max(0._r8, h2osfc(c))
                   end if
                   if (h2osfc_runoff_depth > 0._r8 .and. h2osfcflag /= 0) then
                      qflx_h2osfc_surf(c) = qflx_h2osfc_surfrate*h2osfc_runoff_depth**2
                      qflx_h2osfc_surf(c) = min(qflx_h2osfc_surf(c), h2osfc_runoff_depth/dtime)
                   else
                      qflx_h2osfc_surf(c) = 0._r8
                   end if
                else if (use_humhol) then
                   qflx_h2osfc_surf(c) = 0._r8
                else if(h2osfc(c) >= h2osfc_thresh(c) .and. h2osfcflag/=0) then
                   ! spatially variable k_wet
                   k_wet=1.0_r8 * sin((rpi/180._r8) * col_pp%topo_slope(c))
                   qflx_h2osfc_surf(c) = k_wet * frac_infclust * (h2osfc(c) - h2osfc_thresh(c))

                   qflx_h2osfc_surf(c)=min(qflx_h2osfc_surf(c),(h2osfc(c) - h2osfc_thresh(c))/dtime)
                else
                   qflx_h2osfc_surf(c)= 0._r8
                endif
             endif

             ! cutoff lower limit
             if ( qflx_h2osfc_surf(c) < 1.0e-8) qflx_h2osfc_surf(c) = 0._r8

             ! use this for non-h2osfc code
             if(h2osfcflag==0) then
                qflx_h2osfc_surf(c)= 0._r8
                ! shift infiltration excess from h2osfc input to surface runoff
                qflx_in_h2osfc(c) =  qflx_in_h2osfc(c) - qflx_infl_excess(c)
                qflx_surf(c)= qflx_surf(c) + qflx_infl_excess(c)
                qflx_infl_excess(c) = 0._r8
             endif

             qflx_in_h2osfc(c) =  qflx_in_h2osfc(c) - qflx_h2osfc_surf(c)

             !6. update h2osfc prior to calculating bottom drainage from h2osfc
             h2osfc(c) = h2osfc(c) + qflx_in_h2osfc(c) * dtime

             !--  if all water evaporates, there will be no bottom drainage
             if (h2osfc(c) < 0.0) then
                qflx_infl(c) = qflx_infl(c) + h2osfc(c)/dtime
                qflx_gross_evap_soil(c) = qflx_gross_evap_soil(c) - h2osfc(c)/dtime
                h2osfc(c) = 0.0
                qflx_h2osfc_drain(c)= 0._r8
             else
                if ( use_modified_infil ) then
                   ! Assume frac_h2osfc occurs on top of fsat
                   if (frac_h2osfc(c) <= fsat(c)) then
                     qflx_h2osfc_drain(c)=0._r8
                   else
                     qflx_h2osfc_drain(c)=min((frac_h2osfc(c)-fsat(c))*qinmax,h2osfc(c)/dtime)
                   endif
                else
                   ! Original scheme
                   qflx_h2osfc_drain(c)=min(frac_h2osfc(c)*qinmax,h2osfc(c)/dtime)
                end if
             endif

             if(h2osfcflag==0) then
                qflx_h2osfc_drain(c)= max(0._r8,h2osfc(c)/dtime) !ensure no h2osfc
             else if (use_humhol .and. top_pp%peat_depth(t) > 0._r8 .and. &
                  col_pp%micro_sigma(c) <= 1.e-6_r8) then
                ! Limit infiltration by actual liquid pore space so the
                ! vertical solver cannot repeatedly return the same pond water.
                h2osoi_left_vol1 = max(0._r8, &
                     eff_porosity(c,1)*dz(c,1)*denh2o-h2osoi_liq(c,1))
                qflx_h2osfc_drain(c) = min(qflx_h2osfc_drain(c),h2osoi_left_vol1/dtime)
             endif

             !7. remove drainage from h2osfc and add to qflx_infl
             h2osfc(c) = h2osfc(c) - qflx_h2osfc_drain(c) * dtime
             qflx_infl(c) = qflx_infl(c) + qflx_h2osfc_drain(c)
             
             !8. add drainage from river inundation to qflx_infl (land river two way coupling)
             if (use_lnd_rof_two_way) then

               ! estimate the available volume [mm H2O] in the first soil layer for floodplain infiltration
               h2osoi_left_vol1 = max(0._r8,(pondmx+watsat(c,1)*dz(c,1)*1.e3_r8-h2osoi_ice(c,1)-watmin)) - &
                                  max(0._r8,h2osoi_liq(c,1)-watmin)
               if (h2osoi_left_vol1 < 0._r8) then
                   h2osoi_left_vol1 = 0._r8
               endif

               if (frac_h2orof(c) > 0._r8) then
                  h2osoi_left_vol1 = frac_h2orof(c) * h2osoi_left_vol1
                  qflx_h2orof_drain(c)=min(frac_h2orof(c)*qinmax,h2orof(c)/dtime)
                  ! no drainage from rof inundation if the 1st layer soil is saturated
                  qflx_h2orof_drain(c)=min(qflx_h2orof_drain(c), h2osoi_left_vol1/dtime)
               else
                  qflx_h2orof_drain(c)=0._r8
               endif

               ! remove drainage from inundation volume
               h2orof(c) = h2orof(c) - qflx_h2orof_drain(c) * dtime

               qflx_infl(c) = qflx_infl(c) + qflx_h2orof_drain(c) 
               qflx_gross_infl_soil(c) = qflx_gross_infl_soil(c) + qflx_h2osfc_drain(c) + qflx_h2orof_drain(c) 

             else
               qflx_gross_infl_soil(c) = qflx_gross_infl_soil(c) + qflx_h2osfc_drain(c)
             endif

             !9. add drainage from coastal inundation to qflx_infl (ocean land one way coupling)
             if (use_ocn_lnd_one_way) then

               ! estimate the available volume [mm H2O] in the first soil layer for floodplain infiltration
               h2osoi_left_vol1 = max(0._r8,(pondmx+watsat(c,1)*dz(c,1)*1.e3_r8-h2osoi_ice(c,1)-watmin)) - &
                                  max(0._r8,h2osoi_liq(c,1)-watmin)
               if (h2osoi_left_vol1 < 0._r8) then
                   h2osoi_left_vol1 = 0._r8
               endif

               if (frac_h2oocn(c) > 0._r8) then
                  h2osoi_left_vol1 = frac_h2oocn(c) * h2osoi_left_vol1
                  ! no drainage from ocn inundation if the 1st layer soil is saturated
                  qflx_h2oocn_drain(c)=min(frac_h2oocn(c)*qinmax, h2osoi_left_vol1/dtime)
               else
                  qflx_h2oocn_drain(c)=0._r8
               endif

               qflx_infl(c) = qflx_infl(c) + qflx_h2oocn_drain(c) 
               qflx_gross_infl_soil(c) = qflx_gross_infl_soil(c) + qflx_h2osfc_drain(c) + qflx_h2oocn_drain(c) 

             else
               qflx_gross_infl_soil(c) = qflx_gross_infl_soil(c) + qflx_h2osfc_drain(c)
             endif


          else
             ! non-vegetated landunits (i.e. urban) use original CLM4 code
             if (snl(c) >= 0) then
                ! when no snow present, sublimation is removed in Drainage
                qflx_infl(c) = qflx_top_soil(c) - qflx_surf(c) - qflx_evap_grnd(c)
                qflx_gross_infl_soil(c) = qflx_top_soil(c) - qflx_surf(c)
                qflx_gross_evap_soil(c) = qflx_evap_grnd(c)
             else
                qflx_infl(c) = qflx_top_soil(c) - qflx_surf(c) &
                     - (1.0_r8 - frac_sno(c)) * qflx_ev_soil(c)
                qflx_gross_infl_soil(c) = qflx_top_soil(c) - qflx_surf(c)
                qflx_gross_evap_soil(c) = (1.0_r8 - frac_sno(c)) * qflx_ev_soil(c)
             end if
             qflx_h2osfc_surf(c) = 0._r8
          endif

       enddo

       ! No infiltration for impervious urban surfaces

       do fc = 1, num_urbanc
          c = filter_urbanc(fc)
          if (col_pp%itype(c) /= icol_road_perv) then
             qflx_infl(c) = 0._r8
             if (use_lnd_rof_two_way) then
                qflx_h2orof_drain(c) = 0._r8
             endif
             if (use_ocn_lnd_one_way) then
                qflx_h2oocn_drain(c) = 0._r8
             endif
          end if
       end do

       ! Diagnose a conservative lateral aquifer exchange between linked
       ! natural-vegetation topounits. WaterTable applies the requested flux
       ! to the stores and replaces it with the amount actually realized.
       if (use_humhol .and. .not. use_peatland_layered_lateral_flow) then
          natveg_col_top(:) = 0
          ka_top(:) = 0._r8
          head_depth_top(:) = 0._r8
          sy_top(:) = 0._r8
          qflx_lat_top(:) = 0._r8
          qflx_lat_aqu(:) = 0._r8

          do fc = 1, num_hydrologyc
             c = filter_hydrologyc(fc)
             l = col_pp%landunit(c)
             t = col_pp%topounit(c)
             if (lun_pp%itype(l) /= istsoil) cycle
             if (natveg_col_top(t) /= 0 .and. natveg_col_top(t) /= c) then
                call endrun(msg='use_humhol requires one natural vegetation hydrology column per topounit'// &
                     errMsg(__FILE__, __LINE__))
             endif
             natveg_col_top(t) = c
             nlevbed = nlev2bed(c)
             jwt(c) = nlevbed
             do j = 1, nlevbed
                if (zwt(c) <= zi(c,j)) then
                   jwt(c) = j - 1
                   exit
                endif
             enddo

             do j = 1, nlevbed
                dzmm(c,j) = dz(c,j) * 1000._r8
             enddo
             ka_col(c) = 0._r8
             if (jwt(c) < nlevbed) then
                unfrozen_dzmm = 0._r8
                do j = jwt(c)+1, nlevbed
                   if (t_soisno(c,j) > tfrz) unfrozen_dzmm = unfrozen_dzmm + dzmm(c,j)
                enddo
                do j = jwt(c)+1, nlevbed
                   if (t_soisno(c,j) <= tfrz .or. unfrozen_dzmm <= 0._r8) cycle
                   ! Lateral liquid flow uses the same liquid saturation and
                   ! ice impedance as vertical Richards flow. Frozen layers
                   ! do not contribute to the transmissivity.
                   s_node = h2osoi_liq(c,j)/(dz(c,j)*denh2o*watsat(c,j))
                   s_node = min(1._r8, max(0.01_r8, s_node))
                   s1 = min(1._r8, 0.5_r8*(1._r8+s_node))
                   imped = 10._r8**(-peat_lateral_ice_impedance_exponent*icefrac(c,j))
                   ka_col(c) = ka_col(c) + imped*hksat(c,j)*s1**(2._r8*bsw(c,j)+3._r8) * &
                        dzmm(c,j)/unfrozen_dzmm
                enddo
                j = min(jwt(c)+1,nlevbed)
                sy_top(t) = eff_porosity(c,j) * &
                     (1._r8-(1._r8+1000._r8*zwt(c)/sucsat(c,j))**(-1._r8/bsw(c,j)))
             else
                j = nlevbed
                if (t_soisno(c,j) > tfrz) then
                   s_node = h2osoi_liq(c,j)/(dz(c,j)*denh2o*watsat(c,j))
                   s_node = min(1._r8, max(0.01_r8, s_node))
                   s1 = min(1._r8, 0.5_r8*(1._r8+s_node))
                   imped = 10._r8**(-peat_lateral_ice_impedance_exponent*icefrac(c,j))
                   ka_col(c) = imped*hksat(c,j)*s1**(2._r8*bsw(c,j)+3._r8)
                endif
                sy_top(t) = watsat(c,j) * &
                     (1._r8-(1._r8+1000._r8*zwt(c)/sucsat(c,j))**(-1._r8/bsw(c,j)))
             endif
             sy_top(t) = max(0.02_r8, sy_top(t))
             ka_top(t) = ka_col(c)
             surface_aquifer_connected = zwt(c) <= zi(c,1) .and. &
                  t_soisno(c,1) > tfrz
             head_depth_col(c) = zwt(c)
             if (surface_aquifer_connected) then
                head_depth_col(c) = head_depth_col(c) - h2osfc(c)/1000._r8
             endif
             head_depth_top(t) = head_depth_col(c)
          enddo

          do g = bounds%begg, bounds%endg
             if (grc_pp%ntopounits(g) <= 1) cycle
             topi = grc_pp%topi(g)
             topf = grc_pp%topf(g)
             do t = topi, topf
                t_ref = top_pp%regional_target_ti(t)
                if (t_ref < topi .or. t_ref > topf .or. t_ref == t) cycle
                if (natveg_col_top(t) == 0 .or. natveg_col_top(t_ref) == 0) cycle
                if (top_pp%lateral_dist(t) <= 0._r8) cycle
                if (top_pp%wtgcell(t) <= 0._r8 .or. top_pp%wtgcell(t_ref) <= 0._r8) cycle

                ka_src = ka_top(t)
                ka_ref = ka_top(t_ref)
                if (ka_src <= 0._r8 .or. ka_ref <= 0._r8) cycle
                head_diff = top_pp%elevation(t)-top_pp%elevation(t_ref) - &
                     (head_depth_top(t)-head_depth_top(t_ref))
                flux_pair = 2._r8/(1._r8/ka_src+1._r8/ka_ref) * &
                     head_diff/top_pp%lateral_dist(t)

                scale_ref = sqrt(top_pp%wtgcell(t)/top_pp%wtgcell(t_ref))
                scale_src = sqrt(top_pp%wtgcell(t_ref)/top_pp%wtgcell(t))
                cfl_denom = scale_src/sy_top(t) + scale_ref/sy_top(t_ref)
                if (abs(head_diff) > 0._r8 .and. cfl_denom > 0._r8) then
                   max_flux = lateral_head_relax_frac*abs(head_diff)*1000._r8/(dtime*cfl_denom)
                   flux_pair = sign(min(abs(flux_pair),max_flux),flux_pair)
                endif
                qflx_lat_top(t_ref) = qflx_lat_top(t_ref) + flux_pair*scale_ref
                qflx_lat_top(t) = qflx_lat_top(t) - flux_pair*scale_src
             enddo
          enddo

          do fc = 1, num_hydrologyc
             c = filter_hydrologyc(fc)
             t = col_pp%topounit(c)
             if (natveg_col_top(t) == c) qflx_lat_aqu(c) = qflx_lat_top(t)
          enddo
       else if (use_humhol) then
          qflx_lat_aqu(:) = 0._r8
       endif

    end associate

   end subroutine Infiltration

   !-----------------------------------------------------------------------
   subroutine WaterTable(bounds, num_hydrologyc, filter_hydrologyc, num_urbanc, filter_urbanc, &
        soilhydrology_vars, soilstate_vars, dtime)
     !
     ! !DESCRIPTION:
     ! Calculate watertable, considering aquifer recharge but no drainage.
     !
     ! !USES:
      !$acc routine seq
     use elm_varcon       , only : pondmx, tfrz, watmin,denice,denh2o
     use elm_varpar       , only : nlevsoi, nlevgrnd
     use column_varcon    , only : icol_roof, icol_road_imperv
     use elm_varctl       , only : use_vsfm, use_var_soil_thick
     use domainMod        , only : ldomain
     use SoilWaterMovementMod, only : zengdecker_2009_with_var_soil_thick
     !
     ! !ARGUMENTS:
     type(bounds_type)        , intent(in)    :: bounds
     integer                  , intent(in)    :: num_hydrologyc       ! number of column soil points in column filter
     integer                  , intent(in)    :: num_urbanc           ! number of column urban points in column filter
     integer                  , intent(in)    :: filter_urbanc(:)     ! column filter for urban points
     integer                  , intent(in)    :: filter_hydrologyc(:) ! column filter for soil points
     type(soilhydrology_type) , intent(inout) :: soilhydrology_vars
     type(soilstate_type)     , intent(in)    :: soilstate_vars
     real(r8), intent(in)  :: dtime
     !
     ! !LOCAL VARIABLES:
     integer  :: c,j,fc,i,l,g,t                          ! indices
     integer  :: nlevbed                                 ! # layers to bedrock
     real(r8) :: xs(bounds%begc:bounds%endc)             ! water needed to bring soil moisture to watmin (mm)
     real(r8) :: dzmm(bounds%begc:bounds%endc,1:nlevgrnd) ! layer thickness (mm)
     integer  :: jwt(bounds%begc:bounds%endc)            ! index of the soil layer right above the water table (-)
     real(r8) :: rsub_bot(bounds%begc:bounds%endc)       ! subsurface runoff - bottom drainage (mm/s)
     real(r8) :: rsub_top(bounds%begc:bounds%endc)       ! subsurface runoff - topographic control (mm/s)
     real(r8) :: fff(bounds%begc:bounds%endc)            ! decay factor (m-1)
     real(r8) :: xsi(bounds%begc:bounds%endc)            ! excess soil water above saturation at layer i (mm)
     real(r8) :: rous                                    ! aquifer yield (-)
     real(r8) :: wh                                      ! smpfz(jwt)-z(jwt) (mm)
     real(r8) :: ws                                      ! summation of pore space of layers below water table (mm)
     real(r8) :: s_node                                  ! soil wetness (-)
     real(r8) :: dzsum                                   ! summation of dzmm of layers below water table (mm)
     real(r8) :: icefracsum                              ! summation of icefrac*dzmm of layers below water table (-)
     real(r8) :: fracice_rsub(bounds%begc:bounds%endc)   ! fractional impermeability of soil layers (-)
     real(r8) :: ka                                      ! hydraulic conductivity of the aquifer (mm/s)
     real(r8) :: dza                                     ! fff*(zwt-z(jwt)) (-)
     real(r8) :: available_h2osoi_liq                    ! available soil liquid water in a layer
     real(r8) :: imped
     real(r8) :: rsub_top_tot
     real(r8) :: rsub_top_layer
     real(r8) :: qcharge_tot
     real(r8) :: qcharge_layer
     real(r8) :: theta_unsat
     real(r8) :: f_unsat
     real(r8) :: s_y
     integer  :: k,k_frz,k_perch
     real(r8) :: sat_lev
     real(r8) :: s1
     real(r8) :: s2
     real(r8) :: m
     real(r8) :: b
     real(r8) :: q_perch
     real(r8) :: q_perch_max
     real(r8) :: dflag=0._r8
     real(r8) :: qcharge_temp
     real(r8) :: qflx_lat_aqu_tot                         ! unapplied lateral exchange during this timestep (mm)
     real(r8) :: lat_aqu_store_beg, lat_aqu_store_end     ! water stores bounding lateral exchange (mm)
     real(r8) :: layer_capacity                           ! true available unfrozen pore space (mm)
     real(r8) :: layer_exchange                           ! lateral exchange applied to a soil layer (mm)
     real(r8) :: aquifer_excess                           ! aquifer water above the supported store (mm)
     real(r8) :: vol_ice_layer                            ! volumetric ice content capped at porosity (-)
     logical  :: surface_aquifer_connected                ! ponded water is connected to the main water table
     logical  :: disable_peat_perched                     ! suppress standard perched-table physics in peat columns
     !-----------------------------------------------------------------------

     associate(                                                            &
          snl                =>    col_pp%snl                               , & ! Input:  [integer  (:)   ]  number of snow layers
          dz                 =>    col_pp%dz                                , & ! Input:  [real(r8) (:,:) ]  layer depth (m)
          z                  =>    col_pp%z                                 , & ! Input:  [real(r8) (:,:) ]  layer depth (m)
          zi                 =>    col_pp%zi                                , & ! Input:  [real(r8) (:,:) ]  interface level below a "z" level (m)
         nlev2bed            =>    col_pp%nlevbed                           , & ! Input:  [integer  (:)   ]  number of layers to bedrock

          t_soisno           =>    col_es%t_soisno         , & ! Input:  [real(r8) (:,:) ]  soil temperature (Kelvin)

          h2osfc             =>    col_ws%h2osfc            , & ! Input:  [real(r8) (:)   ]  surface water (mm)
          h2osoi_liq         =>    col_ws%h2osoi_liq        , & ! Output: [real(r8) (:,:) ]  liquid water (kg/m2)
          h2osoi_ice         =>    col_ws%h2osoi_ice        , & ! Output: [real(r8) (:,:) ]  ice lens (kg/m2)
          h2osoi_vol         =>    col_ws%h2osoi_vol        , & ! Input:  [real(r8) (:,:) ]  volumetric soil water (0<=h2osoi_vol<=watsat) [m3/m3]
          frac_h2osfc        =>    col_ws%frac_h2osfc       , & ! Input:  [real(r8) (:)   ]

          qflx_dew_grnd      =>    col_wf%qflx_dew_grnd      , & ! Input:  [real(r8) (:)   ]  ground surface dew formation (mm H2O /s) [+]
          qflx_dew_snow      =>    col_wf%qflx_dew_snow      , & ! Input:  [real(r8) (:)   ]  surface dew added to snow pack (mm H2O /s) [+]

          bsw                =>    soilstate_vars%bsw_col                , & ! Input:  [real(r8) (:,:) ]  Clapp and Hornberger "b"
          hksat              =>    soilstate_vars%hksat_col              , & ! Input:  [real(r8) (:,:) ]  hydraulic conductivity at saturation (mm H2O /s)
          sucsat             =>    soilstate_vars%sucsat_col             , & ! Input:  [real(r8) (:,:) ]  minimum soil suction (mm)
          watsat             =>    soilstate_vars%watsat_col             , & ! Input:  [real(r8) (:,:) ]  volumetric soil water at saturation (porosity)
          eff_porosity       =>    soilstate_vars%eff_porosity_col       , & ! Input:  [real(r8) (:,:) ]  effective porosity = porosity - vol_ice

          qflx_irrig         =>    col_wf%qflx_irrig         , & ! Input:  [real(r8) (:)   ]  irrigation flux (mm H2O /s)
          qflx_grnd_irrig_col=>    col_wf%qflx_grnd_irrig    , & ! Output: [real(r8) (:)   ]  col real groundwater irrigation flux (mm H2O /s)
          qflx_lat_aqu       =>    col_wf%qflx_lat_aqu       , & ! Output: [real(r8) (:)   ]  realized lateral aquifer exchange (mm H2O/s)
          qflx_lat_aqu_layer =>    col_wf%qflx_lat_aqu_layer , & ! Output: [real(r8) (:,:) ]  lateral exchange applied by layer (mm H2O)

          zwt                =>    soilhydrology_vars%zwt_col            , & ! Output: [real(r8) (:)   ]  water table depth (m)
          zwt_perched        =>    soilhydrology_vars%zwt_perched_col    , & ! Output: [real(r8) (:)   ]  perched water table depth (m)
          frost_table        =>    soilhydrology_vars%frost_table_col    , & ! Output: [real(r8) (:)   ]  frost table depth (m)
          wa                 =>    soilhydrology_vars%wa_col             , & ! Output: [real(r8) (:)   ]  water in the unconfined aquifer (mm)
          qcharge            =>    soilhydrology_vars%qcharge_col        , & ! Input:  [real(r8) (:)   ]  aquifer recharge rate (mm/s)
          origflag           =>    soilhydrology_vars%origflag           , & ! Input:  logical
          h2osfcflag         =>    soilhydrology_vars%h2osfcflag         , & ! Input:  logical

          qflx_sub_snow      =>    col_wf%qflx_sub_snow      , & ! Output: [real(r8) (:)   ]  sublimation rate from snow pack (mm H2O /s) [+]
          qflx_drain         =>    col_wf%qflx_drain         , & ! Output: [real(r8) (:)   ]  sub-surface runoff (mm H2O /s)
          qflx_drain_perched =>    col_wf%qflx_drain_perched , & ! Output: [real(r8) (:)   ]  perched wt sub-surface runoff (mm H2O /s)
          qflx_rsub_sat      =>    col_wf%qflx_rsub_sat        & ! Output: [real(r8) (:)   ]  soil saturation excess [mm h2o/s]
          )


       ! Convert layer thicknesses from m to mm

       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          nlevbed = nlev2bed(c)
          do j = 1,nlevbed
             dzmm(c,j) = dz(c,j)*1.e3_r8
          end do
       end do

       if (.not.use_vsfm) then
          do fc = 1, num_hydrologyc
             c = filter_hydrologyc(fc)
             qflx_drain(c)    = 0._r8
             qflx_rsub_sat(c) = 0._r8
             qflx_drain_perched(c)  = 0._r8
          end do
       endif

       ! The layer index of the first unsaturated layer, i.e., the layer right above
       ! the water table

       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          nlevbed = nlev2bed(c)
          jwt(c) = nlevbed
          ! allow jwt to equal zero when zwt is in top layer
          do j = 1,nlevbed
             if(zwt(c) <= zi(c,j)) then
                if (zengdecker_2009_with_var_soil_thick .and. zwt(c) == zi(c,nlevbed)) then
                   exit
                else
                   jwt(c) = j-1
                   exit
                end if
             end if
          enddo
       end do

       !============================== QCHARGE =========================================
       ! Water table changes due to qcharge
       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          nlevbed = nlev2bed(c)

          !scs: use analytical expression for aquifer specific yield
          rous = watsat(c,nlevbed) &
               * ( 1. - (1.+1.e3*zwt(c)/sucsat(c,nlevbed))**(-1./bsw(c,nlevbed)))
          rous=max(rous,0.02_r8)

          !--  water table is below the soil column  --------------------------------------
          g = col_pp%gridcell(c)
          l = col_pp%landunit(c)
          qcharge_temp = qcharge(c)

          wa(c)  = wa(c) - qflx_grnd_irrig_col(c) * dtime
          zwt(c) = zwt(c) + (qflx_grnd_irrig_col(c) * dtime)/1000._r8/rous

          if(jwt(c) == nlevbed) then
            if (.not. (zengdecker_2009_with_var_soil_thick)) then
              wa(c)  = wa(c) + qcharge(c)  * dtime
              zwt(c) = zwt(c) - (qcharge(c)  * dtime)/1000._r8/rous
            end if
          else
             !-- water table within soil layers 1-9  -------------------------------------
             ! try to raise water table to account for qcharge
             qcharge_tot = qcharge(c) * dtime
             if(qcharge_tot > 0.) then !rising water table
                do j = jwt(c)+1, 1,-1
                   !scs: use analytical expression for specific yield
                   s_y = watsat(c,j) &
                        * ( 1. -  (1.+1.e3*zwt(c)/sucsat(c,j))**(-1./bsw(c,j)))
                   s_y=max(s_y,0.02_r8)

                   qcharge_layer=min(qcharge_tot,(s_y*(zwt(c) - zi(c,j-1))*1.e3))
                   qcharge_layer=max(qcharge_layer,0._r8)

                   if(s_y > 0._r8) zwt(c) = zwt(c) - qcharge_layer/s_y/1000._r8

                   qcharge_tot = qcharge_tot - qcharge_layer
                   if (qcharge_tot <= 0.) exit
                enddo
             else ! deepening water table (negative qcharge)
                do j = jwt(c)+1, nlevbed
                   !scs: use analytical expression for specific yield
                   s_y = watsat(c,j) &
                        * ( 1. -  (1.+1.e3*zwt(c)/sucsat(c,j))**(-1./bsw(c,j)))
                   s_y=max(s_y,0.02_r8)

                   qcharge_layer=max(qcharge_tot,-(s_y*(zi(c,j) - zwt(c))*1.e3))
                   qcharge_layer=min(qcharge_layer,0._r8)
                   qcharge_tot = qcharge_tot - qcharge_layer
                   if (qcharge_tot >= 0.) then
                      zwt(c) = zwt(c) - qcharge_layer/s_y/1000._r8
                      exit
                   else
                      zwt(c) = zi(c,j)
                   endif

                enddo
                if (qcharge_tot > 0.) zwt(c) = zwt(c) - qcharge_tot/1000._r8/rous
             endif

             !-- recompute jwt for following calculations  ---------------------------------
             ! allow jwt to equal zero when zwt is in top layer
             jwt(c) = nlevbed
             do j = 1,nlevbed
                if(zwt(c) <= zi(c,j)) then
                   if (zengdecker_2009_with_var_soil_thick .and. zwt(c) == zi(c,nlevbed)) then
                      exit
                   else
                      jwt(c) = j-1
                      exit
                   end if
                end if
             enddo
          endif
          qcharge(c) = qcharge_temp
       enddo

       ! Apply lateral exchange to the receiving/donating water stores. The
       ! layer diagnostic is a timestep-integrated amount; the column flux is
       ! replaced by the realized storage change so the budget uses the same
       ! quantity as the state update.
       if (use_humhol .and. .not. use_peatland_layered_lateral_flow) then
          do fc = 1, num_hydrologyc
             c = filter_hydrologyc(fc)
             nlevbed = nlev2bed(c)
             qflx_lat_aqu_layer(c,:) = 0._r8
             lat_aqu_store_beg = wa(c) + h2osfc(c) + sum(h2osoi_liq(c,1:nlevgrnd))
             qflx_lat_aqu_tot = qflx_lat_aqu(c)*dtime

             rous = watsat(c,nlevbed) * &
                  (1._r8-(1._r8+1000._r8*zwt(c)/sucsat(c,nlevbed))**(-1._r8/bsw(c,nlevbed)))
             rous = max(rous,0.02_r8)

             if (jwt(c) == nlevbed) then
                if (qflx_lat_aqu_tot < 0._r8) then
                   qflx_lat_aqu_tot = max(qflx_lat_aqu_tot,-max(0._r8,wa(c)))
                endif
                wa(c) = wa(c) + qflx_lat_aqu_tot
                zwt(c) = zwt(c) - qflx_lat_aqu_tot/(1000._r8*rous)

                ! Keep the legacy 5000-mm aquifer capacity, but conserve any
                ! excess by filling the soil profile and then surface water.
                aquifer_excess = max(0._r8,wa(c)-5000._r8)
                wa(c) = min(wa(c),5000._r8)
                do j = nlevbed,1,-1
                   if (aquifer_excess <= 0._r8) exit
                   if (t_soisno(c,j) <= tfrz) cycle
                   vol_ice_layer = min(watsat(c,j),h2osoi_ice(c,j)/(dz(c,j)*denice))
                   layer_capacity = max(0._r8,(watsat(c,j)-vol_ice_layer)* &
                        dz(c,j)*denh2o-h2osoi_liq(c,j))
                   layer_exchange = min(aquifer_excess,layer_capacity)
                   h2osoi_liq(c,j) = h2osoi_liq(c,j) + layer_exchange
                   qflx_lat_aqu_layer(c,j) = qflx_lat_aqu_layer(c,j) + layer_exchange
                   aquifer_excess = aquifer_excess - layer_exchange
                enddo
                if (aquifer_excess > 0._r8) then
                   if (h2osfcflag == 1) then
                      h2osfc(c) = h2osfc(c) + aquifer_excess
                   else
                      wa(c) = wa(c) + aquifer_excess
                   endif
                endif
             else if (qflx_lat_aqu_tot > 0._r8) then
                do j = jwt(c)+1,1,-1
                   if (t_soisno(c,j) <= tfrz) cycle
                   s_y = eff_porosity(c,j) * &
                        (1._r8-(1._r8+1000._r8*zwt(c)/sucsat(c,j))**(-1._r8/bsw(c,j)))
                   s_y = max(s_y,0.02_r8)
                   vol_ice_layer = min(watsat(c,j),h2osoi_ice(c,j)/(dz(c,j)*denice))
                   layer_capacity = max(0._r8,(watsat(c,j)-vol_ice_layer)* &
                        dz(c,j)*denh2o-h2osoi_liq(c,j))
                   layer_exchange = min(qflx_lat_aqu_tot, &
                        max(0._r8,s_y*(zwt(c)-zi(c,j-1))*1000._r8),layer_capacity)
                   h2osoi_liq(c,j) = h2osoi_liq(c,j) + layer_exchange
                   qflx_lat_aqu_layer(c,j) = layer_exchange
                   qflx_lat_aqu_tot = qflx_lat_aqu_tot - layer_exchange
                   zwt(c) = zwt(c) - layer_exchange/(1000._r8*s_y)
                   if (qflx_lat_aqu_tot <= 0._r8) exit
                enddo
                if (qflx_lat_aqu_tot > 0._r8) then
                   if (h2osfcflag == 1) then
                      h2osfc(c) = h2osfc(c) + qflx_lat_aqu_tot
                   else
                      wa(c) = wa(c) + qflx_lat_aqu_tot
                   endif
                endif
             else if (qflx_lat_aqu_tot < 0._r8) then
                ! Draw ponded water with the groundwater flux only when it is
                ! hydraulically connected to the main water table through an
                ! unfrozen top layer. Disconnected or perched surface water is
                ! reserved for the surface-routing pathway.
                surface_aquifer_connected = zwt(c) <= zi(c,1) .and. &
                     t_soisno(c,1) > tfrz
                if (surface_aquifer_connected) then
                   layer_exchange = min(-qflx_lat_aqu_tot,max(0._r8,h2osfc(c)))
                   h2osfc(c) = h2osfc(c) - layer_exchange
                   qflx_lat_aqu_tot = qflx_lat_aqu_tot + layer_exchange
                endif
                do j = jwt(c)+1,nlevbed
                   if (qflx_lat_aqu_tot >= 0._r8) exit
                   if (t_soisno(c,j) <= tfrz) cycle
                   s_y = eff_porosity(c,j) * &
                        (1._r8-(1._r8+1000._r8*zwt(c)/sucsat(c,j))**(-1._r8/bsw(c,j)))
                   s_y = max(s_y,0.02_r8)
                   layer_exchange = max(qflx_lat_aqu_tot, &
                        -max(0._r8,s_y*(zi(c,j)-zwt(c))*1000._r8), &
                        -max(0._r8,h2osoi_liq(c,j)-watmin))
                   h2osoi_liq(c,j) = h2osoi_liq(c,j) + layer_exchange
                   qflx_lat_aqu_layer(c,j) = layer_exchange
                   qflx_lat_aqu_tot = qflx_lat_aqu_tot - layer_exchange
                   if (qflx_lat_aqu_tot >= 0._r8) then
                      zwt(c) = zwt(c) - layer_exchange/(1000._r8*s_y)
                   else
                      zwt(c) = zi(c,j)
                   endif
                enddo
                if (qflx_lat_aqu_tot < 0._r8 .and. wa(c) > 0._r8) then
                   layer_exchange = min(-qflx_lat_aqu_tot,wa(c))
                   wa(c) = wa(c) - layer_exchange
                   qflx_lat_aqu_tot = qflx_lat_aqu_tot + layer_exchange
                endif
             endif

             lat_aqu_store_end = wa(c) + h2osfc(c) + sum(h2osoi_liq(c,1:nlevgrnd))
             qflx_lat_aqu(c) = (lat_aqu_store_end-lat_aqu_store_beg)/dtime

             jwt(c) = nlevbed
             do j = 1,nlevbed
                if (zwt(c) <= zi(c,j)) then
                   jwt(c) = j-1
                   exit
                endif
             enddo
          enddo
       else if (use_humhol) then
          call LayeredTopounitExchange(bounds, num_hydrologyc, filter_hydrologyc, &
               soilhydrology_vars, soilstate_vars, dtime)
          do fc = 1, num_hydrologyc
             c = filter_hydrologyc(fc)
             nlevbed = nlev2bed(c)
             jwt(c) = nlevbed
             do j = 1, nlevbed
                if (zwt(c) <= zi(c,j)) then
                   jwt(c) = j-1
                   exit
                endif
             enddo
          enddo
       endif


       !==  BASEFLOW ==================================================
       ! perched water table code
       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          nlevbed = nlev2bed(c)
          t = col_pp%topounit(c)
          disable_peat_perched = use_humhol .and. top_pp%peat_depth(t) > 0._r8

          ! define frost table as first frozen layer with unfrozen layer above it
          if(t_soisno(c,1) > tfrz) then
             k_frz=nlevbed
          else
             k_frz=1
          endif

          do k=2, nlevbed
            if (t_soisno(c,k-1) > tfrz .and. t_soisno(c,k) <= tfrz) then
               k_frz=k
               exit
            endif
          enddo

          frost_table(c)=z(c,k_frz)

          ! initialize perched water table to frost table, and qflx_drain_perched(c) to zero
          zwt_perched(c)=frost_table(c)
          if (disable_peat_perched) zwt_perched(c) = spval

          !===================  water table above frost table  =============================
          ! if water table is above frost table, do not use topmodel baseflow formulation
          if (.not. disable_peat_perched .and. &
               zwt(c) < frost_table(c) .and. t_soisno(c,k_frz) <= tfrz &
               .and. origflag == 0) then
          else
             !===================  water table below frost table  =============================
             !--  compute possible perched water table *and* groundwater table afterwards
             ! locate perched water table from bottom up starting at frost table
             ! sat_lev is an arbitrary saturation level used to determine perched water table
             sat_lev=0.9

             k_perch=1
             do k=k_frz,1,-1
                h2osoi_vol(c,k) = h2osoi_liq(c,k)/(dz(c,k)*denh2o) &
                     + h2osoi_ice(c,k)/(dz(c,k)*denice)

                if (h2osoi_vol(c,k)/watsat(c,k) <= sat_lev) then
                   k_perch=k
                   exit
                endif
             enddo

             ! if frost_table = nlevsoi, only compute perched water table if frozen
             if (t_soisno(c,k_frz) > tfrz) k_perch=k_frz

             ! if perched water table exists
             if (.not. disable_peat_perched .and. k_frz > k_perch) then
                ! interpolate between k_perch and k_perch+1 to find perched water table height
                s1 = (h2osoi_liq(c,k_perch)/(dz(c,k_perch)*denh2o) &
                     + h2osoi_ice(c,k_perch)/(dz(c,k_perch)*denice))/watsat(c,k_perch)
                s2 = (h2osoi_liq(c,k_perch+1)/(dz(c,k_perch+1)*denh2o) &
                     + h2osoi_ice(c,k_perch+1)/(dz(c,k_perch+1)*denice))/watsat(c,k_perch+1)

                m=(z(c,k_perch+1)-z(c,k_perch))/(s2-s1)
                b=z(c,k_perch+1)-m*s2
                zwt_perched(c)=max(0._r8,m*sat_lev+b)

             endif !k_frz > k_perch
          endif
       end do

       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)

          ! Renew the ice and liquid mass due to condensation

          if (snl(c)+1 >= 1) then

             ! make consistent with how evap_grnd removed in infiltration
             if (.not.use_vsfm) then
                h2osoi_liq(c,1) = h2osoi_liq(c,1) + (1._r8 - frac_h2osfc(c))*qflx_dew_grnd(c) * dtime
                h2osoi_ice(c,1) = h2osoi_ice(c,1) + (1._r8 - frac_h2osfc(c))*qflx_dew_snow(c) * dtime
                if (qflx_sub_snow(c)*dtime > h2osoi_ice(c,1)) then
                   qflx_sub_snow(c) = h2osoi_ice(c,1)/dtime
                   h2osoi_ice(c,1) = 0._r8
                else
                   h2osoi_ice(c,1) = h2osoi_ice(c,1) - (1._r8 - frac_h2osfc(c)) * qflx_sub_snow(c) * dtime
                end if
             end if
          end if
       end do


       do fc = 1, num_urbanc
          c = filter_urbanc(fc)
          ! Renew the ice and liquid mass due to condensation for urban roof and impervious road

          if (col_pp%itype(c) == icol_roof .or. col_pp%itype(c) == icol_road_imperv) then
             if (snl(c)+1 >= 1) then
                h2osoi_liq(c,1) = h2osoi_liq(c,1) + qflx_dew_grnd(c) * dtime
                h2osoi_ice(c,1) = h2osoi_ice(c,1) + (qflx_dew_snow(c) * dtime)
                if (qflx_sub_snow(c)*dtime > h2osoi_ice(c,1)) then
                   qflx_sub_snow(c) = h2osoi_ice(c,1)/dtime
                   h2osoi_ice(c,1) = 0._r8
                else
                   h2osoi_ice(c,1) = h2osoi_ice(c,1) - (qflx_sub_snow(c) * dtime)
                end if
             end if
          end if

       end do

     end associate

   end subroutine WaterTable

  ! Explicit, conservative lateral Darcy exchange between matching soil
  ! layers. This is operator-split after the vertical Richards solve. The
  ! existing topounit water-table exchange is selected instead by default.
  subroutine LayeredTopounitExchange(bounds, num_hydrologyc, filter_hydrologyc, &
       soilhydrology_vars, soilstate_vars, dtime)
    !$acc routine seq
    use elm_varcon, only : watmin
    use elm_varpar, only : nlevgrnd
    use landunit_varcon, only : istsoil
    type(bounds_type), intent(in) :: bounds
    integer, intent(in) :: num_hydrologyc, filter_hydrologyc(:)
    type(soilhydrology_type), intent(inout) :: soilhydrology_vars
    type(soilstate_type), intent(in) :: soilstate_vars
    real(r8), intent(in) :: dtime
    integer :: natveg_col_top(bounds%begt:bounds%endt)
    integer :: fc, c, c_ref, g, t, t_ref, topi, topf, j, nlevbed
    integer :: donor, receiver, pond_col, flank_col, pond_top, flank_top, k
    real(r8) :: s_c, s_ref, psi_c, psi_ref, head_c, head_ref
    real(r8) :: k_c, k_ref, k_pair, q_pair, pair_amount, face_ratio
    real(r8) :: scale_c, scale_ref, donor_scale, receiver_scale
    real(r8) :: donor_avail, receiver_capacity, delta_c, delta_ref
    real(r8) :: sy, zwt_old(bounds%begc:bounds%endc)
    real(r8) :: saturated_delta(bounds%begc:bounds%endc)
    real(r8) :: pond_stage, pond_fraction, sigma, stage_lo, stage_hi, stage_mid
    real(r8) :: storage_mid, layer_top, layer_bottom, wet_height, flank_head
    real(r8) :: pond_demand, pond_scale, flank_scale, pond_factor
    real(r8) :: pond_amount(1:nlevgrnd)
    real(r8), parameter :: explicit_storage_fraction = 0.25_r8

    natveg_col_top(:) = 0
    saturated_delta(:) = 0._r8
    zwt_old(:) = 0._r8
    do fc = 1, num_hydrologyc
       c = filter_hydrologyc(fc)
       col_wf%qflx_lat_aqu(c) = 0._r8
       col_wf%qflx_lat_aqu_layer(c,:) = 0._r8
       zwt_old(c) = soilhydrology_vars%zwt_col(c)
       t = col_pp%topounit(c)
       if (lun_pp%itype(col_pp%landunit(c)) /= istsoil) cycle
       if (natveg_col_top(t) /= 0 .and. natveg_col_top(t) /= c) then
          call endrun(msg='Layered topounit flow requires one soil column per topounit'// &
               errMsg(__FILE__, __LINE__))
       endif
       natveg_col_top(t) = c
    enddo

    do g = bounds%begg, bounds%endg
       if (grc_pp%ntopounits(g) <= 1) cycle
       topi = grc_pp%topi(g)
       topf = grc_pp%topf(g)
       do t = topi, topf
          t_ref = top_pp%regional_target_ti(t)
          if (t_ref < topi .or. t_ref > topf .or. t_ref == t) cycle
          c = natveg_col_top(t)
          c_ref = natveg_col_top(t_ref)
          if (c == 0 .or. c_ref == 0) cycle
          if (top_pp%lateral_dist(t) <= 0._r8) cycle
          if (top_pp%wtgcell(t) <= 0._r8 .or. top_pp%wtgcell(t_ref) <= 0._r8) cycle

          ! The deep lumped aquifer is deliberately excluded from this option.
          if (zwt_old(c) >= col_pp%zi(c,col_pp%nlevbed(c))) cycle
          if (zwt_old(c_ref) >= col_pp%zi(c_ref,col_pp%nlevbed(c_ref))) cycle
          nlevbed = min(col_pp%nlevbed(c), col_pp%nlevbed(c_ref))
          scale_c = sqrt(top_pp%wtgcell(t_ref)/top_pp%wtgcell(t))
          scale_ref = sqrt(top_pp%wtgcell(t)/top_pp%wtgcell(t_ref))

          ! Ponded water on the lower connected topounit can enter the exposed
          ! soil flank of the higher one. The existing surface-runoff operator has
          ! already acted; only water still held in H2OSFC is available here.
          ! Keep this flux separate from QFLX_LAT_AQU_LAYER: that field drives
          ! microbial solute exchange and has a soil-layer donor assumption.
             if (top_pp%elevation(t) < top_pp%elevation(t_ref)) then
                pond_col = c
                flank_col = c_ref
                pond_top = t
                flank_top = t_ref
                pond_scale = scale_c
                flank_scale = scale_ref
             else if (top_pp%elevation(t_ref) < top_pp%elevation(t)) then
                pond_col = c_ref
                flank_col = c
                pond_top = t_ref
                flank_top = t
                pond_scale = scale_ref
                flank_scale = scale_c
             else
                pond_col = 0
             endif
             if (pond_col /= 0 .and. col_ws%h2osfc(pond_col) > 0._r8) then
                ! Invert the Gaussian microtopography storage relation used by
                ! CanopyHydrologyMod. Stage is relative to mean ground level.
                sigma = 1000._r8*max(0._r8,col_pp%micro_sigma(pond_col))
                if (sigma > 0._r8) then
                   stage_lo = -10._r8*sigma
                   stage_hi = col_ws%h2osfc(pond_col) + 10._r8*sigma
                   do k = 1, 50
                      stage_mid = 0.5_r8*(stage_lo+stage_hi)
                      pond_fraction = 0.5_r8*(1._r8+erf(stage_mid/(sigma*sqrt(2._r8))))
                      storage_mid = stage_mid*pond_fraction + sigma/sqrt(2._r8*acos(-1._r8))* &
                           exp(-0.5_r8*(stage_mid/sigma)**2)
                      if (storage_mid < col_ws%h2osfc(pond_col)) then
                         stage_lo = stage_mid
                      else
                         stage_hi = stage_mid
                      endif
                   enddo
                   pond_stage = top_pp%elevation(pond_top) + 0.0005_r8*(stage_lo+stage_hi)
                   pond_fraction = 0.5_r8*(1._r8+erf(0.5_r8*(stage_lo+stage_hi)/(sigma*sqrt(2._r8))))
                else
                   pond_stage = top_pp%elevation(pond_top) + col_ws%h2osfc(pond_col)/1000._r8
                   pond_fraction = 1._r8
                endif

                pond_amount(:) = 0._r8
                pond_demand = 0._r8
                do j = 1, col_pp%nlevbed(flank_col)
                   layer_top = top_pp%elevation(flank_top)-col_pp%zi(flank_col,j-1)
                   layer_bottom = top_pp%elevation(flank_top)-col_pp%zi(flank_col,j)
                   wet_height = max(0._r8,min(pond_stage,layer_top)-layer_bottom)
                   if (wet_height <= 0._r8) cycle
                   s_c = min(1._r8,max(0.01_r8,col_ws%h2osoi_liq(flank_col,j)/ &
                        (col_pp%dz(flank_col,j)*denh2o*soilstate_vars%watsat_col(flank_col,j))))
                   psi_c = -soilstate_vars%sucsat_col(flank_col,j)* &
                        s_c**(-soilstate_vars%bsw_col(flank_col,j))
                   if (col_pp%z(flank_col,j) >= zwt_old(flank_col)) &
                        psi_c = 1000._r8*(col_pp%z(flank_col,j)-zwt_old(flank_col))
                   flank_head = top_pp%elevation(flank_top)-col_pp%z(flank_col,j)+psi_c/1000._r8
                   k_c = soilstate_vars%hksat_col(flank_col,j)* &
                        s_c**(2._r8*soilstate_vars%bsw_col(flank_col,j)+3._r8)* &
                        10._r8**(-peat_lateral_ice_impedance_exponent*soilhydrology_vars%icefrac_col(flank_col,j))
                   receiver_capacity = max(0._r8, &
                        soilstate_vars%eff_porosity_col(flank_col,j)*col_pp%dz(flank_col,j)*denh2o - &
                        col_ws%h2osoi_liq(flank_col,j))
                   q_pair = k_c*max(0._r8,pond_stage-flank_head)/top_pp%lateral_dist(t)* &
                        (wet_height/top_pp%lateral_dist(t))*pond_fraction
                   pond_amount(j) = min(q_pair*dtime, &
                        explicit_storage_fraction*receiver_capacity/flank_scale)
                   pond_demand = pond_demand + pond_amount(j)
                enddo
                if (pond_demand > 0._r8) then
                   pond_factor = min(1._r8,explicit_storage_fraction* &
                        col_ws%h2osfc(pond_col)/(pond_scale*pond_demand))
                   do j = 1, col_pp%nlevbed(flank_col)
                      pair_amount = pond_factor*pond_amount(j)
                      if (pair_amount <= 0._r8) cycle
                      col_ws%h2osfc(pond_col) = col_ws%h2osfc(pond_col)-pair_amount*pond_scale
                      col_ws%h2osoi_liq(flank_col,j) = col_ws%h2osoi_liq(flank_col,j)+pair_amount*flank_scale
                      col_wf%qflx_surf_input(pond_col) = col_wf%qflx_surf_input(pond_col)- &
                           pair_amount*pond_scale/dtime
                      col_wf%qflx_surf_input(flank_col) = col_wf%qflx_surf_input(flank_col)+ &
                           pair_amount*flank_scale/dtime
                      if (col_pp%zi(flank_col,j) >= zwt_old(flank_col)) &
                           saturated_delta(flank_col) = saturated_delta(flank_col)+pair_amount*flank_scale
                   enddo
                endif
             endif

          do j = 1, nlevbed
             ! Liquid connectivity declines continuously through the existing
             ! ice-impedance factor; ice-filled pores have no receiving space.
             s_c = min(1._r8, max(0.01_r8, col_ws%h2osoi_liq(c,j) / &
                  (col_pp%dz(c,j)*denh2o*soilstate_vars%watsat_col(c,j))))
             s_ref = min(1._r8, max(0.01_r8, col_ws%h2osoi_liq(c_ref,j) / &
                  (col_pp%dz(c_ref,j)*denh2o*soilstate_vars%watsat_col(c_ref,j))))
             psi_c = -soilstate_vars%sucsat_col(c,j)*s_c**(-soilstate_vars%bsw_col(c,j))
             psi_ref = -soilstate_vars%sucsat_col(c_ref,j)*s_ref**(-soilstate_vars%bsw_col(c_ref,j))
             if (col_pp%z(c,j) >= zwt_old(c)) psi_c = 1000._r8*(col_pp%z(c,j)-zwt_old(c))
             if (col_pp%z(c_ref,j) >= zwt_old(c_ref)) &
                  psi_ref = 1000._r8*(col_pp%z(c_ref,j)-zwt_old(c_ref))
             head_c = top_pp%elevation(t)-col_pp%z(c,j)+psi_c/1000._r8
             head_ref = top_pp%elevation(t_ref)-col_pp%z(c_ref,j)+psi_ref/1000._r8
             k_c = soilstate_vars%hksat_col(c,j)*s_c**(2._r8*soilstate_vars%bsw_col(c,j)+3._r8)* &
                  10._r8**(-peat_lateral_ice_impedance_exponent*soilhydrology_vars%icefrac_col(c,j))
             k_ref = soilstate_vars%hksat_col(c_ref,j)* &
                  s_ref**(2._r8*soilstate_vars%bsw_col(c_ref,j)+3._r8)* &
                  10._r8**(-peat_lateral_ice_impedance_exponent*soilhydrology_vars%icefrac_col(c_ref,j))
             if (k_c <= 0._r8 .or. k_ref <= 0._r8) cycle
             k_pair = 2._r8/(1._r8/k_c+1._r8/k_ref)
             ! The representative topounit strip has a horizontal width equal
             ! to the prescribed center distance. Convert Darcy flux through
             ! this layer's vertical face to mm/s per horizontal ground area.
             ! This face-geometry assumption needs site-scale validation.
             face_ratio = min(col_pp%dz(c,j),col_pp%dz(c_ref,j)) / top_pp%lateral_dist(t)
             q_pair = k_pair*(head_c-head_ref)/top_pp%lateral_dist(t)*face_ratio
             if (q_pair == 0._r8) cycle

             if (q_pair > 0._r8) then
                donor = c
                receiver = c_ref
                donor_scale = scale_c
                receiver_scale = scale_ref
             else
                donor = c_ref
                receiver = c
                donor_scale = scale_ref
                receiver_scale = scale_c
             endif
             donor_avail = max(0._r8,col_ws%h2osoi_liq(donor,j)-watmin)
             receiver_capacity = max(0._r8, &
                  soilstate_vars%eff_porosity_col(receiver,j)*col_pp%dz(receiver,j)*denh2o - &
                  col_ws%h2osoi_liq(receiver,j))
             pair_amount = min(abs(q_pair)*dtime, &
                  explicit_storage_fraction*donor_avail/donor_scale, &
                  explicit_storage_fraction*receiver_capacity/receiver_scale)
             if (pair_amount <= 0._r8) cycle
             delta_c = -sign(pair_amount,q_pair)*scale_c
             delta_ref = sign(pair_amount,q_pair)*scale_ref
             col_ws%h2osoi_liq(c,j) = col_ws%h2osoi_liq(c,j) + delta_c
             col_ws%h2osoi_liq(c_ref,j) = col_ws%h2osoi_liq(c_ref,j) + delta_ref
             col_wf%qflx_lat_aqu_layer(c,j) = col_wf%qflx_lat_aqu_layer(c,j) + delta_c
             col_wf%qflx_lat_aqu_layer(c_ref,j) = col_wf%qflx_lat_aqu_layer(c_ref,j) + delta_ref
             if (col_pp%zi(c,j) >= zwt_old(c)) saturated_delta(c) = saturated_delta(c) + delta_c
             if (col_pp%zi(c_ref,j) >= zwt_old(c_ref)) &
                  saturated_delta(c_ref) = saturated_delta(c_ref) + delta_ref
          enddo
       enddo
    enddo

    do fc = 1, num_hydrologyc
       c = filter_hydrologyc(fc)
       col_wf%qflx_lat_aqu(c) = sum(col_wf%qflx_lat_aqu_layer(c,:))/dtime
       if (saturated_delta(c) == 0._r8) cycle
       nlevbed = col_pp%nlevbed(c)
       j = nlevbed
       do while (j > 1)
          if (zwt_old(c) > col_pp%zi(c,j-1)) exit
          j = j-1
       enddo
       sy = soilstate_vars%eff_porosity_col(c,j) * &
            (1._r8-(1._r8+1000._r8*zwt_old(c)/soilstate_vars%sucsat_col(c,j))** &
            (-1._r8/soilstate_vars%bsw_col(c,j)))
       sy = max(0.02_r8,sy)
       soilhydrology_vars%zwt_col(c) = max(0._r8, min(col_pp%zi(c,nlevbed), &
            zwt_old(c)-saturated_delta(c)/(1000._r8*sy)))
    enddo
  end subroutine LayeredTopounitExchange

   !-----------------------------------------------------------------------
   subroutine Drainage(bounds, num_hydrologyc, filter_hydrologyc, num_urbanc, filter_urbanc,  &
        soilhydrology_vars, soilstate_vars, ocn2lnd_vars, dtime)
     !
     ! !DESCRIPTION:
     ! Calculate subsurface drainage
     !
     ! !USES:
      !$acc routine seq
     use elm_varpar       , only : nlevsoi, nlevgrnd, nlayer, nlayert
     use elm_varcon       , only : pondmx, tfrz, watmin,rpi, secspday, nlvic, aquifer_water_baseline
     use column_varcon    , only : icol_roof, icol_road_imperv, icol_road_perv
     use elm_varctl       , only : use_vsfm, use_var_soil_thick, use_firn_percolation_and_compaction
     use SoilWaterMovementMod, only : zengdecker_2009_with_var_soil_thick
     use pftvarcon        , only : rsub_top_globalmax, rsub_top_globalmax_peat
     use LandunitType     , only : lun_pp
     use landunit_varcon  , only : istice_mec, istice
     use domainMod        , only : ldomain
     use ocn2lndType      , only : ocn2lnd_type 

     !
     ! !ARGUMENTS:
     type(bounds_type)        , intent(in)    :: bounds
     integer                  , intent(in)    :: num_hydrologyc       ! number of column soil points in column filter
     integer                  , intent(in)    :: num_urbanc           ! number of column urban points in column filter
     integer                  , intent(in)    :: filter_urbanc(:)     ! column filter for urban points
     integer                  , intent(in)    :: filter_hydrologyc(:) ! column filter for soil points
     type(soilstate_type)     , intent(in)    :: soilstate_vars
     type(soilhydrology_type) , intent(inout) :: soilhydrology_vars
     type(ocn2lnd_type)       , intent(in)    :: ocn2lnd_vars
     real(r8), intent(in)  :: dtime
     !
     ! !LOCAL VARIABLES:
     !character(len=32) :: subname = 'Drainage'           ! subroutine name
     integer  :: c,g,l,j,fc,i,t,tpeer,topi,topf,tlowest  ! indices
     integer  :: nlevbed                                 ! # layers to bedrock
     real(r8) :: xs(bounds%begc:bounds%endc)             ! water needed to bring soil moisture to watmin (mm)
     real(r8) :: dzmm(bounds%begc:bounds%endc,1:nlevgrnd) ! layer thickness (mm)
     integer  :: jwt(bounds%begc:bounds%endc)            ! index of the soil layer right above the water table (-)
     real(r8) :: rsub_bot(bounds%begc:bounds%endc)       ! subsurface runoff - bottom drainage (mm/s)
     real(r8) :: rsub_top(bounds%begc:bounds%endc)       ! subsurface runoff - topographic control (mm/s)
     real(r8) :: fff(bounds%begc:bounds%endc)            ! decay factor (m-1)
     real(r8) :: xsi(bounds%begc:bounds%endc)            ! excess soil water above saturation at layer i (mm)
     real(r8) :: xsia(bounds%begc:bounds%endc)           ! available pore space at layer i (mm)
     real(r8) :: xs1(bounds%begc:bounds%endc)            ! excess soil water above saturation at layer 1 (mm)
     real(r8) :: smpfz(1:nlevsoi)                        ! matric potential of layer right above water table (mm)
     real(r8) :: wtsub                                   ! summation of hk*dzmm for layers below water table (mm**2/s)
     real(r8) :: rous                                    ! aquifer yield (-)
     real(r8) :: wh                                      ! smpfz(jwt)-z(jwt) (mm)
     real(r8) :: wh_zwt                                  ! water head at the water table depth (mm)
     real(r8) :: ws                                      ! summation of pore space of layers below water table (mm)
     real(r8) :: s_node                                  ! soil wetness (-)
     real(r8) :: dzsum                                   ! summation of dzmm of layers below water table (mm)
     real(r8) :: icefracsum                              ! summation of icefrac*dzmm of layers below water table (-)
     real(r8) :: fracice_rsub(bounds%begc:bounds%endc)   ! fractional impermeability of soil layers (-)
     real(r8) :: ka                                      ! hydraulic conductivity of the aquifer (mm/s)
     real(r8) :: dza                                     ! fff*(zwt-z(jwt)) (-)
     real(r8) :: available_h2osoi_liq                    ! available soil liquid water in a layer
     real(r8) :: peat_aquifer_excess                     ! peat aquifer water returned to surface/runoff (mm)
     real(r8) :: rsub_top_max
     real(r8) :: rsub_top_zwt                            ! water-table depth used for regional drainage (m)
     real(r8) :: rsub_top_ref_elev                       ! drainage reference elevation (m)
     real(r8) :: rsub_top_outlet_depth                   ! outlet depth below shared hollow surface (m)
     real(r8) :: rsub_top_factor                         ! normalized water-table drainage response (-)
     real(r8) :: rsub_top_factor_denom                   ! normalization at the drainage outlet (-)
     real(r8) :: lowest_peat_elevation                   ! lowest active peat topounit surface (m)
     real(r8) :: h2osoi_vol
     real(r8) :: imped
     real(r8) :: rsub_top_tot
     real(r8) :: rsub_top_layer
     real(r8) :: qcharge_tot
     real(r8) :: qcharge_layer
     real(r8) :: theta_unsat
     real(r8) :: f_unsat
     real(r8) :: s_y
     integer  :: k,k_frz,k_perch
     real(r8) :: sat_lev
     real(r8) :: s1
     real(r8) :: s2
     real(r8) :: m
     real(r8) :: b
     real(r8) :: q_perch
     real(r8) :: q_perch_max
     real(r8) :: vol_ice
     real(r8) :: dsmax_tmp(bounds%begc:bounds%endc)       ! temporary variable for ARNO subsurface runoff calculation
     real(r8) :: rsub_tmp                 ! temporary variable for ARNO subsurface runoff calculation
     real(r8) :: frac                     ! temporary variable for ARNO subsurface runoff calculation
     real(r8) :: rel_moist                ! relative moisture, temporary variable
     real(r8) :: wtsub_vic                ! summation of hk*dzmm for layers in the third VIC layer
     real(r8) :: T1                       ! transmissivity of saturated portion of the soil column  (m^2/s)
     real(r8) :: T2                       ! transmissivity for the depth below the bottom-most layer(m^2/s)
     real(r8) :: f                        ! e-folding length representing the complexity of sediment-bedrock profile (Zeng et al., 2016) (m)
     integer  :: jtran                    ! from jth layer to count for transmissivity
     real(r8) :: dz_jtran                 
     logical  :: use_bog_drainage                       ! apply perched-bog regional drainage geometry
     logical  :: use_lowest_peat_outlet                 ! this topounit has the external peat outlet
     logical  :: disable_peat_perched                   ! suppress standard perched-table physics in peat columns
     real(r8), parameter :: aquifer_water_tol = 1.e-8_r8 ! tolerance for aquifer baseline overflow (mm)
     !-----------------------------------------------------------------------

     associate(                                                            &
          z                  =>    col_pp%z                                 , & ! Input:  [real(r8) (:,:) ] layer depth (m)
          zi                 =>    col_pp%zi                                , & ! Input:  [real(r8) (:,:) ] interface level below a "z" level (m)
          dz                 =>    col_pp%dz                                , & ! Input:  [real(r8) (:,:) ] layer depth (m)
          snl                =>    col_pp%snl                               , & ! Input:  [integer  (:)   ] number of snow layers
          nlev2bed           =>    col_pp%nlevbed                           , & ! Input:  [integer  (:)   ] number of layers to bedrock

          t_soisno           =>    col_es%t_soisno         , & ! Input:  [real(r8) (:,:) ] soil temperature (Kelvin)

          h2osfc             =>    col_ws%h2osfc            , & ! Input:  [real(r8) (:)   ] surface water (mm)

          bsw                =>    soilstate_vars%bsw_col                , & ! Input:  [real(r8) (:,:) ] Clapp and Hornberger "b"
          hksat              =>    soilstate_vars%hksat_col              , & ! Input:  [real(r8) (:,:) ] hydraulic conductivity at saturation (mm H2O /s)
          sucsat             =>    soilstate_vars%sucsat_col             , & ! Input:  [real(r8) (:,:) ] minimum soil suction (mm)
          watsat             =>    soilstate_vars%watsat_col             , & ! Input:  [real(r8) (:,:) ] volumetric soil water at saturation (porosity)
          eff_porosity       =>    soilstate_vars%eff_porosity_col       , & ! Input:  [real(r8) (:,:) ] effective porosity = porosity - vol_ice
          hk_l               =>    soilstate_vars%hk_l_col               , & ! Input:  [real(r8) (:,:) ] hydraulic conductivity (mm/s)
          smp_l              =>    soilstate_vars%smp_l_col              , & ! Input:  [real(r8) (:,:) ] soil matric potential (mm)

          depth              =>    soilhydrology_vars%depth_col          , & ! Input:  [real(r8) (:,:) ] VIC soil depth
          c_param            =>    soilhydrology_vars%c_param_col        , & ! Input:  [real(r8) (:)   ] baseflow exponent (Qb)
          Dsmax              =>    soilhydrology_vars%dsmax_col          , & ! Input:  [real(r8) (:)   ] max. velocity of baseflow (mm/day)
          max_moist          =>    soilhydrology_vars%max_moist_col      , & ! Input:  [real(r8) (:,:) ] maximum soil moisture (ice + liq)
          moist              =>    soilhydrology_vars%moist_col          , & ! Input:  [real(r8) (:,:) ] soil layer moisture (mm)
          Ds                 =>    soilhydrology_vars%ds_col             , & ! Input:  [real(r8) (:)   ] fracton of Dsmax where non-linear baseflow begins
          Wsvic              =>    soilhydrology_vars%Wsvic_col          , & ! Input:  [real(r8) (:)   ] fraction of maximum soil moisutre where non-liear base flow occurs
          icefrac            =>    soilhydrology_vars%icefrac_col        , & ! Output: [real(r8) (:,:) ] fraction of ice in layer
          hkdepth            =>    soilhydrology_vars%hkdepth_col        , & ! Input:  [real(r8) (:)   ] decay factor (m)
          frost_table        =>    soilhydrology_vars%frost_table_col    , & ! Input:  [real(r8) (:)   ] frost table depth (m)
          zwt                =>    soilhydrology_vars%zwt_col            , & ! Input:  [real(r8) (:)   ] water table depth (m)
          zwt_perched        =>    soilhydrology_vars%zwt_perched_col    , & ! Input:  [real(r8) (:)   ] perched water table depth (m)
          wa                 =>    soilhydrology_vars%wa_col             , & ! Input:  [real(r8) (:)   ] water in the unconfined aquifer (mm)
          ice                =>    soilhydrology_vars%ice_col            , & ! Input:  [real(r8) (:,:) ] soil layer moisture (mm)
          qcharge            =>    soilhydrology_vars%qcharge_col        , & ! Input:  [real(r8) (:)   ] aquifer recharge rate (mm/s)
          origflag           =>    soilhydrology_vars%origflag           , & ! Input:  logical
          h2osfcflag         =>    soilhydrology_vars%h2osfcflag         , & ! Input:  logical

          qflx_snwcp_liq     =>    col_wf%qflx_snwcp_liq     , & ! Output: [real(r8) (:)   ] excess rainfall due to snow capping (mm H2O /s) [+]
          qflx_snwcp_ice     =>    col_wf%qflx_snwcp_ice     , & ! Output: [real(r8) (:)   ] excess snowfall due to snow capping (mm H2O /s) [+]
          qflx_ice_runoff_xs =>    col_wf%qflx_ice_runoff_xs , & ! Output: solid runoff from excess ice in soil (mm H2O /s) [+]
          !qflx_dew_grnd      =>    col_wf%qflx_dew_grnd      , & ! Output: [real(r8) (:)   ] ground surface dew formation (mm H2O /s) [+]
          !qflx_dew_snow      =>    col_wf%qflx_dew_snow      , & ! Output: [real(r8) (:)   ] surface dew added to snow pack (mm H2O /s) [+]
          !qflx_sub_snow      =>    col_wf%qflx_sub_snow      , & ! Output: [real(r8) (:)   ] sublimation rate from snow pack (mm H2O /s) [+]
          qflx_drain         =>    col_wf%qflx_drain         , & ! Output: [real(r8) (:)   ] sub-surface runoff (mm H2O /s)
          qflx_qrgwl         =>    col_wf%qflx_qrgwl         , & ! Output: [real(r8) (:)   ] qflx_surf at glaciers, wetlands, lakes (mm H2O /s)
          qflx_rsub_sat      =>    col_wf%qflx_rsub_sat      , & ! Output: [real(r8) (:)   ] soil saturation excess [mm h2o/s]
          qflx_drain_perched =>    col_wf%qflx_drain_perched , & ! Output: [real(r8) (:)   ] perched wt sub-surface runoff (mm H2O /s)
          qflx_lnd2ocn       =>    col_wf%qflx_lnd2ocn       , & ! Output: [real(r8) (:)   ] lateral flow from lnd to ocn (mm H2O /s)

          h2osoi_liq         =>    col_ws%h2osoi_liq        , & ! Output: [real(r8) (:,:) ] liquid water (kg/m2)
          h2osoi_ice         =>    col_ws%h2osoi_ice          & ! Output: [real(r8) (:,:) ] ice lens (kg/m2)
          )


       ! Convert layer thicknesses from m to mm

        do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          nlevbed = nlev2bed(c)
          do j = 1,nlevbed
             dzmm(c,j) = dz(c,j)*1.e3_r8

             vol_ice = min(watsat(c,j), h2osoi_ice(c,j)/(dz(c,j)*denice))
             icefrac(c,j) = min(1._r8,vol_ice/watsat(c,j))
          end do
       end do

       ! Initial set

       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          qflx_drain(c)    = 0._r8
          qflx_lnd2ocn(c)  = 0._r8
          rsub_bot(c)      = 0._r8
          qflx_rsub_sat(c) = 0._r8
          rsub_top(c)      = 0._r8
          fracice_rsub(c)  = 0._r8
          qflx_qrgwl(c)    = 0._r8
       end do

       ! The layer index of the first unsaturated layer, i.e., the layer right above
       ! the water table

       do fc = 1, num_hydrologyc !TODO: introduce a filter for coastline grid cells
          c = filter_hydrologyc(fc)
          g = col_pp%gridcell(c)
          nlevbed = nlev2bed(c)
          jwt(c) = nlevbed
          ! allow jwt to equal zero when zwt is in top layer
          do j = 1,nlevbed
             if (zwt(c) <= zi(c,j)) then
                if (zengdecker_2009_with_var_soil_thick .and. zwt(c) == zi(c,nlevbed)) then
                   exit
                else
                   jwt(c) = j-1
                   exit
                end if
             end if
          enddo
       end do

       ! The standard lower-boundary formulation treats aquifer_water_baseline
       ! as the maximum implicit aquifer store. Peat columns can receive water
       ! from lateral exchange as well as vertical recharge, so return any
       ! excess to the explicitly represented surface reservoir. This keeps
       ! the transfer conservative and leaves non-peat columns unchanged.
       if (use_humhol) then
          do fc = 1, num_hydrologyc
             c = filter_hydrologyc(fc)
             t = col_pp%topounit(c)
             if (top_pp%peat_depth(t) <= 0._r8) cycle

             peat_aquifer_excess = max(0._r8, wa(c) - aquifer_water_baseline)
             if (peat_aquifer_excess > aquifer_water_tol) then
                wa(c) = wa(c) - peat_aquifer_excess
                if (h2osfcflag == 1) then
                   h2osfc(c) = h2osfc(c) + peat_aquifer_excess
                else
                   qflx_qrgwl(c) = qflx_qrgwl(c) + peat_aquifer_excess/dtime
                end if
             end if
          end do
       end if

       rous = 0.2_r8

       !==  BASEFLOW ==================================================
       ! perched water table code
       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          nlevbed = nlev2bed(c)
          t = col_pp%topounit(c)
          disable_peat_perched = use_humhol .and. top_pp%peat_depth(t) > 0._r8

          !  specify maximum drainage rate
          q_perch_max = 1.e-5_r8 * sin(col_pp%topo_slope(c) * (rpi/180._r8))

          ! if layer containing water table is frozen, compute the following:
          !     frost table, perched water table, and drainage from perched saturated layer

          ! define frost table as first frozen layer with unfrozen layer above it
          if(t_soisno(c,1) > tfrz) then
             k_frz=nlevbed
          else
             k_frz=1
          endif

          do k=2, nlevbed
             if (t_soisno(c,k-1) > tfrz .and. t_soisno(c,k) <= tfrz) then
                k_frz=k
                exit
             endif
          enddo

          frost_table(c)=z(c,k_frz)

          ! initialize perched water table to frost table, and qflx_drain_perched(c) to zero
          zwt_perched(c)=frost_table(c)
          if (disable_peat_perched) zwt_perched(c) = spval
          qflx_drain_perched(c) = 0._r8

          !===================  water table above frost table  =============================
          ! if water table is above frost table, do not use topmodel baseflow formulation

          if (.not. disable_peat_perched .and. &
               zwt(c) < frost_table(c) .and. t_soisno(c,k_frz) <= tfrz &
               .and. origflag == 0) then
             ! compute drainage from perched saturated region
             wtsub = 0._r8
             q_perch = 0._r8
             do k = jwt(c)+1, k_frz
                imped=10._r8**(-soil_ice_impedance_exponent * &
                     (0.5_r8*(icefrac(c,k)+icefrac(c,min(nlevbed, k+1)))))
                q_perch = q_perch + imped*hksat(c,k)*dzmm(c,k)
                wtsub = wtsub + dzmm(c,k)
             end do
             if (wtsub > 0._r8) q_perch = q_perch/wtsub

             qflx_drain_perched(c) = q_perch_max * q_perch &
                  *(frost_table(c) - zwt(c))

             ! remove drainage from perched saturated layers
             rsub_top_tot = -  qflx_drain_perched(c) * dtime
             do k = jwt(c)+1, k_frz
                rsub_top_layer=max(rsub_top_tot,-(h2osoi_liq(c,k)-watmin))
                rsub_top_layer=min(rsub_top_layer,0._r8)
                if (use_vsfm) then
                   rsub_top_layer = 0._r8
                endif
                rsub_top_tot = rsub_top_tot - rsub_top_layer

                h2osoi_liq(c,k) = h2osoi_liq(c,k) + rsub_top_layer

                if (rsub_top_tot >= 0.) then
                   zwt(c) = zwt(c) - rsub_top_layer/eff_porosity(c,k)/1000._r8
                   exit
                else
                   zwt(c) = zi(c,k)
                endif
             enddo

             ! if rsub_top_tot is greater than available water (above frost table),
             !     then decrease qflx_drain_perched by residual amount for water balance
             qflx_drain_perched(c) = qflx_drain_perched(c) + rsub_top_tot/dtime

             !-- recompute jwt  ---------------------------------------------------------
             ! allow jwt to equal zero when zwt is in top layer
             jwt(c) = nlevbed
             do j = 1,nlevbed
                if(zwt(c) <= zi(c,j)) then
                   if (zengdecker_2009_with_var_soil_thick .and. zwt(c) == zi(c,nlevbed)) then
                      exit
                   else
                      jwt(c) = j-1
                      exit
                   end if
                end if
             enddo
          else
             !===================  water table below frost table  =============================
             !--  compute possible perched water table *and* groundwater table afterwards
             ! locate perched water table from bottom up starting at frost table
             ! sat_lev is an arbitrary saturation level used to determine perched water table
             sat_lev=0.9

             k_perch=1
             do k=k_frz,1,-1
                h2osoi_vol = h2osoi_liq(c,k)/(dz(c,k)*denh2o) &
                     + h2osoi_ice(c,k)/(dz(c,k)*denice)

                if (h2osoi_vol/watsat(c,k) <= sat_lev) then
                   k_perch=k
                   exit
                endif
             enddo

             ! if frost_table = nlevsoi, only compute perched water table if frozen
             if (t_soisno(c,k_frz) > tfrz) k_perch=k_frz

             ! if perched water table exists
             if (.not. disable_peat_perched .and. k_frz > k_perch) then
                ! interpolate between k_perch and k_perch+1 to find perched water table height
                s1 = (h2osoi_liq(c,k_perch)/(dz(c,k_perch)*denh2o) &
                     + h2osoi_ice(c,k_perch)/(dz(c,k_perch)*denice))/watsat(c,k_perch)
                s2 = (h2osoi_liq(c,k_perch+1)/(dz(c,k_perch+1)*denh2o) &
                     + h2osoi_ice(c,k_perch+1)/(dz(c,k_perch+1)*denice))/watsat(c,k_perch+1)

                m=(z(c,k_perch+1)-z(c,k_perch))/(s2-s1)
                b=z(c,k_perch+1)-m*s2
                zwt_perched(c)=max(0._r8,m*sat_lev+b)

                ! compute drainage from perched saturated region
                wtsub = 0._r8
                q_perch = 0._r8
                do k = k_perch, k_frz
                   imped=10._r8**(-soil_ice_impedance_exponent * &
                        (0.5_r8*(icefrac(c,k)+icefrac(c,min(nlevbed, k+1)))))
                   q_perch = q_perch + imped*hksat(c,k)*dzmm(c,k)
                   wtsub = wtsub + dzmm(c,k)
                end do
                if (wtsub > 0._r8) q_perch = q_perch/wtsub

                qflx_drain_perched(c) = q_perch_max * q_perch &
                     *(frost_table(c) - zwt_perched(c))

                ! no perched water table drainage if using original formulation
                if(origflag == 1) qflx_drain_perched(c) = 0._r8

                ! remove drainage from perched saturated layers
                rsub_top_tot = -  qflx_drain_perched(c) * dtime
                do k = k_perch+1, k_frz
                   rsub_top_layer=max(rsub_top_tot,-(h2osoi_liq(c,k)-watmin))
                   rsub_top_layer=min(rsub_top_layer,0._r8)
                   if (use_vsfm) rsub_top_layer = 0._r8
                   rsub_top_tot = rsub_top_tot - rsub_top_layer

                   h2osoi_liq(c,k) = h2osoi_liq(c,k) + rsub_top_layer

                   if (rsub_top_tot >= 0.) then
                      zwt_perched(c) = zwt_perched(c) - rsub_top_layer/eff_porosity(c,k)/1000._r8
                      exit
                   else
                      zwt_perched(c) = zi(c,k)
                   endif

                enddo

                ! if rsub_top_tot is greater than available water (above frost table),
                !     then decrease qflx_drain_perched by residual amount for water balance
                qflx_drain_perched(c) = qflx_drain_perched(c) + rsub_top_tot/dtime

             else
                qflx_drain_perched(c) = 0._r8
             endif !k_frz > k_perch

             !-- Topographic runoff  ----------------------------------------------------------------------
             fff(c)         = 1._r8/ hkdepth(c)
             dzsum = 0._r8
             icefracsum = 0._r8
             do j = max(jwt(c),1), nlevbed
                dzsum  = dzsum + dzmm(c,j)
                icefracsum = icefracsum + icefrac(c,j) * dzmm(c,j)
             end do
             ! add ice impedance factor to baseflow
             if(origflag == 1) then
                if (use_vichydro) then
#ifndef _OPENACC
                   call endrun(msg="VICHYDRO is not available for origflag=1"//errmsg(__FILE__, __LINE__))
#endif
                else
                   fracice_rsub(c) = max(0._r8,exp(-3._r8*(1._r8-(icefracsum/dzsum))) &
                        - exp(-3._r8))/(1.0_r8-exp(-3._r8))
                   imped=(1._r8 - fracice_rsub(c))
                   rsub_top_max = 5.5e-3_r8
                end if
             else
                if (use_vichydro) then
                   imped=10._r8**(-soil_ice_impedance_exponent * &
                        min(1.0_r8,ice(c,nlayer)/max_moist(c,nlayer)))
                   dsmax_tmp(c) = Dsmax(c) * dtime/ secspday !mm/day->mm/dtime
                   rsub_top_max = dsmax_tmp(c)
                else
                   imped=10._r8**(-soil_ice_impedance_exponent*(icefracsum/dzsum))
                   rsub_top_max = min(10._r8 * sin((rpi/180.) * col_pp%topo_slope(c)), &
                        merge(rsub_top_globalmax_peat, rsub_top_globalmax, &
                        use_humhol .and. top_pp%peat_depth(col_pp%topounit(c)) > 0._r8))
                end if
             endif

             ! Bog baseflow is controlled by a shared regional reference rather
             ! than depth below each microtopographic surface independently.
             ! Normally this retains the historical highest-surface reference.
             ! When use_fen_bog_drainage is enabled, all peat topounits share a
             ! lagg outlet referenced to the hollow (lowest active bog surface).
             ! This includes a nominal fen without relabeling it as a bog for
             ! saturation, vegetation, or lateral-routing behavior.
             g = col_pp%gridcell(c)
             t = col_pp%topounit(c)
             use_bog_drainage = use_humhol .and. top_pp%peat_depth(t) > 0._r8 .and. &
                  (top_pp%is_bog(t) .or. use_fen_bog_drainage)
             use_lowest_peat_outlet = .false.
             if (use_lowest_topounit_ksat_drainage .and. use_bog_drainage) then
                tlowest = t
                lowest_peat_elevation = huge(1._r8)
                do tpeer = grc_pp%topi(g), grc_pp%topf(g)
                   if (top_pp%active(tpeer) .and. top_pp%peat_depth(tpeer) > 0._r8) then
                      if (top_pp%elevation(tpeer) < lowest_peat_elevation) then
                         lowest_peat_elevation = top_pp%elevation(tpeer)
                         tlowest = tpeer
                      end if
                   end if
                end do
                use_lowest_peat_outlet = (t == tlowest)
             end if
             if (use_bog_drainage .and. peat_drainage_decay_depth > 0._r8) &
                  fff(c) = 1._r8 / peat_drainage_decay_depth
             rsub_top_zwt = zwt(c)
             rsub_top_outlet_depth = 0._r8
             if (use_bog_drainage .and. grc_pp%ntopounits(g) > 1) then
                topi = grc_pp%topi(g)
                topf = grc_pp%topf(g)
                if (use_fen_bog_drainage) then
                   rsub_top_ref_elev = huge(1._r8)
                   do tpeer = topi, topf
                      if (top_pp%active(tpeer) .and. top_pp%is_bog(tpeer)) then
                         rsub_top_ref_elev = min(rsub_top_ref_elev, top_pp%elevation(tpeer))
                      end if
                   end do
                   if (rsub_top_ref_elev > 0.5_r8 * huge(1._r8)) rsub_top_ref_elev = top_pp%elevation(t)
                   rsub_top_outlet_depth = top_pp%drainage_outlet_depth(t)
                else
                   rsub_top_ref_elev = top_pp%elevation(t)
                   do tpeer = topi, topf
                      if (top_pp%active(tpeer)) then
                         rsub_top_ref_elev = max(rsub_top_ref_elev, top_pp%elevation(tpeer))
                      end if
                   end do
                end if
                rsub_top_zwt = max(0._r8, zwt(c) + rsub_top_ref_elev - top_pp%elevation(t))
             end if
             if (use_lowest_topounit_ksat_drainage .and. use_bog_drainage) then
                ! The prescribed outlet is below the lowest bog surface; convert
                ! that elevation to a depth below the actual outlet topounit.
                rsub_top_outlet_depth = top_pp%drainage_outlet_depth(t)
                if (grc_pp%ntopounits(g) > 1) then
                   rsub_top_outlet_depth = max(0._r8, rsub_top_outlet_depth + &
                        top_pp%elevation(t) - rsub_top_ref_elev)
                end if
             end if

             if (use_fen_bog_drainage .and. .not. use_lowest_topounit_ksat_drainage .and. &
                  rsub_top_outlet_depth > 0._r8) then
                rsub_top_factor_denom = 1._r8 - exp(-fff(c) * rsub_top_outlet_depth)
                rsub_top_factor = (exp(-fff(c) * rsub_top_zwt) - &
                     exp(-fff(c) * rsub_top_outlet_depth)) / rsub_top_factor_denom
                rsub_top_factor = max(0._r8, min(1._r8, rsub_top_factor))
             end if
             if (use_vichydro) then
                ! ARNO model for the bottom soil layer (based on bottom soil layer
                ! moisture from previous time step
                ! use watmin instead for resid_moist to be consistent with default hydrology
                rel_moist = (moist(c,nlayer) - watmin)/(max_moist(c,nlayer)-watmin)
                frac = (Ds(c) * rsub_top_max )/Wsvic(c)
                rsub_tmp = (frac * rel_moist)/dtime
                if(rel_moist > Wsvic(c))then
                   frac = (rel_moist - Wsvic(c))/(1.0_r8 - Wsvic(c))
                   rsub_tmp = rsub_tmp + (rsub_top_max * (1.0_r8 - Ds(c)/Wsvic(c)) *frac**c_param(c))/dtime
                end if
                rsub_top(c) = imped * rsub_tmp
                ! make sure baseflow isn't negative
                rsub_top(c) = max(0._r8, rsub_top(c))
             else

                if (jwt(c) == nlevbed .and. zengdecker_2009_with_var_soil_thick) then
                   rsub_top(c)    = 0._r8
                else
                   if (use_lowest_topounit_ksat_drainage .and. use_bog_drainage) then
                      rsub_top(c) = 0._r8
                      if (use_lowest_peat_outlet .and. zwt(c) < rsub_top_outlet_depth) then
                         j = max(1, min(jwt(c)+1, nlevbed))
                         rsub_top_factor = min(1._r8, max(0._r8, hksat(c,j)) / &
                              max(hksat(c,1), tiny(1._r8)))
                         rsub_top(c) = imped * rsub_top_globalmax_peat * rsub_top_factor
                      end if
                   else if (use_fen_bog_drainage .and. rsub_top_outlet_depth > 0._r8) then
                      rsub_top(c) = imped * rsub_top_max * rsub_top_factor
                   else
                      ! Retain the original expression when the optional shared
                      ! outlet is disabled so non-SPRUCE configurations remain BFB.
                      rsub_top(c) = imped * rsub_top_max* exp(-fff(c)*rsub_top_zwt)
                   end if
                end if

             end if

             if (use_vsfm) rsub_top(c) = 0._r8

             ! Optional deep seepage from saturated bog peat. Add it before the
             ! existing layer-by-layer withdrawal so the realized flux is
             ! limited by available liquid water and enters QDRAI consistently.
             if (peat_bog_deep_seepage_rate > 0._r8 .and. use_humhol .and. &
                  top_pp%is_bog(t) .and. top_pp%peat_depth(t) > 0._r8 .and. &
                  jwt(c) < nlevbed .and. .not. use_vsfm) then
                rsub_top(c) = rsub_top(c) + peat_bog_deep_seepage_rate / secspday
             end if

             ! use analytical expression for aquifer specific yield
             rous = watsat(c,nlevbed) &
                  * ( 1. - (1.+1.e3*zwt(c)/sucsat(c,nlevbed))**(-1./bsw(c,nlevbed)))
             rous=max(rous,0.02_r8)

             !--  water table is below the soil column  --------------------------------------
             if(jwt(c) == nlevbed) then
               if (zengdecker_2009_with_var_soil_thick) then
                 if (-1._r8 * smp_l(c,nlevbed) < 0.5_r8 * dzmm(c,nlevbed)) then
                    zwt(c) = z(c,nlevbed) - (smp_l(c,nlevbed) / 1000._r8)
                 end if
                 rsub_top_zwt = zwt(c)
                 if (use_bog_drainage .and. grc_pp%ntopounits(g) > 1) then
                    rsub_top_zwt = max(0._r8, zwt(c) + rsub_top_ref_elev - top_pp%elevation(t))
                 end if
                 if (use_fen_bog_drainage .and. .not. use_lowest_topounit_ksat_drainage .and. &
                      rsub_top_outlet_depth > 0._r8) then
                    rsub_top_factor = (exp(-fff(c) * rsub_top_zwt) - &
                         exp(-fff(c) * rsub_top_outlet_depth)) / rsub_top_factor_denom
                    rsub_top_factor = max(0._r8, min(1._r8, rsub_top_factor))
                 end if
                 if (use_lowest_topounit_ksat_drainage .and. use_bog_drainage) then
                    rsub_top(c) = 0._r8
                    if (use_lowest_peat_outlet .and. zwt(c) < rsub_top_outlet_depth) then
                       j = nlevbed
                       do i = 1,nlevbed
                          if (zwt(c) <= zi(c,i)) then
                             j = i
                             exit
                          end if
                       end do
                       rsub_top_factor = min(1._r8, max(0._r8, hksat(c,j)) / &
                            max(hksat(c,1), tiny(1._r8)))
                       rsub_top(c) = imped * rsub_top_globalmax_peat * rsub_top_factor
                    end if
                 else if (use_fen_bog_drainage .and. rsub_top_outlet_depth > 0._r8) then
                    rsub_top(c) = imped * rsub_top_max * rsub_top_factor
                 else
                    rsub_top(c) = imped * rsub_top_max * exp(-fff(c) * rsub_top_zwt)
                 end if
                 rsub_top_tot = - rsub_top(c) * dtime
                 s_y = watsat(c,nlevbed) &
                     * ( 1. - (1.+1.e3*zwt(c)/sucsat(c,nlevbed))**(-1./bsw(c,nlevbed)))
                 s_y=max(s_y,0.02_r8)
                 rsub_top_layer=max(rsub_top_tot,-(s_y*(zi(c,nlevbed) - zwt(c))*1.e3_r8))
                 rsub_top_layer=min(rsub_top_layer,0._r8)
                 h2osoi_liq(c,nlevbed) = h2osoi_liq(c,nlevbed) + rsub_top_layer
                 rsub_top_tot = rsub_top_tot - rsub_top_layer
                 if (rsub_top_tot >= 0._r8) then
                    zwt(c) = zwt(c) - rsub_top_layer/s_y/1000._r8
                 else
                    zwt(c) = zi(c,nlevbed)
                 end if
                 if (rsub_top_tot < 0.) then
                   rsub_top(c) = rsub_top(c) + rsub_top_tot / dtime
                   rsub_top_tot = 0.
                 end if

                else
                   wa(c)  = wa(c) - rsub_top(c) * dtime
                   zwt(c)     = zwt(c) + (rsub_top(c) * dtime)/1000._r8/rous
                   h2osoi_liq(c,nlevsoi) = h2osoi_liq(c,nlevsoi) + max(0._r8,(wa(c)-5000._r8))
                   wa(c)  = min(wa(c), 5000._r8)
                end if
             else
                !-- water table within soil layers 1-9  -------------------------------------
                !============================== RSUB_TOP =========================================
                !--  Now remove water via rsub_top
                rsub_top_tot = - rsub_top(c) * dtime
                !should never be positive... but include for completeness
                if(rsub_top_tot > 0.) then !rising water table
#ifndef _OPENACC
                   call endrun(msg="RSUB_TOP IS POSITIVE in Drainage!"//errmsg(__FILE__, __LINE__))
#endif
                else ! deepening water table
                   if (use_vichydro) then
                      wtsub_vic = 0._r8
                      do j = (nlvic(1)+nlvic(2)+1), nlevbed
                         wtsub_vic = wtsub_vic + hk_l(c,j)*dzmm(c,j)
                      end do

                      do j = (nlvic(1)+nlvic(2)+1), nlevbed
                         rsub_top_layer=max(rsub_top_tot, rsub_top_tot*hk_l(c,j)*dzmm(c,j)/wtsub_vic)
                         rsub_top_layer=min(rsub_top_layer,0._r8)
                         if (use_vsfm) rsub_top_layer = 0._r8
                         h2osoi_liq(c,j) = h2osoi_liq(c,j) + rsub_top_layer
                         rsub_top_tot = rsub_top_tot - rsub_top_layer
                      end do
                   else
                      do j = jwt(c)+1, nlevbed
                         ! use analytical expression for specific yield
                         s_y = watsat(c,j) &
                              * ( 1. - (1.+1.e3*zwt(c)/sucsat(c,j))**(-1./bsw(c,j)))
                         s_y=max(s_y,0.02_r8)

                         rsub_top_layer=max(rsub_top_tot,-(s_y*(zi(c,j) - zwt(c))*1.e3))
                         rsub_top_layer=min(rsub_top_layer,0._r8)
                         if (use_vsfm) rsub_top_layer = 0._r8
                         h2osoi_liq(c,j) = h2osoi_liq(c,j) + rsub_top_layer

                         rsub_top_tot = rsub_top_tot - rsub_top_layer

                         if (rsub_top_tot >= 0.) then
                            zwt(c) = zwt(c) - rsub_top_layer/s_y/1000._r8

                            exit
                         else
                            zwt(c) = zi(c,j)
                         endif
                      enddo
                   end if

                   !--  remove residual rsub_top  ---------------------------------------------
                   if (zengdecker_2009_with_var_soil_thick) then
                      if (rsub_top_tot < 0.) then
                         rsub_top(c) = rsub_top(c) + rsub_top_tot / dtime
                         rsub_top_tot = 0._r8
                      end if
                   else
                      zwt(c) = zwt(c) - rsub_top_tot/1000._r8/rous
                      wa(c) = wa(c) + rsub_top_tot
                   end if
                endif

                !-- recompute jwt  ---------------------------------------------------------
                ! allow jwt to equal zero when zwt is in top layer
                jwt(c) = nlevbed
                do j = 1,nlevbed
                   if(zwt(c) <= zi(c,j)) then
                      if (zengdecker_2009_with_var_soil_thick .and. zwt(c) == zi(c,nlevbed)) then
                         exit
                      else
                         jwt(c) = j-1
                         exit
                      end if
                   end if
                enddo
             end if! end of jwt if construct

             zwt(c) = max(0.0_r8,zwt(c))
             zwt(c) = min(80._r8,zwt(c))

          endif

       end do

       if (use_ocn_lnd_one_way) then
          call Drainage_To_OCN(bounds, num_hydrologyc, filter_hydrologyc,         &
               soilhydrology_vars, soilstate_vars, ocn2lnd_vars, dtime)

          !-- recompute jwt for following calculations  ---------------------------------
          ! allow jwt to equal zero when zwt is in top layer
          do fc = 1, num_hydrologyc
             c = filter_hydrologyc(fc)
             nlevbed = nlev2bed(c)
             jwt(c) = nlevbed
             do j = 1,nlevbed
                if(zwt(c) <= zi(c,j)) then
                   if (zengdecker_2009_with_var_soil_thick .and. zwt(c) == zi(c,nlevbed)) then
                      exit
                   else
                      jwt(c) = j-1
                      exit
                   end if
                end if
             enddo
             zwt(c) = max(0.0_r8,zwt(c))
             zwt(c) = min(80._r8,zwt(c))
          enddo

       endif

       !  excessive water above saturation added to the above unsaturated layer like a bucket
       !  if column fully saturated, excess water goes to runoff

       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          nlevbed = nlev2bed(c)

          do j = nlevbed,2,-1
             xsi(c)            = max(h2osoi_liq(c,j)-eff_porosity(c,j)*dzmm(c,j),0._r8)
             if (use_vsfm) then
                xsi(c) = 0._r8
             else
                h2osoi_liq(c,j)   = min(eff_porosity(c,j)*dzmm(c,j), h2osoi_liq(c,j))
                h2osoi_liq(c,j-1) = h2osoi_liq(c,j-1) + xsi(c)
             endif
          end do
       end do

       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          l = col_pp%landunit(c)

          !scs: watmin addition to fix water balance errors
          xs1(c)          = max(max(h2osoi_liq(c,1)-watmin,0._r8)- &
               max(0._r8,(pondmx+watsat(c,1)*dzmm(c,1)-h2osoi_ice(c,1)-watmin)),0._r8)
          if (use_vsfm) xs1(c) = 0._r8
          h2osoi_liq(c,1) = h2osoi_liq(c,1) - xs1(c)

          if (lun_pp%urbpoi(l)) then
             qflx_rsub_sat(c)     = xs1(c) / dtime
          else
             if(h2osfcflag == 1) then
                ! send this water up to h2osfc rather than sending to drainage
                h2osfc(c) = h2osfc(c) + xs1(c)
                qflx_rsub_sat(c)     = 0._r8
             else
                ! use original code to send water to drainage (non-h2osfc case)
                qflx_rsub_sat(c)     = xs1(c) / dtime
             endif
          endif

          if (use_vsfm) qflx_rsub_sat(c) = 0._r8

          ! add in ice check
          xs1(c)          = max(max(h2osoi_ice(c,1),0._r8)-max(0._r8,(pondmx+watsat(c,1)*dzmm(c,1)-h2osoi_liq(c,1))),0._r8)
          h2osoi_ice(c,1) = min(max(0._r8,pondmx+watsat(c,1)*dzmm(c,1)-h2osoi_liq(c,1)), h2osoi_ice(c,1))
          if ( (lun_pp%itype(l) == istice .or. lun_pp%itype(l) == istice_mec) .or. (.not. use_firn_percolation_and_compaction)) then
                qflx_snwcp_ice(c) = qflx_snwcp_ice(c) + xs1(c) / dtime
          else
                qflx_ice_runoff_xs(c) = qflx_ice_runoff_xs(c) + xs1(c) / dtime
          endif
       end do

       ! Limit h2osoi_liq to be greater than or equal to watmin.
       ! Get water needed to bring h2osoi_liq equal watmin from lower layer.
       ! If insufficient water in soil layers, get from aquifer water

       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          nlevbed = nlev2bed(c)
          do j = 1, nlevbed-1
             if (h2osoi_liq(c,j) < watmin) then
                xs(c) = watmin - h2osoi_liq(c,j)
                ! deepen water table if water is passed from below zwt layer
                if(j == jwt(c)) then
                   zwt(c) = zwt(c) + xs(c)/eff_porosity(c,j)/1000._r8
                endif
             else
                xs(c) = 0._r8
             end if
             h2osoi_liq(c,j  ) = h2osoi_liq(c,j  ) + xs(c)
             h2osoi_liq(c,j+1) = h2osoi_liq(c,j+1) - xs(c)
          end do
       end do

       ! Get water for bottom layer from layers above if possible
       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          nlevbed = nlev2bed(c)
          j = nlevbed
          if (h2osoi_liq(c,j) < watmin) then
             xs(c) = watmin-h2osoi_liq(c,j)
             searchforwater: do i = nlevbed-1, 1, -1
                available_h2osoi_liq = max(h2osoi_liq(c,i)-watmin-xs(c),0._r8)
                if (available_h2osoi_liq >= xs(c)) then
                   h2osoi_liq(c,j) = h2osoi_liq(c,j) + xs(c)
                   h2osoi_liq(c,i) = h2osoi_liq(c,i) - xs(c)
                   xs(c) = 0._r8
                   exit searchforwater
                else
                   h2osoi_liq(c,j) = h2osoi_liq(c,j) + available_h2osoi_liq
                   h2osoi_liq(c,i) = h2osoi_liq(c,i) - available_h2osoi_liq
                   xs(c) = xs(c) - available_h2osoi_liq
                end if
             end do searchforwater
          else
             xs(c) = 0._r8
          end if
          ! Needed in case there is no water to be found
          h2osoi_liq(c,j) = h2osoi_liq(c,j) + xs(c)
          ! Instead of removing water from aquifer where it eventually
          ! shows up as excess drainage to the ocean, take it back out of
          ! drainage
          rsub_top(c) = rsub_top(c) - xs(c)/dtime

       end do

       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)

          ! Sub-surface runoff and drainage

          qflx_drain(c) = qflx_rsub_sat(c) + rsub_top(c)

          ! Add the snow-capping imbalance without overwriting other qrgwl
          ! terms such as peat aquifer overflow.
          qflx_qrgwl(c) = qflx_qrgwl(c) + qflx_snwcp_liq(c)

       end do

       ! No drainage for urban columns (except for pervious road as computed above)

       do fc = 1, num_urbanc
          c = filter_urbanc(fc)
          if (col_pp%itype(c) /= icol_road_perv) then
             qflx_drain(c)   = 0._r8
             qflx_lnd2ocn(c) = 0._r8
             ! This must be done for roofs and impervious road (walls will be zero)
             qflx_qrgwl(c)   = qflx_snwcp_liq(c)
          end if
       end do

     end associate

   end subroutine Drainage

   !-----------------------------------------------------------------------
   subroutine Drainage_To_OCN(bounds, num_hydrologyc, filter_hydrologyc,      &
        soilhydrology_vars, soilstate_vars, ocn2lnd_vars, dtime)
     !
     ! !DESCRIPTION:
     ! Calculate subsurface drainage
     !
     ! !USES:
      !$acc routine seq
     use elm_varpar       , only : nlevsoi, nlevgrnd, nlayer, nlayert
     use elm_varcon       , only : pondmx, tfrz, watmin,rpi, secspday, nlvic
     use pftvarcon        , only : rsub_top_globalmax
     use domainMod        , only : ldomain
     use ocn2lndType      , only : ocn2lnd_type 
     use SoilWaterMovementMod, only : zengdecker_2009_with_var_soil_thick
     !
     ! !ARGUMENTS:
     type(bounds_type)        , intent(in)    :: bounds
     integer                  , intent(in)    :: num_hydrologyc       ! number of column soil points in column filter
     integer                  , intent(in)    :: filter_hydrologyc(:) ! column filter for soil points
     type(soilstate_type)     , intent(in)    :: soilstate_vars
     type(soilhydrology_type) , intent(inout) :: soilhydrology_vars
     type(ocn2lnd_type)       , intent(in)    :: ocn2lnd_vars
     real(r8)                 , intent(in)    :: dtime
     !
     ! !LOCAL VARIABLES:
     !character(len=32) :: subname = 'Drainage_To_OCN'    ! subroutine name
     integer  :: c,g,j,fc,i                               ! indices
     integer  :: nlevbed                                  ! # layers to bedrock
     integer  :: jwt(bounds%begc:bounds%endc)             ! index of the soil layer right above the water table (-)
     integer  :: jss(bounds%begc:bounds%endc)             ! index of the soil layer right above the sea surface height
     real(r8) :: dzsum, icefracsum, imped
     real(r8) :: T1                       ! transmissivity of saturated portion of the soil column  (m^2/s)
     real(r8) :: T2                       ! transmissivity for the depth below the bottom-most layer(m^2/s)
     real(r8) :: f                        ! e-folding length representing the complexity of sediment-bedrock profile (Zeng et al., 2016) (m)
     real(r8) :: head                     ! water head between WTD and SSH (m)
     integer  :: jtran                    ! from jth layer to count for transmissivity
     real(r8) :: dz_jtran, lateral_tot, lateral_layer, rous, s_y, h2osoi_left_vol          
     !-----------------------------------------------------------------------

     associate(                                                  &
          z                  =>    col_pp%z                      , & ! Input:  [real(r8) (:,:) ] layer depth (m)
          zi                 =>    col_pp%zi                     , & ! Input:  [real(r8) (:,:) ] interface level below a "z" level (m)
          dz                 =>    col_pp%dz                     , & ! Input:  [real(r8) (:,:) ] layer depth (m)
          nlev2bed           =>    col_pp%nlevbed                , & ! Input:  [integer  (:)   ] number of layers to bedrock
          bsw                =>    soilstate_vars%bsw_col        , & ! Input:  [real(r8) (:,:) ] Clapp and Hornberger "b"
          hksat              =>    soilstate_vars%hksat_col      , & ! Input:  [real(r8) (:,:) ] hydraulic conductivity at saturation (mm H2O /s)
          sucsat             =>    soilstate_vars%sucsat_col     , & ! Input:  [real(r8) (:,:) ] minimum soil suction (mm)
          watsat             =>    soilstate_vars%watsat_col     , & ! Input:  [real(r8) (:,:) ] volumetric soil water at saturation (porosity)
          cellclay_col       =>    soilstate_vars%cellclay_col   , & ! Input:  [real(r8) (:,:) ] clay percentage
          zwt                =>    soilhydrology_vars%zwt_col    , & ! Output: [real(r8) (:)   ] water table depth (m)
          wa                 =>    soilhydrology_vars%wa_col     , & ! Output: [real(r8) (:)   ] water in the unconfined aquifer (mm)
          icefrac            =>    soilhydrology_vars%icefrac_col, & ! Input:  [real(r8) (:,:) ] fraction of ice in layer
          qflx_lnd2ocn       =>    col_wf%qflx_lnd2ocn           , & ! Output: [real(r8) (:)   ] lateral flow from lnd to ocn (mm H2O /s)
          h2osoi_ice         =>    col_ws%h2osoi_ice             , &
          h2osoi_liq         =>    col_ws%h2osoi_liq               & ! Output: [real(r8) (:,:) ] liquid water (kg/m2)
          )

       do fc = 1, num_hydrologyc !TODO: introduce a filter for coastline grid cells
          c = filter_hydrologyc(fc)
          g = col_pp%gridcell(c)
          nlevbed = nlev2bed(c)

          jwt(c) = nlevbed
          ! allow jwt to equal zero when zwt is in top layer
          do j = 1,nlevbed
             if (zwt(c) <= zi(c,j)) then
                if (zengdecker_2009_with_var_soil_thick .and. zwt(c) == zi(c,nlevbed)) then
                   exit
                else
                   jwt(c) = j-1
                   exit
                end if
             end if
          enddo

          jss(c) = nlevbed
          do j = nlevbed,1,-1
             if(ocn2lnd_vars%ssh_grc(g) <= ldomain%topo(g) - zi(c,j)) then
                jss(c) = j
                exit
             end if
          enddo

          dzsum = 0._r8
          icefracsum = 0._r8
          do j = max(jwt(c),1), nlevbed
             dzsum  = dzsum + dz(c,j)*1.e3_r8
             icefracsum = icefracsum + icefrac(c,j) * dz(c,j)*1.e3_r8
          end do
          imped=10._r8**(-soil_ice_impedance_exponent*(icefracsum/dzsum))

          ! Lateral flow to ocean
          T1 = 0._r8
          if (col_pp%topo_slope(c) > 0.16_r8) then
             f = 1._r8
          else
             f = 20._r8/(1._r8 + 125._r8*col_pp%topo_slope(c))
          endif

          if (ldomain%topo(g)-zwt(c) > ocn2lnd_vars%ssh_grc(g)) then
             jtran = jss(c)
             dz_jtran = ldomain%topo(g)-zi(c,jtran) - ocn2lnd_vars%ssh_grc(g)
          else
             jtran = jwt(c) + 1
             dz_jtran = zi(c,jtran) - zwt(c)
          endif

          dz_jtran = max(dz_jtran, 0.0_r8)

          ! Transmissivity equation from Fan et al., 2007, and 
          if (jtran <= nlevbed) then
             ! SSH is within the soil column
             do j = jtran, nlevbed
                if (j == jtran) then
                   T1 = T1 + 1.e-3_r8*hksat(c,j)*cellclay_col(c,j)*dz_jtran
                else
                   T1 = T1 + 1.e-3_r8*hksat(c,j)*cellclay_col(c,j)*dz(c,j)
                endif
             enddo
             T2 = 1.e-3_r8*hksat(c,nlevbed)*cellclay_col(c,nlevbed)*f
          else
             ! SSH or ZWT is below the soil column
             if (ldomain%topo(g)-zwt(c) > ocn2lnd_vars%ssh_grc(g)) then
                T2 = 1.e-3_r8*hksat(c,nlevbed)*cellclay_col(c,nlevbed)*f*exp(-((ldomain%topo(g)-zi(c,nlevbed))-ocn2lnd_vars%ssh_grc(g))/f)
             else
                T2 = 1.e-3_r8*hksat(c,nlevbed)*cellclay_col(c,nlevbed)*f*exp(-(zwt(c)-zi(c,nlevbed))/f)
             endif
          endif
          ! positive: lnd->ocn, negative: ocn->lnd
          if (ldomain%topo(g) - ocn2lnd_vars%ssh_grc(g) < 80._r8) then
             head = ldomain%topo(g) - zwt(c) - ocn2lnd_vars%ssh_grc(g);
             qflx_lnd2ocn(c) = imped*2._r8*(T1+T2)*(head)/ (ldomain%frac(g) * ldomain%area(g) * 1.e6_r8) * 1.e3_r8 ! [mm H2O/s]
          else
             ! Land surface is much higher than the SSH, then there is no lateral flow
             qflx_lnd2ocn(c) = 0._r8
          endif

          !scs: use analytical expression for aquifer specific yield
          rous = watsat(c,nlevbed) &
               * ( 1. - (1.+1.e3*zwt(c)/sucsat(c,nlevbed))**(-1./bsw(c,nlevbed)))
          rous=max(rous,0.02_r8)

          if (jwt(c) == nlevbed) then
          !--  water table is below the soil column  --!
             wa(c)  = wa(c) - qflx_lnd2ocn(c)  * dtime
             zwt(c) = zwt(c) - (qflx_lnd2ocn(c) * dtime)/1000._r8/rous
             h2osoi_liq(c,nlevsoi) = h2osoi_liq(c,nlevsoi) + max(0._r8,(wa(c)-5000._r8))
             wa(c)  = min(wa(c), 5000._r8)
          else
          !--   water table within soil layers 1-9   --!
             lateral_tot = -qflx_lnd2ocn(c) * dtime
             if(lateral_tot > 0._r8) then !rising water table (posive qflx_lnd2ocn)
                do j = jwt(c)+1, 1,-1
                   !scs: use analytical expression for specific yield
                   s_y = watsat(c,j) &
                        * ( 1. -  (1.+1.e3*zwt(c)/sucsat(c,j))**(-1./bsw(c,j)))
                   s_y = max(s_y,0.02_r8)

                   lateral_layer = min(lateral_tot,(s_y*(zwt(c) - zi(c,j-1))*1.e3))
                   lateral_layer = max(lateral_layer,0._r8)
                   h2osoi_left_vol = max(0._r8,(watsat(c,j)*dz(c,j)*1.e3_r8-h2osoi_ice(c,j)-watmin)) - &
                                     max(0._r8,h2osoi_liq(c,j)-watmin)
                   lateral_layer = min(lateral_layer, h2osoi_left_vol)

                   h2osoi_liq(c,j) = h2osoi_liq(c,j) + lateral_layer
                   if(s_y > 0._r8) zwt(c) = zwt(c) - lateral_layer/s_y/1000._r8
                   lateral_tot = lateral_tot - lateral_layer

                   if (lateral_tot <= 0._r8) then
                      qflx_lnd2ocn(c) = qflx_lnd2ocn(c) + lateral_tot/dtime
                      exit
                   endif
                enddo
                if (lateral_tot > 1.e-14_r8) then
                   qflx_lnd2ocn(c) = qflx_lnd2ocn(c) + lateral_tot/dtime
                endif 

             else ! deepening water table (negative qflx_lnd2ocn)
                do j = jwt(c)+1, nlevbed
                   !scs: use analytical expression for specific yield
                   s_y = watsat(c,j) &
                        * ( 1. -  (1.+1.e3*zwt(c)/sucsat(c,j))**(-1./bsw(c,j)))
                   s_y = max(s_y,0.02_r8)

                   lateral_layer = max(lateral_tot,-(s_y*(zi(c,j) - zwt(c))*1.e3))
                   lateral_layer = min(lateral_layer,0._r8)
                   h2osoi_liq(c,j) = h2osoi_liq(c,j) + lateral_layer

                   lateral_tot   = lateral_tot - lateral_layer
                   if (lateral_tot >= 0.) then
                      exit
                   else
                      zwt(c) = zi(c,j)
                   endif

                enddo
                if (lateral_tot > 0.) then
                   zwt(c) = zwt(c) - lateral_tot/1000._r8/rous
                endif
                if (lateral_tot < -1.e-14_r8) then 
                   qflx_lnd2ocn(c) = qflx_lnd2ocn(c) + lateral_tot/dtime
                endif 
             endif

          endif

       end do

     end associate

   end subroutine Drainage_To_OCN

   !-----------------------------------------------------------------------
   subroutine DrainageVSFM(bounds, num_hydrologyc, filter_hydrologyc, num_urbanc, filter_urbanc,  &
         soilhydrology_vars, soilstate_vars, dtime)
     !
     ! !DESCRIPTION:
     ! Calculate subsurface drainage
     !
     ! !USES:
      !$acc routine seq
     use elm_varpar       , only : nlevsoi, nlevgrnd, nlayer, nlayert
     use elm_varcon       , only : pondmx, tfrz, watmin,rpi, secspday, nlvic
     use column_varcon    , only : icol_roof, icol_road_imperv, icol_road_perv
     use elm_varctl       , only : use_vsfm
     use pftvarcon        , only : rsub_top_globalmax, rsub_top_globalmax_peat
     !
     ! !ARGUMENTS:
     type(bounds_type)        , intent(in)    :: bounds
     integer                  , intent(in)    :: num_hydrologyc       ! number of column soil points in column filter
     integer                  , intent(in)    :: num_urbanc           ! number of column urban points in column filter
     integer                  , intent(in)    :: filter_urbanc(:)     ! column filter for urban points
     integer                  , intent(in)    :: filter_hydrologyc(:) ! column filter for soil points
     type(soilstate_type)     , intent(in)    :: soilstate_vars
     type(soilhydrology_type) , intent(inout) :: soilhydrology_vars
     real(r8), intent(in)  :: dtime
     !
     ! !LOCAL VARIABLES:
     character(len=32) :: subname = 'Drainage'           ! subroutine name
     integer  :: c,j,fc,i,t                              ! indices
     real(r8) :: xs(bounds%begc:bounds%endc)             ! water needed to bring soil moisture to watmin (mm)
     real(r8) :: dzmm(bounds%begc:bounds%endc,1:nlevgrnd) ! layer thickness (mm)
     integer  :: jwt(bounds%begc:bounds%endc)            ! index of the soil layer right above the water table (-)
     real(r8) :: rsub_bot(bounds%begc:bounds%endc)       ! subsurface runoff - bottom drainage (mm/s)
     real(r8) :: rsub_top(bounds%begc:bounds%endc)       ! subsurface runoff - topographic control (mm/s)
     real(r8) :: fff(bounds%begc:bounds%endc)            ! decay factor (m-1)
     real(r8) :: xsi(bounds%begc:bounds%endc)            ! excess soil water above saturation at layer i (mm)
     real(r8) :: xsia(bounds%begc:bounds%endc)           ! available pore space at layer i (mm)
     real(r8) :: xs1(bounds%begc:bounds%endc)            ! excess soil water above saturation at layer 1 (mm)
     real(r8) :: smpfz(1:nlevgrnd)                        ! matric potential of layer right above water table (mm)
     real(r8) :: wtsub                                   ! summation of hk*dzmm for layers below water table (mm**2/s)
     real(r8) :: rous                                    ! aquifer yield (-)
     real(r8) :: wh                                      ! smpfz(jwt)-z(jwt) (mm)
     real(r8) :: wh_zwt                                  ! water head at the water table depth (mm)
     real(r8) :: ws                                      ! summation of pore space of layers below water table (mm)
     real(r8) :: s_node                                  ! soil wetness (-)
     real(r8) :: dzsum                                   ! summation of dzmm of layers below water table (mm)
     real(r8) :: icefracsum                              ! summation of icefrac*dzmm of layers below water table (-)
     real(r8) :: fracice_rsub(bounds%begc:bounds%endc)   ! fractional impermeability of soil layers (-)
     real(r8) :: ka                                      ! hydraulic conductivity of the aquifer (mm/s)
     real(r8) :: dza                                     ! fff*(zwt-z(jwt)) (-)
     real(r8) :: available_h2osoi_liq                    ! available soil liquid water in a layer
     real(r8) :: rsub_top_max
     real(r8) :: h2osoi_vol
     real(r8) :: imped
     real(r8) :: rsub_top_tot
     real(r8) :: rsub_top_layer
     real(r8) :: qcharge_tot
     real(r8) :: qcharge_layer
     real(r8) :: theta_unsat
     real(r8) :: f_unsat
     real(r8) :: s_y
     integer  :: k,k_frz,k_perch
     real(r8) :: sat_lev
     real(r8) :: s1
     real(r8) :: s2
     real(r8) :: m
     real(r8) :: b
     real(r8) :: q_perch
     real(r8) :: q_perch_max
     real(r8) :: vol_ice
     real(r8) :: dsmax_tmp(bounds%begc:bounds%endc)       ! temporary variable for ARNO subsurface runoff calculation
     real(r8) :: rsub_tmp                 ! temporary variable for ARNO subsurface runoff calculation
     real(r8) :: frac                     ! temporary variable for ARNO subsurface runoff calculation
     real(r8) :: rel_moist                ! relative moisture, temporary variable
     real(r8) :: wtsub_vic                ! summation of hk*dzmm for layers in the third VIC layer
     integer  :: idx                      ! 1D index for VSFM
     logical  :: disable_peat_perched     ! suppress standard perched-table physics in peat columns
     !-----------------------------------------------------------------------

     associate(                                                            &
          z                  =>    col_pp%z                                 , & ! Input:  [real(r8) (:,:) ] layer depth (m)
          zi                 =>    col_pp%zi                                , & ! Input:  [real(r8) (:,:) ] interface level below a "z" level (m)
          dz                 =>    col_pp%dz                                , & ! Input:  [real(r8) (:,:) ] layer depth (m)
          snl                =>    col_pp%snl                               , & ! Input:  [integer  (:)   ] number of snow layers

          t_soisno           =>    col_es%t_soisno         , & ! Input:  [real(r8) (:,:) ] soil temperature (Kelvin)

          h2osfc             =>    col_ws%h2osfc            , & ! Input:  [real(r8) (:)   ] surface water (mm)

          bsw                =>    soilstate_vars%bsw_col                , & ! Input:  [real(r8) (:,:) ] Clapp and Hornberger "b"
          hksat              =>    soilstate_vars%hksat_col              , & ! Input:  [real(r8) (:,:) ] hydraulic conductivity at saturation (mm H2O /s)
          sucsat             =>    soilstate_vars%sucsat_col             , & ! Input:  [real(r8) (:,:) ] minimum soil suction (mm)
          watsat             =>    soilstate_vars%watsat_col             , & ! Input:  [real(r8) (:,:) ] volumetric soil water at saturation (porosity)
          eff_porosity       =>    soilstate_vars%eff_porosity_col       , & ! Input:  [real(r8) (:,:) ] effective porosity = porosity - vol_ice
          hk_l               =>    soilstate_vars%hk_l_col               , & ! Input:  [real(r8) (:,:) ] hydraulic conductivity (mm/s)

          depth              =>    soilhydrology_vars%depth_col          , & ! Input:  [real(r8) (:,:) ] VIC soil depth
          c_param            =>    soilhydrology_vars%c_param_col        , & ! Input:  [real(r8) (:)   ] baseflow exponent (Qb)
          Dsmax              =>    soilhydrology_vars%dsmax_col          , & ! Input:  [real(r8) (:)   ] max. velocity of baseflow (mm/day)
          max_moist          =>    soilhydrology_vars%max_moist_col      , & ! Input:  [real(r8) (:,:) ] maximum soil moisture (ice + liq)
          moist              =>    soilhydrology_vars%moist_col          , & ! Input:  [real(r8) (:,:) ] soil layer moisture (mm)
          Ds                 =>    soilhydrology_vars%ds_col             , & ! Input:  [real(r8) (:)   ] fracton of Dsmax where non-linear baseflow begins
          Wsvic              =>    soilhydrology_vars%Wsvic_col          , & ! Input:  [real(r8) (:)   ] fraction of maximum soil moisutre where non-liear base flow occurs
          icefrac            =>    soilhydrology_vars%icefrac_col        , & ! Output: [real(r8) (:,:) ] fraction of ice in layer
          hkdepth            =>    soilhydrology_vars%hkdepth_col        , & ! Input:  [real(r8) (:)   ] decay factor (m)
          frost_table        =>    soilhydrology_vars%frost_table_col    , & ! Input:  [real(r8) (:)   ] frost table depth (m)
          zwt                =>    soilhydrology_vars%zwt_col            , & ! Input:  [real(r8) (:)   ] water table depth (m)
          zwt_perched        =>    soilhydrology_vars%zwt_perched_col    , & ! Input:  [real(r8) (:)   ] perched water table depth (m)
          wa                 =>    soilhydrology_vars%wa_col             , & ! Input:  [real(r8) (:)   ] water in the unconfined aquifer (mm)
          ice                =>    soilhydrology_vars%ice_col            , & ! Input:  [real(r8) (:,:) ] soil layer moisture (mm)
          qcharge            =>    soilhydrology_vars%qcharge_col        , & ! Input:  [real(r8) (:)   ] aquifer recharge rate (mm/s)
          origflag           =>    soilhydrology_vars%origflag           , & ! Input:  logical
          h2osfcflag         =>    soilhydrology_vars%h2osfcflag         , & ! Input:  logical

          qflx_snwcp_liq     =>    col_wf%qflx_snwcp_liq     , & ! Output: [real(r8) (:)   ] excess rainfall due to snow capping (mm H2O /s) [+]
          qflx_snwcp_ice     =>    col_wf%qflx_snwcp_ice     , & ! Output: [real(r8) (:)   ] excess snowfall due to snow capping (mm H2O /s) [+]
          qflx_dew_grnd      =>    col_wf%qflx_dew_grnd      , & ! Output: [real(r8) (:)   ] ground surface dew formation (mm H2O /s) [+]
          qflx_dew_snow      =>    col_wf%qflx_dew_snow      , & ! Output: [real(r8) (:)   ] surface dew added to snow pack (mm H2O /s) [+]
          qflx_sub_snow      =>    col_wf%qflx_sub_snow      , & ! Output: [real(r8) (:)   ] sublimation rate from snow pack (mm H2O /s) [+]
          qflx_drain         =>    col_wf%qflx_drain         , & ! Output: [real(r8) (:)   ] sub-surface runoff (mm H2O /s)
          qflx_qrgwl         =>    col_wf%qflx_qrgwl         , & ! Output: [real(r8) (:)   ] qflx_surf at glaciers, wetlands, lakes (mm H2O /s)
          qflx_rsub_sat      =>    col_wf%qflx_rsub_sat      , & ! Output: [real(r8) (:)   ] soil saturation excess [mm h2o/s]
          qflx_drain_perched =>    col_wf%qflx_drain_perched , & ! Output: [real(r8) (:)   ] perched wt sub-surface runoff (mm H2O /s)

          mflx_drain_perched_col_1d =>    col_wf%mflx_drain_perched_1d   , & ! Input:  [real(r8) (:)   ]  drainage from perched water table (kg H2O /s)

          h2osoi_liq         =>    col_ws%h2osoi_liq        , & ! Output: [real(r8) (:,:) ] liquid water (kg/m2)
          h2osoi_ice         =>    col_ws%h2osoi_ice          & ! Output: [real(r8) (:,:) ] ice lens (kg/m2)
          )

       ! Convert layer thicknesses from m to mm

       do j = 1,nlevgrnd
          do fc = 1, num_hydrologyc
             c = filter_hydrologyc(fc)
             dzmm(c,j) = dz(c,j)*1.e3_r8

             vol_ice = min(watsat(c,j), h2osoi_ice(c,j)/(dz(c,j)*denice))
             icefrac(c,j) = min(1._r8,vol_ice/watsat(c,j))
          end do
       end do

       ! Initial set

       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          qflx_drain(c)          = 0._r8
          rsub_bot(c)            = 0._r8
          qflx_rsub_sat(c)       = 0._r8
          rsub_top(c)            = 0._r8
          fracice_rsub(c)        = 0._r8
          qflx_qrgwl(c)          = 0._r8
          qflx_drain_perched(c)  = 0._r8
       end do

       mflx_drain_perched_col_1d(:) = 0._r8

       ! The layer index of the first unsaturated layer, i.e., the layer right above
       ! the water table

       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          jwt(c) = nlevgrnd
          ! allow jwt to equal zero when zwt is in top layer
          do j = 1,nlevgrnd
             if(zwt(c) <= zi(c,j)) then
                jwt(c) = j-1
                exit
             end if
          enddo
       end do

       rous = 0.2_r8

       !==  BASEFLOW ==================================================
       ! perched water table code
       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)
          t = col_pp%topounit(c)
          disable_peat_perched = use_humhol .and. top_pp%peat_depth(t) > 0._r8

          !  specify maximum drainage rate
          q_perch_max = 1.e-5_r8 * sin(col_pp%topo_slope(c) * (rpi/180._r8))

          ! if layer containing water table is frozen, compute the following:
          !     frost table, perched water table, and drainage from perched saturated layer

          ! define frost table as first frozen layer with unfrozen layer above it
          if(t_soisno(c,1) > tfrz) then
             k_frz=nlevsoi
          else
             k_frz=1
          endif

          do k=2, nlevsoi
             if (t_soisno(c,k-1) > tfrz .and. t_soisno(c,k) <= tfrz) then
                k_frz=k
                exit
             endif
          enddo

          frost_table(c)=z(c,k_frz)

          ! initialize perched water table to frost table, and qflx_drain_perched(c) to zero
          zwt_perched(c)=frost_table(c)
          if (disable_peat_perched) zwt_perched(c) = spval
          qflx_drain_perched(c) = 0._r8

          !===================  water table above frost table  =============================
          ! if water table is above frost table, do not use topmodel baseflow formulation
          if (.not. disable_peat_perched .and. &
               zwt(c) < frost_table(c) .and. t_soisno(c,k_frz) <= tfrz &
               .and. origflag == 0) then

             ! compute drainage from perched saturated region
             wtsub = 0._r8
             q_perch = 0._r8
             do k = jwt(c)+1, k_frz
                imped=10._r8**(-soil_ice_impedance_exponent * &
                     (0.5_r8*(icefrac(c,k)+icefrac(c,min(nlevsoi, k+1)))))
                q_perch = q_perch + imped*hksat(c,k)*dzmm(c,k)
                wtsub = wtsub + dzmm(c,k)
             end do
             if (wtsub > 0._r8) q_perch = q_perch/wtsub

             qflx_drain_perched(c) = q_perch_max * q_perch &
                  *(frost_table(c) - zwt(c))

             ! remove drainage from perched saturated layers
             rsub_top_tot = -  qflx_drain_perched(c) * dtime
             do k = jwt(c)+1, k_frz
                rsub_top_layer=max(rsub_top_tot,-(h2osoi_liq(c,k)-watmin))
                rsub_top_layer=min(rsub_top_layer,0._r8)
                rsub_top_tot = rsub_top_tot - rsub_top_layer

                ! save the flux for VSFM
                idx = (c-bounds%begc)*nlevgrnd + k
                mflx_drain_perched_col_1d(idx) = rsub_top_layer/dtime

                if (rsub_top_tot >= 0.) then
                   zwt(c) = zwt(c) - rsub_top_layer/eff_porosity(c,k)/1000._r8
                   exit
                else
                   zwt(c) = zi(c,k)
                endif
             enddo

             ! if rsub_top_tot is greater than available water (above frost table),
             !     then decrease qflx_drain_perched by residual amount for water balance
             qflx_drain_perched(c) = qflx_drain_perched(c) + rsub_top_tot/dtime

             !-- recompute jwt  ---------------------------------------------------------
             ! allow jwt to equal zero when zwt is in top layer
             jwt(c) = nlevsoi
             do j = 1,nlevsoi
                if(zwt(c) <= zi(c,j)) then
                   jwt(c) = j-1
                   exit
                end if
             enddo
          else
             !===================  water table below frost table  =============================
             !--  compute possible perched water table *and* groundwater table afterwards
             ! locate perched water table from bottom up starting at frost table
             ! sat_lev is an arbitrary saturation level used to determine perched water table
             sat_lev=0.9

             k_perch=1
             do k=k_frz,1,-1
                h2osoi_vol = h2osoi_liq(c,k)/(dz(c,k)*denh2o) &
                     + h2osoi_ice(c,k)/(dz(c,k)*denice)

                if (h2osoi_vol/watsat(c,k) <= sat_lev) then
                   k_perch=k
                   exit
                endif
             enddo

             ! if frost_table = nlevsoi, only compute perched water table if frozen
             if (t_soisno(c,k_frz) > tfrz) k_perch=k_frz

             ! if perched water table exists
             if (.not. disable_peat_perched .and. k_frz > k_perch) then

                ! interpolate between k_perch and k_perch+1 to find perched water table height
                s1 = (h2osoi_liq(c,k_perch)/(dz(c,k_perch)*denh2o) &
                     + h2osoi_ice(c,k_perch)/(dz(c,k_perch)*denice))/watsat(c,k_perch)
                s2 = (h2osoi_liq(c,k_perch+1)/(dz(c,k_perch+1)*denh2o) &
                     + h2osoi_ice(c,k_perch+1)/(dz(c,k_perch+1)*denice))/watsat(c,k_perch+1)

                m=(z(c,k_perch+1)-z(c,k_perch))/(s2-s1)
                b=z(c,k_perch+1)-m*s2
                zwt_perched(c)=max(0._r8,m*sat_lev+b)

                ! compute drainage from perched saturated region
                wtsub = 0._r8
                q_perch = 0._r8
                do k = k_perch, k_frz
                   imped=10._r8**(-soil_ice_impedance_exponent * &
                        (0.5_r8*(icefrac(c,k)+icefrac(c,min(nlevsoi, k+1)))))
                   q_perch = q_perch + imped*hksat(c,k)*dzmm(c,k)
                   wtsub = wtsub + dzmm(c,k)
                end do
                if (wtsub > 0._r8) q_perch = q_perch/wtsub

                qflx_drain_perched(c) = q_perch_max * q_perch &
                     *(frost_table(c) - zwt_perched(c))

                ! no perched water table drainage if using original formulation
                if(origflag == 1) qflx_drain_perched(c) = 0._r8

                ! remove drainage from perched saturated layers
                rsub_top_tot = -  qflx_drain_perched(c) * dtime
                do k = k_perch+1, k_frz
                   rsub_top_layer=max(rsub_top_tot,-(h2osoi_liq(c,k)-watmin))
                   rsub_top_layer=min(rsub_top_layer,0._r8)
                   rsub_top_tot = rsub_top_tot - rsub_top_layer

                   ! save the flux for VSFM
                   idx = (c-bounds%begc)*nlevgrnd + k
                   mflx_drain_perched_col_1d(idx) = rsub_top_layer/dtime

                   if (rsub_top_tot >= 0.) then
                      zwt_perched(c) = zwt_perched(c) - rsub_top_layer/eff_porosity(c,k)/1000._r8
                      exit
                   else
                      zwt_perched(c) = zi(c,k)
                   endif

                enddo

                ! if rsub_top_tot is greater than available water (above frost table),
                !     then decrease qflx_drain_perched by residual amount for water balance
                qflx_drain_perched(c) = qflx_drain_perched(c) + rsub_top_tot/dtime

             else
                qflx_drain_perched(c) = 0._r8
             endif !k_frz > k_perch

             !-- Topographic runoff  ----------------------------------------------------------------------
             fff(c)         = 1._r8/ hkdepth(c)
             dzsum = 0._r8
             icefracsum = 0._r8
             do j = max(jwt(c),1), nlevgrnd
                dzsum  = dzsum + dzmm(c,j)
                icefracsum = icefracsum + icefrac(c,j) * dzmm(c,j)
             end do
             ! add ice impedance factor to baseflow
             if(origflag == 1) then
                if (use_vichydro) then
#ifndef _OPENACC
                   call endrun(msg="VICHYDRO is not available for origflag=1"//errmsg(__FILE__, __LINE__))
#endif
                else
                   fracice_rsub(c) = max(0._r8,exp(-3._r8*(1._r8-(icefracsum/dzsum))) &
                        - exp(-3._r8))/(1.0_r8-exp(-3._r8))
                   imped=(1._r8 - fracice_rsub(c))
                   rsub_top_max = 5.5e-3_r8
                end if
             else
                if (use_vichydro) then
                   imped=10._r8**(-soil_ice_impedance_exponent * &
                        min(1.0_r8,ice(c,nlayer)/max_moist(c,nlayer)))
                   dsmax_tmp(c) = Dsmax(c) * dtime/ secspday !mm/day->mm/dtime
                   rsub_top_max = dsmax_tmp(c)
                else
                   imped=10._r8**(-soil_ice_impedance_exponent*(icefracsum/dzsum))
                   rsub_top_max = min(10._r8 * sin((rpi/180.) * col_pp%topo_slope(c)), &
                        merge(rsub_top_globalmax_peat, rsub_top_globalmax, &
                        use_humhol .and. top_pp%peat_depth(col_pp%topounit(c)) > 0._r8))
                end if
             endif
             if (use_vichydro) then
                ! ARNO model for the bottom soil layer (based on bottom soil layer
                ! moisture from previous time step
                ! use watmin instead for resid_moist to be consistent with default hydrology
                rel_moist = (moist(c,nlayer) - watmin)/(max_moist(c,nlayer)-watmin)
                frac = (Ds(c) * rsub_top_max )/Wsvic(c)
                rsub_tmp = (frac * rel_moist)/dtime
                if(rel_moist > Wsvic(c)) then
                   frac = (rel_moist - Wsvic(c))/(1.0_r8 - Wsvic(c))
                   rsub_tmp = rsub_tmp + (rsub_top_max * (1.0_r8 - Ds(c)/Wsvic(c)) *frac**c_param(c))/dtime
                end if
                rsub_top(c) = imped * rsub_tmp
                ! make sure baseflow isn't negative
                rsub_top(c) = max(0._r8, rsub_top(c))
             else
                rsub_top(c)    = imped * rsub_top_max* exp(-fff(c)*zwt(c))
             end if
          endif

       end do

       do fc = 1, num_hydrologyc
          c = filter_hydrologyc(fc)

          ! Sub-surface runoff and drainage

          qflx_drain(c) = qflx_rsub_sat(c) + rsub_top(c)

          ! Set imbalance for snow capping

          qflx_qrgwl(c) = qflx_snwcp_liq(c)

       end do

       ! No drainage for urban columns (except for pervious road as computed above)

       do fc = 1, num_urbanc
          c = filter_urbanc(fc)
          if (col_pp%itype(c) /= icol_road_perv) then
             qflx_drain(c) = 0._r8
             ! This must be done for roofs and impervious road (walls will be zero)
             qflx_qrgwl(c) = qflx_snwcp_liq(c)
          end if
       end do

     end associate

   end subroutine DrainageVSFM

  ! Diagnose liquid water perched above frozen peat without changing water,
  ! drainage, saturation, or the legacy ZWT_PERCH state used by CH4Mod.
  subroutine DiagnosePeatPerchedWaterTable(num_hydrologyc, filter_hydrologyc, &
       soilhydrology_vars, soilstate_vars)
    !$acc routine seq
    use elm_varcon, only : tfrz
    integer, intent(in) :: num_hydrologyc
    integer, intent(in) :: filter_hydrologyc(:)
    type(soilhydrology_type), intent(inout) :: soilhydrology_vars
    type(soilstate_type), intent(in) :: soilstate_vars
    integer :: fc, c, t, k, k_frz, k_perch, nlevbed
    real(r8), parameter :: sat_lev = 0.9_r8
    real(r8) :: s1, s2, z_perch

    do fc = 1, num_hydrologyc
       c = filter_hydrologyc(fc)
       soilhydrology_vars%zwt_peat_perched_diag_col(c) = spval
       t = col_pp%topounit(c)
       if (.not. use_humhol .or. top_pp%peat_depth(t) <= 0._r8) cycle
       nlevbed = col_pp%nlevbed(c)

       ! A perched liquid table requires thawed peat over a frozen barrier.
       k_frz = 0
       do k = 2, nlevbed
          if (col_es%t_soisno(c,k-1) > tfrz .and. col_es%t_soisno(c,k) <= tfrz) then
             k_frz = k
             exit
          endif
       enddo
       if (k_frz == 0) cycle
       if (soilhydrology_vars%zwt_col(c) <= col_pp%zi(c,k_frz-1)) cycle

       ! Count liquid filling available pore space in the thawed layer just
       ! above the barrier, not ice occupying pores within the barrier.
       s2 = col_ws%h2osoi_liq(c,k_frz-1) / &
            (col_pp%dz(c,k_frz-1)*denh2o* &
             max(soilstate_vars%eff_porosity_col(c,k_frz-1), tiny(1._r8)))
       if (s2 <= sat_lev) cycle

       k_perch = 0
       do k = k_frz-2, 1, -1
          s1 = col_ws%h2osoi_liq(c,k) / &
               (col_pp%dz(c,k)*denh2o* &
                max(soilstate_vars%eff_porosity_col(c,k), tiny(1._r8)))
          if (s1 <= sat_lev) then
             k_perch = k
             exit
          endif
          s2 = s1
       enddo

       if (k_perch == 0) then
          z_perch = 0._r8
       else
          z_perch = col_pp%z(c,k_perch) + &
               (sat_lev-s1)*(col_pp%z(c,k_perch+1)-col_pp%z(c,k_perch))/(s2-s1)
       endif
       soilhydrology_vars%zwt_peat_perched_diag_col(c) = &
            max(0._r8, min(col_pp%zi(c,k_frz-1), z_perch))
    enddo
  end subroutine DiagnosePeatPerchedWaterTable

  !-----------------------------------------------------------------------
  subroutine ELMVICMap(bounds, numf, filter, &
       soilhydrology_vars)
     !
     ! !DESCRIPTION:
     ! Performs  the mapping from CLM layers to VIC layers
     ! Specifically, 10 (or 23 when more_vertlayers == .true.)
     ! CLM hydrologically active soil layers are mapped to three VIC layers
     ! by assigning the first nlvic(1) layers to VIC layer 1
     !              the next nlvic(2) layers  to VIC alyer 2
     !              and the remaining to VIC layer 3
     ! mapping from VIC to CLM layers, M.Huang
     !
     ! !USES:
      !$acc routine seq
     use elm_varcon  , only : denh2o, denice, watmin
     use elm_varpar  , only : nlevsoi, nlayer, nlayert, nlevgrnd
     use decompMod   , only : bounds_type
     !
     ! !REVISION HISTORY:
     ! Created by Maoyi Huang
     ! 11/13/2012, Maoyi Huang: rewrite the mapping modules in CLM4VIC
     !
     ! !ARGUMENTS:
     type(bounds_type)        , intent(in)    :: bounds
     integer                  , intent(in)    :: numf      ! number of column soil points in column filter
     integer                  , intent(in)    :: filter(:) ! column filter for soil points
     type(soilhydrology_type) , intent(inout) :: soilhydrology_vars
     !
     ! !LOCAL VARIABLES
     real(r8) :: ice0(1:nlayer)            ! last step ice lens (mm)  (new)
     real(r8) :: moist0(1:nlayer)          ! last step soil water (mm)  (new)
     integer  :: i, j, c, fc
     ! note: in CLM4 h2osoil_liq unit is kg/m2, in VIC moist is mm
     ! h2osoi_ice is actually water equivalent ice content.
     !-----------------------------------------------------------------------

     associate(                                                   &
          dz            => col_pp%dz                               , & ! Input:  [real(r8) (:,:)   ] layer depth (m)
          zi            => col_pp%zi                               , & ! Input:  [real(r8) (:,:)   ] interface level below a "z" level (m)
          z             => col_pp%z                                , & ! Input:  [real(r8) (:,:)   ] layer thickness (m)

          h2osoi_liq    => col_ws%h2osoi_liq       , & ! Input:  [real(r8) (:,:)   ] liquid water (kg/m2)
          h2osoi_ice    => col_ws%h2osoi_ice       , & ! Input:  [real(r8) (:,:)   ] ice lens (kg/m2)
          h2osoi_vol    => col_ws%h2osoi_vol       , & ! Input:  [real(r8) (:,:)   ] volumetric soil water (0<=h2osoi_vol<=watsat) [m3/m3]  (nlevgrnd)

          depth         => soilhydrology_vars%depth_col         , & ! Input:  [real(r8) (:,:)   ] layer depth of upper layer (m)
          porosity      => soilhydrology_vars%porosity_col      , & ! Input:  [real(r8) (:,:)   ] soil porisity (1-bulk_density/soil_density)
          max_moist     => soilhydrology_vars%max_moist_col     , & ! Input:  [real(r8) (:,:)   ] max layer moist + ice (mm)
          vic_elm_fract => soilhydrology_vars%vic_elm_fract_col , & ! Input:  [real(r8) (:,:,:) ] fraction of VIC layers in each CLM layer
          moist         => soilhydrology_vars%moist_col         , & ! Output: [real(r8) (:,:)   ] liquid water (mm)
          ice           => soilhydrology_vars%ice_col           , & ! Output: [real(r8) (:,:)   ] ice lens (mm)
          moist_vol     => soilhydrology_vars%moist_vol_col       & ! Output: [real(r8) (:,:)   ] volumetric soil moisture for VIC soil layers
          )

       ! map CLM to VIC
       do fc = 1, numf
          c = filter(fc)
          do i = 1, nlayer
             ice0(i) = ice(c,i)
             moist0(i) = moist(c,i)
             ice(c,i) = 0._r8
             moist(c,i) = 0._r8
             do j = 1, nlevsoi
                ice(c,i) = ice(c,i) + h2osoi_ice(c,j) * vic_elm_fract(c,i,j)
                moist(c,i) = moist(c,i) + h2osoi_liq(c,j) * vic_elm_fract(c,i,j)
             end do
             ice(c,i)       = min((moist0(i) + ice0(i)), ice(c,i))
             ice(c,i)       = max(0._r8, ice(c,i))
             moist(c,i)     = max(watmin, moist(c,i))
             moist(c,i)     = min(max_moist(c,i)-ice(c,i), moist(c,i))
             moist_vol(c,i) = moist(c,i)/(depth(c,i)*denice) + ice(c,i)/(depth(c,i)*denh2o)
             moist_vol(c,i) = min(porosity(c,i), moist_vol(c,i))
             moist_vol(c,i) = max(0.01_r8, moist_vol(c,i))
          end do

          ! hydrologic inactive layers
          ice(c, nlayer+1:nlayert)       = h2osoi_ice(c, nlevsoi+1:nlevgrnd)
          moist(c, nlayer+1:nlayert)     = h2osoi_liq(c, nlevsoi+1:nlevgrnd)
          moist_vol(c, nlayer+1:nlayert) = h2osoi_vol(c, nlevsoi+1:nlevgrnd)
       end do

     end associate

   end subroutine ELMVICMap

end module SoilHydrologyMod
