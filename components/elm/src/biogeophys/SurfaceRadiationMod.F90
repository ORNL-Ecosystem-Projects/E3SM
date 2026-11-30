module SurfaceRadiationMod

  !------------------------------------------------------------------------------
  ! !DESCRIPTION:
  ! Calculate solar fluxes absorbed by vegetation and ground surface
  !
  ! !USES:
  use shr_kind_mod      , only : r8 => shr_kind_r8
  use shr_log_mod       , only : errMsg => shr_log_errMsg
  use elm_varctl        , only : use_snicar_frc, use_fates, iulog, use_surface_structure_shading, &
       use_paired_bog_multicanopy, bog_tree_gap_fraction
  use abortutils        , only : endrun
  use decompMod         , only : bounds_type
  use elm_varcon        , only : namec, spval, ispval
  use atm2lndType       , only : atm2lnd_type
  use CanopyStateType   , only : canopystate_type
  use SurfaceAlbedoType , only : surfalb_type
  use SolarAbsorbedType , only : solarabs_type
  use GridcellType      , only : grc_pp
  use TopounitType      , only : top_pp
  use TopounitDataType  , only : top_af
  use LandunitType      , only : lun_pp
  use ColumnType        , only : col_pp
  use ColumnDataType    , only : col_ws
  use VegetationType    , only : veg_pp
  use VegetationPropertiesType, only : veg_vp
  use pftvarcon         , only : pftname
  use PeatlandCanopyFluxesMod, only : find_paired_bog_topounits
  use landunit_varcon   , only : istdlak

  use timeinfoMod

  !
  ! !PRIVATE TYPES:
  implicit none
  save
  private
  !
  ! !PUBLIC MEMBER FUNCTIONS:
  public :: SurfaceRadiation         ! Solar fluxes absorbed by veg and ground surface
  public :: CanopySunShadeFractions  ! Sun/Shade fractions and some area index computations
  !
  ! !PRIVATE DATA:
  type, public :: surfrad_type
     real(r8), pointer  :: sfc_frc_aer_patch     (:) => null() ! patch surface forcing of snow with all aerosols (pft) [W/m2]
     real(r8), pointer  :: sfc_frc_bc_patch      (:) => null() ! patch surface forcing of snow with BC (pft) [W/m2]
     real(r8), pointer  :: sfc_frc_oc_patch      (:) => null() ! patch surface forcing of snow with OC (pft) [W/m2]
     real(r8), pointer  :: sfc_frc_dst_patch     (:) => null() ! patch surface forcing of snow with dust (pft) [W/m2]
     real(r8), pointer  :: sfc_frc_aer_sno_patch (:) => null() ! patch surface forcing of snow with all aerosols, averaged only when snow is present (pft) [W/m2]
     real(r8), pointer  :: sfc_frc_bc_sno_patch  (:) => null() ! patch surface forcing of snow with BC, averaged only when snow is present (pft) [W/m2]
     real(r8), pointer  :: sfc_frc_oc_sno_patch  (:) => null() ! patch surface forcing of snow with OC, averaged only when snow is present (pft) [W/m2]
     real(r8), pointer  :: sfc_frc_dst_sno_patch (:) => null() ! patch surface forcing of snow with dust, averaged only when snow is present (pft) [W/m2]

     real(r8), pointer  :: parveg_ln_patch       (:) => null() ! patch  absorbed par by vegetation at local noon (W/m**2)

     real(r8), pointer  :: fsr_sno_vd_patch      (:) => null() ! patch reflected direct beam vis solar radiation from snow (W/m**2)
     real(r8), pointer  :: fsr_sno_nd_patch      (:) => null() ! patch reflected direct beam NIR solar radiation from snow (W/m**2)
     real(r8), pointer  :: fsr_sno_vi_patch      (:) => null() ! patch reflected diffuse vis solar radiation from snow (W/m**2)
     real(r8), pointer  :: fsr_sno_ni_patch      (:) => null() ! patch reflected diffuse NIR solar radiation from snow (W/m**2)

     real(r8), pointer  :: fsr_vis_d_patch       (:) => null() ! patch reflected direct beam vis solar radiation (W/m**2)
     real(r8), pointer  :: fsr_vis_i_patch       (:) => null() ! patch reflected diffuse vis solar radiation (W/m**2)
     real(r8), pointer  :: fsr_vis_d_ln_patch    (:) => null() ! patch reflected direct beam vis solar radiation at local noon (W/m**2)

     real(r8), pointer  :: fsds_sno_vd_patch     (:) => null() ! patch incident visible, direct radiation on snow  (for history files)  [W/m2]
     real(r8), pointer  :: fsds_sno_nd_patch     (:) => null() ! patch incident near-IR, direct radiation on snow  (for history files)  [W/m2]
     real(r8), pointer  :: fsds_sno_vi_patch     (:) => null() ! patch incident visible, diffuse radiation on snow (for history files) [W/m2]
     real(r8), pointer  :: fsds_sno_ni_patch     (:) => null() ! patch incident near-IR, diffuse radiation on snow (for history files) [W/m2]

     real(r8), pointer  :: fsds_vis_d_patch      (:) => null() ! patch incident direct beam vis solar radiation (W/m**2)
     real(r8), pointer  :: fsds_vis_i_patch      (:) => null() ! patch incident diffuse vis solar radiation (W/m**2)
     real(r8), pointer  :: fsds_vis_d_ln_patch   (:) => null() ! patch incident direct beam vis solar radiation at local noon (W/m**2)
     real(r8), pointer  :: fsds_vis_i_ln_patch   (:) => null() ! patch incident diffuse beam vis solar radiation at local noon (W/m**2)

   contains

     procedure, public  :: Init
     procedure, private :: InitAllocate
     procedure, private :: InitHistory
     procedure, private :: InitCold

  end type surfrad_type
  !-----------------------------------------------------------------------

contains

  !------------------------------------------------------------------------
  subroutine Init(this, bounds)

    class(surfrad_type) :: this
    type(bounds_type), intent(in) :: bounds

    call this%InitAllocate(bounds)
    call this%InitHistory(bounds)
    call this%InitCold(bounds)

  end subroutine Init

  !-----------------------------------------------------------------------
  subroutine InitAllocate(this, bounds)
    !
    ! !USES:
    !use shr_infnan_mod, only : nan => shr_infnan_nan, assignment(=)
    !
    ! !ARGUMENTS:
    class(surfrad_type) :: this
    type(bounds_type), intent(in) :: bounds
    !
    ! !LOCAL VARIABLES:
    integer :: begp, endp
    !---------------------------------------------------------------------

    begp = bounds%begp; endp = bounds%endp

    allocate(this%sfc_frc_aer_patch     (begp:endp))              ; this%sfc_frc_aer_patch     (:)   = spval
    allocate(this%sfc_frc_bc_patch      (begp:endp))              ; this%sfc_frc_bc_patch      (:)   = spval
    allocate(this%sfc_frc_oc_patch      (begp:endp))              ; this%sfc_frc_oc_patch      (:)   = spval
    allocate(this%sfc_frc_dst_patch     (begp:endp))              ; this%sfc_frc_dst_patch     (:)   = spval
    allocate(this%sfc_frc_aer_sno_patch (begp:endp))              ; this%sfc_frc_aer_sno_patch (:)   = spval
    allocate(this%sfc_frc_bc_sno_patch  (begp:endp))              ; this%sfc_frc_bc_sno_patch  (:)   = spval
    allocate(this%sfc_frc_oc_sno_patch  (begp:endp))              ; this%sfc_frc_oc_sno_patch  (:)   = spval
    allocate(this%sfc_frc_dst_sno_patch (begp:endp))              ; this%sfc_frc_dst_sno_patch (:)   = spval

    allocate(this%parveg_ln_patch       (begp:endp))              ; this%parveg_ln_patch       (:)   = spval

    allocate(this%fsr_vis_d_patch       (begp:endp))              ; this%fsr_vis_d_patch       (:)   = spval
    allocate(this%fsr_vis_d_ln_patch    (begp:endp))              ; this%fsr_vis_d_ln_patch    (:)   = spval
    allocate(this%fsr_vis_i_patch       (begp:endp))              ; this%fsr_vis_i_patch       (:)   = spval
    allocate(this%fsr_sno_vd_patch      (begp:endp))              ; this%fsr_sno_vd_patch      (:)   = spval
    allocate(this%fsr_sno_nd_patch      (begp:endp))              ; this%fsr_sno_nd_patch      (:)   = spval
    allocate(this%fsr_sno_vi_patch      (begp:endp))              ; this%fsr_sno_vi_patch      (:)   = spval
    allocate(this%fsr_sno_ni_patch      (begp:endp))              ; this%fsr_sno_ni_patch      (:)   = spval

    allocate(this%fsds_vis_d_patch      (begp:endp))              ; this%fsds_vis_d_patch      (:)   = spval
    allocate(this%fsds_vis_i_patch      (begp:endp))              ; this%fsds_vis_i_patch      (:)   = spval
    allocate(this%fsds_vis_d_ln_patch   (begp:endp))              ; this%fsds_vis_d_ln_patch   (:)   = spval
    allocate(this%fsds_vis_i_ln_patch   (begp:endp))              ; this%fsds_vis_i_ln_patch   (:)   = spval
    allocate(this%fsds_sno_vd_patch     (begp:endp))              ; this%fsds_sno_vd_patch     (:)   = spval
    allocate(this%fsds_sno_nd_patch     (begp:endp))              ; this%fsds_sno_nd_patch     (:)   = spval
    allocate(this%fsds_sno_vi_patch     (begp:endp))              ; this%fsds_sno_vi_patch     (:)   = spval
    allocate(this%fsds_sno_ni_patch     (begp:endp))              ; this%fsds_sno_ni_patch     (:)   = spval

  end subroutine InitAllocate

  !-----------------------------------------------------------------------
  subroutine InitHistory(this, bounds)
    !
    ! History fields initialization
    !
    ! !USES:
    use shr_infnan_mod, only : nan => shr_infnan_nan, assignment(=)
    use elm_varcon    , only : spval
    use histFileMod   , only : hist_addfld1d, hist_addfld2d
    !
    ! !ARGUMENTS:
    class(surfrad_type) :: this
    type(bounds_type), intent(in) :: bounds
    !
    ! !LOCAL VARIABLES:
    integer :: begp, endp
    integer :: begc, endc
    real(r8), pointer :: data2dptr(:,:) ! temp. pointers for slicing larger arrays
    !---------------------------------------------------------------------

    begp = bounds%begp; endp = bounds%endp
    begc = bounds%begc; endc = bounds%endc

    if (use_snicar_frc) then
       this%sfc_frc_aer_patch(begp:endp) = spval
       call hist_addfld1d (fname='SNOAERFRCL', units='W/m^2', &
            avgflag='A', long_name='surface forcing of all aerosols in snow (land) ', &
            ptr_patch=this%sfc_frc_aer_patch, set_urb=spval)

       this%sfc_frc_aer_sno_patch(begp:endp) = spval
       call hist_addfld1d (fname='SNOAERFRC2L', units='W/m^2', &
            avgflag='A', long_name='surface forcing of all aerosols in snow, averaged only when snow is present (land)', &
            ptr_patch=this%sfc_frc_aer_sno_patch, set_urb=spval)

       this%sfc_frc_bc_patch(begp:endp) = spval
       call hist_addfld1d (fname='SNOBCFRCL', units='W/m^2', &
            avgflag='A', long_name='surface forcing of BC in snow (land) ', &
            ptr_patch=this%sfc_frc_bc_patch, set_urb=spval)

       this%sfc_frc_bc_sno_patch(begp:endp) = spval
       call hist_addfld1d (fname='SNOBCFRC2L', units='W/m^2', &
            avgflag='A', long_name='surface forcing of BC in snow, averaged only when snow is present (land)', &
            ptr_patch=this%sfc_frc_bc_sno_patch, set_urb=spval)

       this%sfc_frc_oc_patch(begp:endp) = spval
       call hist_addfld1d (fname='SNOOCFRCL', units='W/m^2', &
            avgflag='A', long_name='surface forcing of OC in snow (land) ', &
            ptr_patch=this%sfc_frc_oc_patch, set_urb=spval)

       this%sfc_frc_oc_sno_patch(begp:endp) = spval
       call hist_addfld1d (fname='SNOOCFRC2L', units='W/m^2', &
            avgflag='A', long_name='surface forcing of OC in snow, averaged only when snow is present (land)', &
            ptr_patch=this%sfc_frc_oc_sno_patch, set_urb=spval)

       this%sfc_frc_dst_patch(begp:endp) = spval
       call hist_addfld1d (fname='SNODSTFRCL', units='W/m^2', &
            avgflag='A', long_name='surface forcing of dust in snow (land) ', &
            ptr_patch=this%sfc_frc_dst_patch, set_urb=spval)

       this%sfc_frc_dst_sno_patch(begp:endp) = spval
       call hist_addfld1d (fname='SNODSTFRC2L', units='W/m^2', &
            avgflag='A', long_name='surface forcing of dust in snow, averaged only when snow is present (land)', &
            ptr_patch=this%sfc_frc_dst_sno_patch, set_urb=spval)
    end if

    this%fsds_vis_d_patch(begp:endp) = spval
    call hist_addfld1d (fname='FSDSVD', units='W/m^2',  &
         avgflag='A', long_name='direct vis incident solar radiation', &
         ptr_patch=this%fsds_vis_d_patch)

    this%fsds_vis_i_patch(begp:endp) = spval
    call hist_addfld1d (fname='FSDSVI', units='W/m^2',  &
         avgflag='A', long_name='diffuse vis incident solar radiation', &
         ptr_patch=this%fsds_vis_i_patch)

    this%fsr_vis_d_patch(begp:endp) = spval
    call hist_addfld1d (fname='FSRVD', units='W/m^2',  &
         avgflag='A', long_name='direct vis reflected solar radiation', &
         ptr_patch=this%fsr_vis_d_patch, c2l_scale_type='urbanf')

    this%fsr_vis_i_patch(begp:endp) = spval
    call hist_addfld1d (fname='FSRVI', units='W/m^2',  &
         avgflag='A', long_name='diffuse vis reflected solar radiation', &
         ptr_patch=this%fsr_vis_i_patch, c2l_scale_type='urbanf')

    this%fsds_vis_d_ln_patch(begp:endp) = spval
    call hist_addfld1d (fname='FSDSVDLN', units='W/m^2',  &
         avgflag='A', long_name='direct vis incident solar radiation at local noon', &
         ptr_patch=this%fsds_vis_d_ln_patch)

    this%fsds_vis_i_ln_patch(begp:endp) = spval
    call hist_addfld1d (fname='FSDSVILN', units='W/m^2',  &
         avgflag='A', long_name='diffuse vis incident solar radiation at local noon', &
         ptr_patch=this%fsds_vis_i_ln_patch)

    this%parveg_ln_patch(begp:endp) = spval
    call hist_addfld1d (fname='PARVEGLN', units='W/m^2',  &
         avgflag='A', long_name='absorbed par by vegetation at local noon', &
         ptr_patch=this%parveg_ln_patch)

    this%fsr_vis_d_ln_patch(begp:endp) = spval
    call hist_addfld1d (fname='FSRVDLN', units='W/m^2',  &
         avgflag='A', long_name='direct vis reflected solar radiation at local noon', &
         ptr_patch=this%fsr_vis_d_ln_patch, c2l_scale_type='urbanf')

    this%fsds_sno_vd_patch(begp:endp) = spval
    call hist_addfld1d (fname='SNOFSDSVD', units='W/m^2',  &
         avgflag='A', long_name='direct vis incident solar radiation on snow', &
         ptr_patch=this%fsds_sno_vd_patch, default='inactive')

    this%fsds_sno_nd_patch(begp:endp) = spval
    call hist_addfld1d (fname='SNOFSDSND', units='W/m^2',  &
         avgflag='A', long_name='direct nir incident solar radiation on snow', &
         ptr_patch=this%fsds_sno_nd_patch, default='inactive')

    this%fsds_sno_vi_patch(begp:endp) = spval
    call hist_addfld1d (fname='SNOFSDSVI', units='W/m^2',  &
         avgflag='A', long_name='diffuse vis incident solar radiation on snow', &
         ptr_patch=this%fsds_sno_vi_patch, default='inactive')

    this%fsds_sno_ni_patch(begp:endp) = spval
    call hist_addfld1d (fname='SNOFSDSNI', units='W/m^2',  &
         avgflag='A', long_name='diffuse nir incident solar radiation on snow', &
         ptr_patch=this%fsds_sno_ni_patch, default='inactive')

    this%fsr_sno_vd_patch(begp:endp) = spval
    call hist_addfld1d (fname='SNOFSRVD', units='W/m^2',  &
         avgflag='A', long_name='direct vis reflected solar radiation from snow', &
         ptr_patch=this%fsr_sno_vd_patch, default='inactive')

    this%fsr_sno_nd_patch(begp:endp) = spval
    call hist_addfld1d (fname='SNOFSRND', units='W/m^2',  &
         avgflag='A', long_name='direct nir reflected solar radiation from snow', &
         ptr_patch=this%fsr_sno_nd_patch, default='inactive')

    this%fsr_sno_vi_patch(begp:endp) = spval
    call hist_addfld1d (fname='SNOFSRVI', units='W/m^2',  &
         avgflag='A', long_name='diffuse vis reflected solar radiation from snow', &
         ptr_patch=this%fsr_sno_vi_patch, default='inactive')

    this%fsr_sno_ni_patch(begp:endp) = spval
    call hist_addfld1d (fname='SNOFSRNI', units='W/m^2',  &
         avgflag='A', long_name='diffuse nir reflected solar radiation from snow', &
         ptr_patch=this%fsr_sno_ni_patch, default='inactive')

  end subroutine InitHistory

  !------------------------------------------------------------------------
  subroutine InitCold(this, bounds)
    !
    ! !USES:
    !
    ! !ARGUMENTS:
    class(surfrad_type) :: this
    type(bounds_type), intent(in) :: bounds
    !
    ! !LOCAL VARIABLES:
    integer :: p,l
    !-----------------------------------------------------------------------

    ! nothing for now

  end subroutine InitCold

  !------------------------------------------------------------------------------
  subroutine SurfaceRadiation(bounds, num_nourbanp, filter_nourbanp, &
       num_urbanp, filter_urbanp, num_urbanc, filter_urbanc, &
       atm2lnd_vars, canopystate_vars, surfalb_vars, &
       solarabs_vars, surfrad_vars)
     !
     ! !DESCRIPTION:
     ! Solar fluxes absorbed by vegetation and ground surface
     ! Note possible problem when land is on different grid than atmosphere.
     ! Land may have sun above the horizon (coszen > 0) but atmosphere may
     ! have sun below the horizon (forc_solad = 0 and forc_solai = 0). This is okay
     ! because all fluxes (absorbed, reflected, transmitted) are multiplied
     ! by the incoming flux and all will equal zero.
     ! Atmosphere may have sun above horizon (forc_solad > 0 and forc_solai > 0) but
     ! land may have sun below horizon. This is okay because fabd, fabi,
     ! ftdd, ftid, and ftii all equal zero so that sabv=sabg=fsa=0. Also,
     ! albd and albi equal one so that fsr=forc_solad+forc_solai. In other words, all
     ! the radiation is reflected. NDVI should equal zero in this case.
     ! However, the way the code is currently implemented this is only true
     ! if (forc_solad+forc_solai)|vis = (forc_solad+forc_solai)|nir.
     ! Output variables are parsun,parsha,sabv,sabg,fsa,fsr,ndvi
     !
     ! !USES:
      !$acc routine seq
     use elm_varpar       , only : numrad, nlevsno
     use elm_varcon       , only : spval, degpsec, isecspday
     use landunit_varcon  , only : istsoil, istcrop
     use elm_varctl       , only : subgridflag, use_snicar_frc, use_finetop_rad
     use SnowSnicarMod    , only : DO_SNO_OC
     !
     ! !ARGUMENTS:
     type(bounds_type)      , intent(in)    :: bounds
     integer                , intent(in)    :: num_nourbanp       ! number of patches in non-urban points in pft filter
     integer                , intent(in)    :: filter_nourbanp(:) ! patch filter for non-urban points
     integer                , intent(in)    :: num_urbanp         ! number of patches in non-urban points in pft filter
     integer                , intent(in)    :: filter_urbanp(:)   ! patch filter for non-urban points
     integer                , intent(in)    :: num_urbanc         ! number of urban columns in clump
     integer                , intent(in)    :: filter_urbanc(:)   ! urban column filter
     type(atm2lnd_type)     , intent(in)    :: atm2lnd_vars
     type(surfalb_type)     , intent(inout) :: surfalb_vars
     type(canopystate_type) , intent(inout) :: canopystate_vars
     type(solarabs_type)    , intent(inout) :: solarabs_vars
     type(surfrad_type)     , intent(inout) :: surfrad_vars
     real(r8)                    :: dtime
     integer   ::  secs
     !
     ! !LOCAL VARIABLES:
     integer , parameter :: nband = numrad           ! number of solar radiation waveband classes
     real(r8), parameter :: mpe = 1.e-06_r8          ! prevents overflow for division by zero
     integer  :: fp                                  ! non-urban filter pft index
     integer  :: p                                   ! patch index
     integer  :: c                                   ! column index
     integer  :: l                                   ! landunit index
     integer  :: t                                   ! topounit index
     integer  :: g                                   ! grid cell index
     integer  :: ib                                  ! waveband number (1=vis, 2=nir)
     integer  :: iv                                  ! canopy layer
     real(r8) :: absrad                              ! absorbed solar radiation (W/m**2)
     integer  :: i                                   ! layer index [idx]
     real(r8) :: rnir                                ! reflected solar radiation [nir] (W/m**2)
     real(r8) :: rvis                                ! reflected solar radiation [vis] (W/m**2)
     real(r8) :: trd(bounds%begp:bounds%endp,numrad) ! transmitted solar radiation: direct (W/m**2)
     real(r8) :: tri(bounds%begp:bounds%endp,numrad) ! transmitted solar radiation: diffuse (W/m**2)
     real(r8) :: cad(bounds%begp:bounds%endp,numrad) ! direct beam absorbed by canopy (W/m**2)
     real(r8) :: cai(bounds%begp:bounds%endp,numrad) ! diffuse radiation absorbed by canopy (W/m**2)
     integer  :: local_secp1                         ! seconds into current date in local time
     integer  :: year,month,day                      ! calendar info for current time step
     real(r8) :: sabg_snl_sum                        ! temporary, absorbed energy in all active snow layers [W/m2]
     real(r8) :: absrad_pur                          ! temp: absorbed solar radiation by pure snow [W/m2]
     real(r8) :: absrad_bc                           ! temp: absorbed solar radiation without BC [W/m2]
     real(r8) :: absrad_oc                           ! temp: absorbed solar radiation without OC [W/m2]
     real(r8) :: absrad_dst                          ! temp: absorbed solar radiation without dust [W/m2]
     real(r8) :: sabg_pur(bounds%begp:bounds%endp)   ! solar radiation absorbed by ground with pure snow [W/m2]
     real(r8) :: sabg_bc(bounds%begp:bounds%endp)    ! solar radiation absorbed by ground without BC [W/m2]
     real(r8) :: sabg_oc(bounds%begp:bounds%endp)    ! solar radiation absorbed by ground without OC [W/m2]
     real(r8) :: sabg_dst(bounds%begp:bounds%endp)   ! solar radiation absorbed by ground without dust [W/m2]
     real(r8) :: parveg(bounds%begp:bounds%endp)     ! absorbed par by vegetation (W/m**2)
     real(r8) :: ground_sw_scale                     ! structure reduction of ground shortwave absorption [-]
     !
     integer, parameter :: noonsec   = isecspday / 2 ! seconds at local noon
     !
     !------------------------------------------------------------------------------

     associate(                                                     &
          snl             =>    col_pp%snl                           , & ! Input:  [integer  (:)   ] negative number of snow layers [nbr]

          forc_solad      =>    top_af%solad                      , & ! Input:  [real(r8) (:,:) ] direct beam radiation (W/m**2)
          forc_solai      =>    top_af%solai                      , & ! Input:  [real(r8) (:,:) ] diffuse radiation (W/m**2)
          forc_solad_pp   =>    top_af%solad_pp                   , & ! Input:  [real(r8) (:,:) ] direct beam radiation under PP (W/m**2)
          forc_solai_pp   =>    top_af%solai_pp                   , & ! Input:  [real(r8) (:,:) ] diffuse radiation under PP (W/m**2)

          snow_depth      =>    col_ws%snow_depth    , & ! Input:  [real(r8) (:)   ] snow height (m)
          frac_sno        =>    col_ws%frac_sno      , & ! Input:  [real(r8) (:)   ] fraction of ground covered by snow (0 to 1)

          nrad            =>    surfalb_vars%nrad_patch           , & ! Input:  [integer  (:)   ] number of canopy layers, above snow for radiative transfer
          coszen          =>    surfalb_vars%coszen_col           , & ! Input:  [real(r8) (:)   ] column cosine of solar zenith angle
          albgrd          =>    surfalb_vars%albgrd_col           , & ! Input:  [real(r8) (:,:) ] ground albedo (direct)
          albgri          =>    surfalb_vars%albgri_col           , & ! Input:  [real(r8) (:,:) ] ground albedo (diffuse)
          albsod          =>    surfalb_vars%albsod_col           , & ! Input:  [real(r8) (:,:) ] direct-beam soil albedo (col,bnd) [frc]
          albgrd_oc       =>    surfalb_vars%albgrd_oc_col        , & ! Input:  [real(r8) (:,:) ] ground albedo without OC (direct) (col,bnd)
          albgri_oc       =>    surfalb_vars%albgri_oc_col        , & ! Input:  [real(r8) (:,:) ] ground albedo without OC (diffuse) (col,bnd)
          albgrd_dst      =>    surfalb_vars%albgrd_dst_col       , & ! Input:  [real(r8) (:,:) ] ground albedo without dust (direct) (col,bnd)
          albgri_dst      =>    surfalb_vars%albgri_dst_col       , & ! Input:  [real(r8) (:,:) ] ground albedo without dust (diffuse) (col,bnd)
          albsnd_hst      =>    surfalb_vars%albsnd_hst_col       , & ! Input:  [real(r8) (:,:) ] snow albedo, direct, for history files (col,bnd) [frc]
          albsni_hst      =>    surfalb_vars%albsni_hst_col       , & ! Input:  [real(r8) (:,:) ] snow ground albedo, diffuse, for history files (col,bnd
          flx_absdv       =>    surfalb_vars%flx_absdv_col        , & ! Input:  [real(r8) (:,:) ] direct flux absorption factor (col,lyr): VIS [frc]
          flx_absdn       =>    surfalb_vars%flx_absdn_col        , & ! Input:  [real(r8) (:,:) ] direct flux absorption factor (col,lyr): NIR [frc]
          flx_absiv       =>    surfalb_vars%flx_absiv_col        , & ! Input:  [real(r8) (:,:) ] diffuse flux absorption factor (col,lyr): VIS [frc]
          flx_absin       =>    surfalb_vars%flx_absin_col        , & ! Input:  [real(r8) (:,:) ] diffuse flux absorption factor (col,lyr): NIR [frc]
          albsoi          =>    surfalb_vars%albsoi_col           , & ! Input:  [real(r8) (:,:) ] diffuse soil albedo (col,bnd) [frc]
          albd            =>    surfalb_vars%albd_patch           , & ! Input:  [real(r8) (:,:) ] surface albedo (direct)
          albi            =>    surfalb_vars%albi_patch           , & ! Input:  [real(r8) (:,:) ] surface albedo (diffuse)
          fabd            =>    surfalb_vars%fabd_patch           , & ! Input:  [real(r8) (:,:) ] flux absorbed by canopy per unit direct flux
          fabd_sun        =>    surfalb_vars%fabd_sun_patch       , & ! Input:  [real(r8) (:,:) ] flux absorbed by sunlit canopy per unit direct flux
          fabd_sha        =>    surfalb_vars%fabd_sha_patch       , & ! Input:  [real(r8) (:,:) ] flux absorbed by shaded canopy per unit direct flux
          fabi            =>    surfalb_vars%fabi_patch           , & ! Input:  [real(r8) (:,:) ] flux absorbed by canopy per unit diffuse flux
          fabi_sun        =>    surfalb_vars%fabi_sun_patch       , & ! Input:  [real(r8) (:,:) ] flux absorbed by sunlit canopy per unit diffuse flux
          fabi_sha        =>    surfalb_vars%fabi_sha_patch       , & ! Input:  [real(r8) (:,:) ] flux absorbed by shaded canopy per unit diffuse flux
          ftdd            =>    surfalb_vars%ftdd_patch           , & ! Input:  [real(r8) (:,:) ] down direct flux below canopy per unit direct flux
          ftid            =>    surfalb_vars%ftid_patch           , & ! Input:  [real(r8) (:,:) ] down diffuse flux below canopy per unit direct flux
          ftii            =>    surfalb_vars%ftii_patch           , & ! Input:  [real(r8) (:,:) ] down diffuse flux below canopy per unit diffuse flux
          fabd_sun_z      =>    surfalb_vars%fabd_sun_z_patch     , & ! Input:  [real(r8) (:,:) ] absorbed sunlit leaf direct  PAR (per unit lai+sai) for each canopy layer
          fabd_sha_z      =>    surfalb_vars%fabd_sha_z_patch     , & ! Input:  [real(r8) (:,:) ] absorbed shaded leaf direct  PAR (per unit lai+sai) for each canopy layer
          fabi_sun_z      =>    surfalb_vars%fabi_sun_z_patch     , & ! Input:  [real(r8) (:,:) ] absorbed sunlit leaf diffuse PAR (per unit lai+sai) for each canopy layer
          fabi_sha_z      =>    surfalb_vars%fabi_sha_z_patch     , & ! Input:  [real(r8) (:,:) ] absorbed shaded leaf diffuse PAR (per unit lai+sai) for each canopy layer
          albgrd_pur      =>    surfalb_vars%albgrd_pur_col       , & ! Input:  [real(r8) (:,:) ] pure snow ground albedo (direct)
          albgri_pur      =>    surfalb_vars%albgri_pur_col       , & ! Input:  [real(r8) (:,:) ] pure snow ground albedo (diffuse)
          albgrd_bc       =>    surfalb_vars%albgrd_bc_col        , & ! Input:  [real(r8) (:,:) ] ground albedo without BC (direct) (col,bnd)
          albgri_bc       =>    surfalb_vars%albgri_bc_col        , & ! Input:  [real(r8) (:,:) ] ground albedo without BC (diffuse) (col,bnd)
          tlai            =>    canopystate_vars%tlai_patch       , & ! Input:  [real(r8) (:)   ] one-sided leaf area index
          elai            =>    canopystate_vars%elai_patch       , & ! Input:  [real(r8) (:)   ] one-sided leaf area index with burying by snow
          esai            =>    canopystate_vars%esai_patch       , & ! Input:  [real(r8) (:)   ] one-sided stem area index with burying by snow
          fsun            =>    canopystate_vars%fsun_patch       , & ! Output: [real(r8) (:)   ] sunlit fraction of canopy
          fsa             =>    solarabs_vars%fsa_patch           , & ! Output: [real(r8) (:)   ] solar radiation absorbed (total) (W/m**2)
          fsr             =>    solarabs_vars%fsr_patch           , & ! Output: [real(r8) (:)   ] solar radiation reflected (W/m**2)
          sabv            =>    solarabs_vars%sabv_patch          , & ! Output: [real(r8) (:)   ] solar radiation absorbed by vegetation (W/m**2)
          sabg            =>    solarabs_vars%sabg_patch          , & ! Output: [real(r8) (:)   ] solar radiation absorbed by ground (W/m**2)
          sabg_pen        =>    solarabs_vars%sabg_pen_patch      , & ! Output: [real(r8) (:)   ] solar (rural) radiation penetrating top soisno layer (W/m**2)
          sabg_soil       =>    solarabs_vars%sabg_soil_patch     , & ! Output: [real(r8) (:)   ] solar radiation absorbed by soil (W/m**2)
          sabg_snow       =>    solarabs_vars%sabg_snow_patch     , & ! Output: [real(r8) (:)   ] solar radiation absorbed by snow (W/m**2)
          sabg_lyr        =>    solarabs_vars%sabg_lyr_patch      , & ! Output: [real(r8) (:,:) ] absorbed radiative flux (pft,lyr) [W/m2]
          fsr_nir_d       =>    solarabs_vars%fsr_nir_d_patch     , & ! Output: [real(r8) (:)   ] reflected direct beam nir solar radiation (W/m**2)
          fsr_nir_i       =>    solarabs_vars%fsr_nir_i_patch     , & ! Output: [real(r8) (:)   ] reflected diffuse nir solar radiation (W/m**2)
          fsr_nir_d_ln    =>    solarabs_vars%fsr_nir_d_ln_patch  , & ! Output: [real(r8) (:)   ] reflected direct beam nir solar rad at local noon (W/m**2)
          fsds_nir_d      =>    solarabs_vars%fsds_nir_d_patch    , & ! Output: [real(r8) (:)   ] incident direct beam nir solar radiation (W/m**2)
          fsds_nir_d_ln   =>    solarabs_vars%fsds_nir_d_ln_patch , & ! Output: [real(r8) (:)   ] incident direct beam nir solar rad at local noon (W/m**2)
          fsds_nir_i      =>    solarabs_vars%fsds_nir_i_patch    , & ! Output: [real(r8) (:)   ] incident diffuse nir solar radiation (W/m**2)
          fsa_r           =>    solarabs_vars%fsa_r_patch         , & ! Output: [real(r8) (:)   ] rural solar radiation absorbed (total) (W/m**2)
          sub_surf_abs_SW =>    solarabs_vars%sub_surf_abs_SW_col , & ! Output: [real(r8) (:)   ] percent of solar radiation absorbed below first snow layer (W/M**2)
          parveg_ln       =>    surfrad_vars%parveg_ln_patch      , & ! Output: [real(r8) (:)   ] absorbed par by vegetation at local noon (W/m**2)
          fsr_vis_d       =>    surfrad_vars%fsr_vis_d_patch      , & ! Output: [real(r8) (:)   ] reflected direct beam vis solar radiation (W/m**2)
          fsr_vis_i       =>    surfrad_vars%fsr_vis_i_patch      , & ! Output: [real(r8) (:)   ] reflected diffuse vis solar radiation (W/m**2)
          fsds_vis_i_ln   =>    surfrad_vars%fsds_vis_i_ln_patch  , & ! Output: [real(r8) (:)   ] incident diffuse beam vis solar rad at local noon (W/m**2)
          fsr_vis_d_ln    =>    surfrad_vars%fsr_vis_d_ln_patch   , & ! Output: [real(r8) (:)   ] reflected direct beam vis solar rad at local noon (W/m**2)
          fsds_vis_d      =>    surfrad_vars%fsds_vis_d_patch     , & ! Output: [real(r8) (:)   ] incident direct beam vis solar radiation (W/m**2)
          fsds_vis_i      =>    surfrad_vars%fsds_vis_i_patch     , & ! Output: [real(r8) (:)   ] incident diffuse vis solar radiation (W/m**2)
          fsds_vis_d_ln   =>    surfrad_vars%fsds_vis_d_ln_patch  , & ! Output: [real(r8) (:)   ] incident direct beam vis solar rad at local noon (W/m**2)
          sfc_frc_aer     =>    surfrad_vars%sfc_frc_aer_patch    , & ! Output: [real(r8) (:)   ] surface forcing of snow with all aerosols (pft) [W/m2]
          sfc_frc_aer_sno =>    surfrad_vars%sfc_frc_aer_sno_patch, & ! Output: [real(r8) (:)   ] surface forcing of snow with all aerosols, averaged only when snow is present (pft) [W/m2]
          sfc_frc_bc      =>    surfrad_vars%sfc_frc_bc_patch     , & ! Output: [real(r8) (:)   ] surface forcing of snow with BC (pft) [W/m2]
          sfc_frc_bc_sno  =>    surfrad_vars%sfc_frc_bc_sno_patch , & ! Output: [real(r8) (:)   ] surface forcing of snow with BC, averaged only when snow is present (pft) [W/m2]
          sfc_frc_oc      =>    surfrad_vars%sfc_frc_oc_patch     , & ! Output: [real(r8) (:)   ] surface forcing of snow with OC (pft) [W/m2]
          sfc_frc_oc_sno  =>    surfrad_vars%sfc_frc_oc_sno_patch , & ! Output: [real(r8) (:)   ] surface forcing of snow with OC, averaged only when snow is present (pft) [W/m2]
          sfc_frc_dst     =>    surfrad_vars%sfc_frc_dst_patch    , & ! Output: [real(r8) (:)   ] surface forcing of snow with dust (pft) [W/m2]
          sfc_frc_dst_sno =>    surfrad_vars%sfc_frc_dst_sno_patch, & ! Output: [real(r8) (:)   ] surface forcing of snow with dust, averaged only when snow is present (pft) [W/m2]
          fsr_sno_vd      =>    surfrad_vars%fsr_sno_vd_patch     , & ! Output: [real(r8) (:)   ] reflected visible, direct radiation from snow (for history files) (pft) [W/m2]
          fsr_sno_nd      =>    surfrad_vars%fsr_sno_nd_patch     , & ! Output: [real(r8) (:)   ] reflected near-IR, direct radiation from snow (for history files) (pft) [W/m2]
          fsr_sno_vi      =>    surfrad_vars%fsr_sno_vi_patch     , & ! Output: [real(r8) (:)   ] reflected visible, diffuse radiation from snow (for history files) (pft) [W/m2]
          fsr_sno_ni      =>    surfrad_vars%fsr_sno_ni_patch     , & ! Output: [real(r8) (:)   ] reflected near-IR, diffuse radiation from snow (for history files) (pft) [W/m2]
          fsds_sno_vd     =>    surfrad_vars%fsds_sno_vd_patch    , & ! Output: [real(r8) (:)   ] incident visible, direct radiation on snow (for history files) (pft) [W/m2]
          fsds_sno_nd     =>    surfrad_vars%fsds_sno_nd_patch    , & ! Output: [real(r8) (:)   ] incident near-IR, direct radiation on snow (for history files) (pft) [W/m2]
          fsds_sno_vi     =>    surfrad_vars%fsds_sno_vi_patch    , & ! Output: [real(r8) (:)   ] incident visible, diffuse radiation on snow (for history files) (pft) [W/m2]
          fsds_sno_ni     =>    surfrad_vars%fsds_sno_ni_patch      & ! Output: [real(r8) (:)   ] incident near-IR, diffuse radiation on snow (for history files) (pft) [W/m2]
          )

          dtime = dtime_mod
          secs = secs_curr 

       if (.not. use_finetop_rad) then
          forc_solad_pp(:,:) = forc_solad(:,:)
          forc_solai_pp(:,:) = forc_solai(:,:)
       end if

       ! Initialize fluxes
       do fp = 1,num_nourbanp
          p = filter_nourbanp(fp)
          l = veg_pp%landunit(p)
          sabg_soil(p)  = 0._r8
          sabg_snow(p)  = 0._r8
          sabg(p)       = 0._r8
          sabv(p)       = 0._r8
          fsa(p)        = 0._r8
        if (veg_pp%is_on_soil_col(p) .or. veg_pp%is_on_crop_col(p)) then
           fsa_r(p) = 0._r8
        end if
          sabg_lyr(p,:) = 0._r8
          sabg_pur(p)   = 0._r8
          sabg_bc(p)    = 0._r8
          sabg_oc(p)    = 0._r8
          sabg_dst(p)   = 0._r8

       end do

       ! zero-out fsun for the urban patches
       ! the non-urban patches were set prior to this call
       ! and split into ed and non-ed specific functions
       do fp = 1,num_urbanp
          p = filter_urbanp(fp)
          fsun(p) = 0._r8
       end do

       ! Loop over nband wavebands
       do ib = 1, nband
          do fp = 1,num_nourbanp
             p = filter_nourbanp(fp)
             c = veg_pp%column(p)
             l = veg_pp%landunit(p)
             t = veg_pp%topounit(p)
             g = veg_pp%gridcell(p)
             if (use_surface_structure_shading) then
                ground_sw_scale = 1._r8 - top_pp%structure_shade_frac(t) * &
                     (1._r8 - top_pp%structure_light_trans(t))
             end if

             ! Absorbed by canopy

             cad(p,ib) = forc_solad(t,ib)*fabd(p,ib)
             cai(p,ib) = forc_solai(t,ib)*fabi(p,ib)
             sabv(p) = sabv(p) + cad(p,ib) + cai(p,ib)
             fsa(p)  = fsa(p)  + cad(p,ib) + cai(p,ib)
             if (ib == 1) then
                parveg(p) = cad(p,ib) + cai(p,ib)
             end if
             if (veg_pp%is_on_soil_col(p) .or. veg_pp%is_on_crop_col(p)) then
                fsa_r(p)  = fsa_r(p)  + cad(p,ib) + cai(p,ib)
             end if

             ! Transmitted = solar fluxes incident on ground

             trd(p,ib) = forc_solad(t,ib)*ftdd(p,ib)
             tri(p,ib) = forc_solad(t,ib)*ftid(p,ib) + forc_solai(t,ib)*ftii(p,ib)
             ! Solar radiation absorbed by ground surface
             ! calculate absorbed solar by soil/snow separately
             absrad  = trd(p,ib)*(1._r8-albsod(c,ib)) + tri(p,ib)*(1._r8-albsoi(c,ib))
             if (use_surface_structure_shading) absrad = absrad * ground_sw_scale
             sabg_soil(p) = sabg_soil(p) + absrad
             absrad  = trd(p,ib)*(1._r8-albsnd_hst(c,ib)) + tri(p,ib)*(1._r8-albsni_hst(c,ib))
             if (use_surface_structure_shading) absrad = absrad * ground_sw_scale
             sabg_snow(p) = sabg_snow(p) + absrad
             absrad  = trd(p,ib)*(1._r8-albgrd(c,ib)) + tri(p,ib)*(1._r8-albgri(c,ib))
             if (use_surface_structure_shading) absrad = absrad * ground_sw_scale
             sabg(p) = sabg(p) + absrad
             fsa(p)  = fsa(p)  + absrad
             if (veg_pp%is_on_soil_col(p) .or. veg_pp%is_on_crop_col(p)) then
                fsa_r(p)  = fsa_r(p)  + absrad
             end if
             if (snl(c) == 0) then
                sabg_snow(p) = sabg(p)
                sabg_soil(p) = sabg(p)
             endif
             ! if no subgrid fluxes, make sure to set both components equal to weighted average
             if (subgridflag == 0 .or. lun_pp%itype(l) == istdlak) then
                sabg_snow(p) = sabg(p)
                sabg_soil(p) = sabg(p)
             endif

             if (use_snicar_frc) then
                ! Solar radiation absorbed by ground surface without BC
                absrad_bc = trd(p,ib)*(1._r8-albgrd_bc(c,ib)) + tri(p,ib)*(1._r8-albgri_bc(c,ib))
                if (use_surface_structure_shading) absrad_bc = absrad_bc * ground_sw_scale
                sabg_bc(p) = sabg_bc(p) + absrad_bc

                ! Solar radiation absorbed by ground surface without OC
                absrad_oc = trd(p,ib)*(1._r8-albgrd_oc(c,ib)) + tri(p,ib)*(1._r8-albgri_oc(c,ib))
                if (use_surface_structure_shading) absrad_oc = absrad_oc * ground_sw_scale
                sabg_oc(p) = sabg_oc(p) + absrad_oc

                ! Solar radiation absorbed by ground surface without dust
                absrad_dst = trd(p,ib)*(1._r8-albgrd_dst(c,ib)) + tri(p,ib)*(1._r8-albgri_dst(c,ib))
                if (use_surface_structure_shading) absrad_dst = absrad_dst * ground_sw_scale
                sabg_dst(p) = sabg_dst(p) + absrad_dst

                ! Solar radiation absorbed by ground surface without any aerosols
                absrad_pur = trd(p,ib)*(1._r8-albgrd_pur(c,ib)) + tri(p,ib)*(1._r8-albgri_pur(c,ib))
                if (use_surface_structure_shading) absrad_pur = absrad_pur * ground_sw_scale
                sabg_pur(p) = sabg_pur(p) + absrad_pur
             end if

          end do ! end of pft loop
       end do ! end nbands loop

       !   compute absorbed flux in each snow layer and top soil layer,
       !   based on flux factors computed in the radiative transfer portion of SNICAR.
       do fp = 1,num_nourbanp
          p = filter_nourbanp(fp)
          c = veg_pp%column(p)
          l = veg_pp%landunit(p)
          t = veg_pp%topounit(p)
          if (use_surface_structure_shading) then
             ground_sw_scale = 1._r8 - top_pp%structure_shade_frac(t) * &
                  (1._r8 - top_pp%structure_light_trans(t))
          end if
          sabg_snl_sum = 0._r8

          sub_surf_abs_SW(c) = 0._r8

          ! CASE1: No snow layers: all energy is absorbed in top soil layer
          if (snl(c) == 0) then
             sabg_lyr(p,:) = 0._r8
             sabg_lyr(p,1) = sabg(p)
             sabg_snl_sum  = sabg_lyr(p,1)

             ! CASE 2: Snow layers present: absorbed radiation is scaled according to
             ! flux factors computed by SNICAR
          else
             do i = -nlevsno+1,1,1
                sabg_lyr(p,i) = flx_absdv(c,i)*trd(p,1) + flx_absdn(c,i)*trd(p,2) + &
                     flx_absiv(c,i)*tri(p,1) + flx_absin(c,i)*tri(p,2)
                if (use_surface_structure_shading) sabg_lyr(p,i) = sabg_lyr(p,i) * ground_sw_scale
                ! summed radiation in active snow layers:
                if (i >= snl(c)+1) then
                   sabg_snl_sum = sabg_snl_sum + sabg_lyr(p,i)
                endif
                if (i > snl(c)+1) then ! if snow layer is below surface snow layer
                   !accumulate subsurface flux as a diagnostic for history file
                   sub_surf_abs_SW(c) = sub_surf_abs_SW(c) + sabg_lyr(p,i)
                endif
             enddo

             ! Divide absorbed by total, to get % absorbed in subsurface
             if (sabg_snl_sum /= 0._r8) then
                sub_surf_abs_SW(c) = sub_surf_abs_SW(c)/sabg_snl_sum
             else
                sub_surf_abs_SW(c) = 0._r8
             endif

             ! Error handling: The situation below can occur when solar radiation is
             ! NOT computed every timestep.
             ! When the number of snow layers has changed in between computations of the
             ! absorbed solar energy in each layer, we must redistribute the absorbed energy
             ! to avoid physically unrealistic conditions. The assumptions made below are
             ! somewhat arbitrary, but this situation does not arise very frequently.
             ! This error handling is implemented to accomodate any value of the
             ! radiation frequency.
             ! change condition to match sabg_snow isntead of sabg
             if (abs(sabg_snl_sum-sabg_snow(p)) > 0.00001_r8) then
                if (snl(c) == 0) then
                   sabg_lyr(p,-nlevsno+1:0) = 0._r8
                   sabg_lyr(p,1) = sabg(p)
                elseif (snl(c) == -1) then
                   sabg_lyr(p,-nlevsno+1:-1) = 0._r8
                   sabg_lyr(p,0) = sabg_snow(p)*0.6_r8
                   sabg_lyr(p,1) = sabg_snow(p)*0.4_r8
                else
                   sabg_lyr(p,:) = 0._r8
                   sabg_lyr(p,snl(c)+1) = sabg_snow(p)*0.75_r8
                   sabg_lyr(p,snl(c)+2) = sabg_snow(p)*0.25_r8
                endif
             endif

             ! If shallow snow depth, all solar radiation absorbed in top or top two snow layers
             ! to prevent unrealistic timestep soil warming
             if (subgridflag == 0 .or. col_pp%is_lake(c)) then
                if (snow_depth(c) < 0.10_r8) then
                   if (snl(c) == 0) then
                      sabg_lyr(p,-nlevsno+1:0) = 0._r8
                      sabg_lyr(p,1) = sabg(p)
                   elseif (snl(c) == -1) then
                      sabg_lyr(p,-nlevsno+1:-1) = 0._r8
                      sabg_lyr(p,0) = sabg(p)
                      sabg_lyr(p,1) = 0._r8
                   else
                      sabg_lyr(p,:) = 0._r8
                      sabg_lyr(p,snl(c)+1) = sabg(p)*0.75_r8
                      sabg_lyr(p,snl(c)+2) = sabg(p)*0.25_r8
                   endif
                endif
             endif
          endif

          ! This situation should not happen:
          if (abs(sum(sabg_lyr(p,:))-sabg_snow(p)) > 0.00001_r8) then
#ifndef _OPENACC
             write(iulog,*)"SNICAR ERROR: Absorbed ground radiation not equal to summed snow layer radiation"
             write(iulog,*)"Diff        = ",sum(sabg_lyr(p,:))-sabg_snow(p)
             write(iulog,*)"sabg_snow(p)= ",sabg_snow(p)
             write(iulog,*)"sabg_sum(p) = ",sum(sabg_lyr(p,:))
             write(iulog,*)"snl(c)      = ",snl(c)
             write(iulog,*)"flx_absdv1  = ",trd(p,1)*(1.-albgrd(c,1))
             write(iulog,*)"flx_absdv2  = ",sum(flx_absdv(c,:))*trd(p,1)
             write(iulog,*)"flx_absiv1  = ",tri(p,1)*(1.-albgri(c,1))
             write(iulog,*)"flx_absiv2  = ",sum(flx_absiv(c,:))*tri(p,1)
             write(iulog,*)"flx_absdn1  = ",trd(p,2)*(1.-albgrd(c,2))
             write(iulog,*)"flx_absdn2  = ",sum(flx_absdn(c,:))*trd(p,2)
             write(iulog,*)"flx_absin1  = ",tri(p,2)*(1.-albgri(c,2))
             write(iulog,*)"flx_absin2  = ",sum(flx_absin(c,:))*tri(p,2)
             write(iulog,*)"albgrd_nir  = ",albgrd(c,2)
             write(iulog,*)"coszen      = ",coszen(c)
             call endrun(decomp_index=c, elmlevel=namec, msg=errmsg(__FILE__, __LINE__))
#endif
          endif

          ! Diagnostic: shortwave penetrating ground (e.g. top layer)
          if (veg_pp%is_on_soil_col(p) .or. veg_pp%is_on_crop_col(p)) then
             sabg_pen(p) = sabg(p) - sabg_lyr(p, snl(c)+1)
          end if

          if (use_snicar_frc) then

             ! BC aerosol forcing (pft-level):
             sfc_frc_bc(p) = sabg(p) - sabg_bc(p)

             ! OC aerosol forcing (pft-level):
             if (DO_SNO_OC) then
                sfc_frc_oc(p) = sabg(p) - sabg_oc(p)
             else
                sfc_frc_oc(p) = 0._r8
             endif

             ! dust aerosol forcing (pft-level):
             sfc_frc_dst(p) = sabg(p) - sabg_dst(p)

             ! all-aerosol forcing (pft-level):
             sfc_frc_aer(p) = sabg(p) - sabg_pur(p)

             ! forcings averaged only over snow:
             if (frac_sno(c) > 0._r8) then
                sfc_frc_bc_sno(p)  = sfc_frc_bc(p)/frac_sno(c)
                sfc_frc_oc_sno(p)  = sfc_frc_oc(p)/frac_sno(c)
                sfc_frc_dst_sno(p) = sfc_frc_dst(p)/frac_sno(c)
                sfc_frc_aer_sno(p) = sfc_frc_aer(p)/frac_sno(c)
             else
                sfc_frc_bc_sno(p)  = spval
                sfc_frc_oc_sno(p)  = spval
                sfc_frc_dst_sno(p) = spval
                sfc_frc_aer_sno(p) = spval
             endif
          end if
       enddo

       ! Radiation diagnostics
       do fp = 1,num_nourbanp
          p = filter_nourbanp(fp)
          c = veg_pp%column(p)
          t = veg_pp%topounit(p)
          g = veg_pp%gridcell(p)
          if (use_surface_structure_shading) then
             ground_sw_scale = 1._r8 - top_pp%structure_shade_frac(t) * &
                  (1._r8 - top_pp%structure_light_trans(t))
          end if

          ! NDVI and reflected solar radiation

          rvis = albd(p,1)*forc_solad(t,1) + albi(p,1)*forc_solai(t,1)
          rnir = albd(p,2)*forc_solad(t,2) + albi(p,2)*forc_solai(t,2)
          if (use_surface_structure_shading) then
             rvis = rvis + (trd(p,1)*(1._r8-albgrd(c,1)) + tri(p,1)*(1._r8-albgri(c,1))) * &
                  (1._r8-ground_sw_scale)
             rnir = rnir + (trd(p,2)*(1._r8-albgrd(c,2)) + tri(p,2)*(1._r8-albgri(c,2))) * &
                  (1._r8-ground_sw_scale)
          end if
          fsr(p) = rvis + rnir

          fsds_vis_d(p) = forc_solad(t,1)
          fsds_nir_d(p) = forc_solad(t,2)
          fsds_vis_i(p) = forc_solai(t,1)
          fsds_nir_i(p) = forc_solai(t,2)
          fsr_vis_d(p)  = albd(p,1)*forc_solad(t,1)
          fsr_nir_d(p)  = albd(p,2)*forc_solad(t,2)
          fsr_vis_i(p)  = albi(p,1)*forc_solai(t,1)
          fsr_nir_i(p)  = albi(p,2)*forc_solai(t,2)
          if (use_surface_structure_shading) then
             fsr_vis_d(p) = fsr_vis_d(p) + trd(p,1)*(1._r8-albgrd(c,1))*(1._r8-ground_sw_scale)
             fsr_nir_d(p) = fsr_nir_d(p) + trd(p,2)*(1._r8-albgrd(c,2))*(1._r8-ground_sw_scale)
             fsr_vis_i(p) = fsr_vis_i(p) + tri(p,1)*(1._r8-albgri(c,1))*(1._r8-ground_sw_scale)
             fsr_nir_i(p) = fsr_nir_i(p) + tri(p,2)*(1._r8-albgri(c,2))*(1._r8-ground_sw_scale)
          end if

          solarabs_vars%fsr_vis_d_patch(p) = fsr_vis_d(p)
          solarabs_vars%fsr_vis_i_patch(p) = fsr_vis_i(p)

          local_secp1 = secs + nint((grc_pp%londeg(g)/degpsec)/dtime)*dtime
          local_secp1 = mod(local_secp1,isecspday)
          if (local_secp1 == isecspday/2) then
             fsds_vis_d_ln(p) = forc_solad(t,1)
             fsds_nir_d_ln(p) = forc_solad(t,2)
             fsr_vis_d_ln(p) = albd(p,1)*forc_solad(t,1)
             fsr_nir_d_ln(p) = albd(p,2)*forc_solad(t,2)
             if (use_surface_structure_shading) then
                fsr_vis_d_ln(p) = fsr_vis_d(p)
                fsr_nir_d_ln(p) = fsr_nir_d(p)
             end if
             fsds_vis_i_ln(p) = forc_solai(t,1)
             parveg_ln(p)     = parveg(p)
          else
             fsds_vis_d_ln(p) = spval
             fsds_nir_d_ln(p) = spval
             fsr_vis_d_ln(p) = spval
             fsr_nir_d_ln(p) = spval
             fsds_vis_i_ln(p) = spval
             parveg_ln(p)     = spval
          end if

          ! diagnostic variables (downwelling and absorbed radiation partitioning) for history files
          ! (OPTIONAL)
          c = veg_pp%column(p)
          if (snl(c) < 0) then
             fsds_sno_vd(p) = forc_solad(t,1)
             fsds_sno_nd(p) = forc_solad(t,2)
             fsds_sno_vi(p) = forc_solai(t,1)
             fsds_sno_ni(p) = forc_solai(t,2)

             fsr_sno_vd(p) = fsds_vis_d(p)*albsnd_hst(c,1)
             fsr_sno_nd(p) = fsds_nir_d(p)*albsnd_hst(c,2)
             fsr_sno_vi(p) = fsds_vis_i(p)*albsni_hst(c,1)
             fsr_sno_ni(p) = fsds_nir_i(p)*albsni_hst(c,2)
          else
             fsds_sno_vd(p) = spval
             fsds_sno_nd(p) = spval
             fsds_sno_vi(p) = spval
             fsds_sno_ni(p) = spval

             fsr_sno_vd(p) = spval
             fsr_sno_nd(p) = spval
             fsr_sno_vi(p) = spval
             fsr_sno_ni(p) = spval
          endif
       end do
       do fp = 1,num_urbanp
          p = filter_urbanp(fp)
          t = veg_pp%topounit(p)
          g = veg_pp%gridcell(p)

          local_secp1 = secs + nint((grc_pp%londeg(g)/degpsec)/dtime)*dtime
          local_secp1 = mod(local_secp1,isecspday)

        if(elai(p)==0.0_r8.and.fabd(p,1)>0._r8)then
           ! FIX(SPM, 051314) - is this necessary ?  puts lots of info in
           ! lnd.log
           !write(iulog,*) 'absorption without LAI',elai(p),tlai(p),fabd(p,1),p
        endif
          ! Solar incident

          fsds_vis_d(p) = forc_solad_pp(t,1)
          fsds_nir_d(p) = forc_solad_pp(t,2)
          fsds_vis_i(p) = forc_solai_pp(t,1)
          fsds_nir_i(p) = forc_solai_pp(t,2)

          ! Determine local noon incident solar
          if (local_secp1 == noonsec) then
             fsds_vis_d_ln(p) = forc_solad_pp(t,1)
             fsds_nir_d_ln(p) = forc_solad_pp(t,2)
             fsds_vis_i_ln(p) = forc_solai_pp(t,1)
             parveg_ln(p)     = 0._r8
          else
             fsds_vis_d_ln(p) = spval
             fsds_nir_d_ln(p) = spval
             fsds_vis_i_ln(p) = spval
             parveg_ln(p)     = spval
          endif

          ! Solar reflected
          ! per unit ground area (roof, road) and per unit wall area (sunwall, shadewall)

          fsr_vis_d(p) = albd(p,1) * forc_solad_pp(t,1)
          fsr_nir_d(p) = albd(p,2) * forc_solad_pp(t,2)
          fsr_vis_i(p) = albi(p,1) * forc_solai_pp(t,1)
          fsr_nir_i(p) = albi(p,2) * forc_solai_pp(t,2)

          solarabs_vars%fsr_vis_d_patch(p) = fsr_vis_d(p)
          solarabs_vars%fsr_vis_i_patch(p) = fsr_vis_i(p)

          ! Determine local noon reflected solar
          if (local_secp1 == noonsec) then
             fsr_vis_d_ln(p) = fsr_vis_d(p)
             fsr_nir_d_ln(p) = fsr_nir_d(p)
          else
             fsr_vis_d_ln(p) = spval
             fsr_nir_d_ln(p) = spval
          endif
          fsr(p) = fsr_vis_d(p) + fsr_nir_d(p) + fsr_vis_i(p) + fsr_nir_i(p)
       end do

     end associate

#ifdef _OPENACC
     if (use_paired_bog_multicanopy) then
        call endrun('use_paired_bog_multicanopy radiation is not yet supported with OpenACC')
     end if
#else
     if (use_paired_bog_multicanopy) then
        call ApplyPairedBogLayeredRadiation(bounds, num_nourbanp, filter_nourbanp, &
             canopystate_vars, surfalb_vars, solarabs_vars, surfrad_vars)
     end if
#endif

   end subroutine SurfaceRadiation

!------------------------------------------------------------------------------

   subroutine ApplyPairedBogLayeredRadiation(bounds, num_nourbanp, &
        filter_nourbanp, canopystate_vars, surfalb_vars, solarabs_vars, &
        surfrad_vars)

     ! Apply a conservative one-way shortwave cascade to the paired bog:
     ! atmosphere -> shared tree layer -> topounit understory -> moss/ground.
     !
     ! Tree optical depth is averaged once over the hummock/hollow pair and
     ! applied with the configured canopy gap fraction. Shrubs and other low
     ! vascular hosts supply a leaf-area-conserving optical depth spread over
     ! each topounit. The current two-stream patch coefficients provide the
     ! source optical properties; their ground-reflection gain is removed when
     ! constructing conservative layer operators. Upward multiple scattering
     ! between layers is not yet iterated; unresolved reflection is diagnosed
     ! as the conservative residual. Moss shares the lower-surface energy
     ! state, so radiation reaching moss and ground is one lower-boundary flux.

     use elm_varpar, only : numrad, nlevcan, nlevsno

     type(bounds_type)      , intent(in)    :: bounds
     integer                , intent(in)    :: num_nourbanp
     integer                , intent(in)    :: filter_nourbanp(:)
     type(canopystate_type) , intent(in)    :: canopystate_vars
     type(surfalb_type)     , intent(inout) :: surfalb_vars
     type(solarabs_type)    , intent(inout) :: solarabs_vars
     type(surfrad_type)     , intent(inout) :: surfrad_vars

     real(r8), parameter :: eps = 1.e-12_r8
     real(r8), parameter :: radiation_tolerance = 1.e-8_r8

     integer :: c, f, fp, g, ib, iv, p, t
     integer :: topounit_count, topounit_first
     integer :: hollow_position, hummock_position
     logical :: pair_found
     logical :: paired_topounit(bounds%begt:bounds%endt)
     logical :: tree_patch(bounds%begp:bounds%endp)
     logical :: understory_patch(bounds%begp:bounds%endp)

     real(r8) :: pair_area(bounds%begg:bounds%endg)
     real(r8) :: tree_area(bounds%begg:bounds%endg)
     real(r8) :: tree_cover(bounds%begg:bounds%endg)
     real(r8) :: tree_fabd(bounds%begg:bounds%endg,numrad)
     real(r8) :: tree_fabi(bounds%begg:bounds%endg,numrad)
     real(r8) :: tree_ftdd(bounds%begg:bounds%endg,numrad)
     real(r8) :: tree_ftid(bounds%begg:bounds%endg,numrad)
     real(r8) :: tree_ftii(bounds%begg:bounds%endg,numrad)
     real(r8) :: tree_tau_beam(bounds%begg:bounds%endg,numrad)
     real(r8) :: tree_tau_direct(bounds%begg:bounds%endg,numrad)
     real(r8) :: tree_tau_diffuse(bounds%begg:bounds%endg,numrad)

     real(r8) :: understory_area(bounds%begt:bounds%endt)
     real(r8) :: understory_fabd(bounds%begt:bounds%endt,numrad)
     real(r8) :: understory_fabi(bounds%begt:bounds%endt,numrad)
     real(r8) :: understory_ftdd(bounds%begt:bounds%endt,numrad)
     real(r8) :: understory_ftid(bounds%begt:bounds%endt,numrad)
     real(r8) :: understory_ftii(bounds%begt:bounds%endt,numrad)
     real(r8) :: understory_tau_beam(bounds%begt:bounds%endt,numrad)
     real(r8) :: understory_tau_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: understory_tau_diffuse(bounds%begt:bounds%endt,numrad)

     real(r8) :: tree_abs_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: tree_abs_diffuse(bounds%begt:bounds%endt,numrad)
     real(r8) :: understory_abs_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: understory_abs_diffuse(bounds%begt:bounds%endt,numrad)
     real(r8) :: below_tree_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: below_tree_diffuse_from_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: below_tree_diffuse_from_diffuse(bounds%begt:bounds%endt,numrad)
     real(r8) :: lower_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: lower_diffuse_from_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: lower_diffuse_from_diffuse(bounds%begt:bounds%endt,numrad)
     real(r8) :: tree_denom_direct(bounds%begg:bounds%endg,numrad)
     real(r8) :: tree_denom_diffuse(bounds%begg:bounds%endg,numrad)
     real(r8) :: understory_denom_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: understory_denom_diffuse(bounds%begt:bounds%endt,numrad)
     real(r8) :: pair_tree_target_direct(bounds%begg:bounds%endg,numrad)
     real(r8) :: pair_tree_target_diffuse(bounds%begg:bounds%endg,numrad)
     real(r8) :: pair_tree_mapped_direct(bounds%begg:bounds%endg,numrad)
     real(r8) :: pair_tree_mapped_diffuse(bounds%begg:bounds%endg,numrad)
     real(r8) :: top_understory_mapped_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: top_understory_mapped_diffuse(bounds%begt:bounds%endt,numrad)
     real(r8) :: ground_target_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: ground_target_diffuse(bounds%begt:bounds%endt,numrad)
     real(r8) :: top_veg_abs_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: top_veg_abs_diffuse(bounds%begt:bounds%endt,numrad)
     real(r8) :: top_reflect_direct(bounds%begt:bounds%endt,numrad)
     real(r8) :: top_reflect_diffuse(bounds%begt:bounds%endt,numrad)

     real(r8) :: patch_veg_abs_direct(bounds%begp:bounds%endp,numrad)
     real(r8) :: patch_veg_abs_diffuse(bounds%begp:bounds%endp,numrad)
     real(r8) :: patch_ground_abs_direct(bounds%begp:bounds%endp,numrad)
     real(r8) :: patch_ground_abs_diffuse(bounds%begp:bounds%endp,numrad)
     real(r8) :: patch_reflect_direct(bounds%begp:bounds%endp,numrad)
     real(r8) :: patch_reflect_diffuse(bounds%begp:bounds%endp,numrad)
     real(r8) :: old_sabg(bounds%begp:bounds%endp)
     real(r8) :: old_sabg_snow(bounds%begp:bounds%endp)
     real(r8) :: old_sabg_pen(bounds%begp:bounds%endp)

     real(r8) :: incident_direct, incident_diffuse
     real(r8) :: local_score, scale_direct, scale_diffuse
     real(r8) :: top_weight, tree_gap, ratio, coefficient_total
     real(r8) :: tree_abs_total, understory_abs_total
     real(r8) :: incident_total
     real(r8) :: desired_ground_direct, desired_ground_diffuse
     real(r8) :: absorption_share, weighted_loss
     real(r8) :: transmission_beam, transmission_total
     real(r8) :: apar_direct_denom, apar_diffuse_denom
     real(r8) :: apar_target_direct, apar_target_diffuse
     real(r8) :: native_veg_direct, native_veg_diffuse
     real(r8) :: mapped_apar

     paired_topounit = .false.
     tree_patch = .false.
     understory_patch = .false.
     pair_area = 0._r8
     tree_area = 0._r8
     tree_cover = 0._r8
     tree_fabd = 0._r8
     tree_fabi = 0._r8
     tree_ftdd = 0._r8
     tree_ftid = 0._r8
     tree_ftii = 0._r8
     tree_tau_beam = 0._r8
     tree_tau_direct = 0._r8
     tree_tau_diffuse = 0._r8
     understory_area = 0._r8
     understory_fabd = 0._r8
     understory_fabi = 0._r8
     understory_ftdd = 0._r8
     understory_ftid = 0._r8
     understory_ftii = 0._r8
     understory_tau_beam = 0._r8
     understory_tau_direct = 0._r8
     understory_tau_diffuse = 0._r8
     tree_abs_direct = 0._r8
     tree_abs_diffuse = 0._r8
     understory_abs_direct = 0._r8
     understory_abs_diffuse = 0._r8
     below_tree_direct = 0._r8
     below_tree_diffuse_from_direct = 0._r8
     below_tree_diffuse_from_diffuse = 0._r8
     lower_direct = 0._r8
     lower_diffuse_from_direct = 0._r8
     lower_diffuse_from_diffuse = 0._r8
     tree_denom_direct = 0._r8
     tree_denom_diffuse = 0._r8
     understory_denom_direct = 0._r8
     understory_denom_diffuse = 0._r8
     pair_tree_target_direct = 0._r8
     pair_tree_target_diffuse = 0._r8
     pair_tree_mapped_direct = 0._r8
     pair_tree_mapped_diffuse = 0._r8
     top_understory_mapped_direct = 0._r8
     top_understory_mapped_diffuse = 0._r8
     ground_target_direct = 0._r8
     ground_target_diffuse = 0._r8
     top_veg_abs_direct = 0._r8
     top_veg_abs_diffuse = 0._r8
     top_reflect_direct = 0._r8
     top_reflect_diffuse = 0._r8
     patch_veg_abs_direct = 0._r8
     patch_veg_abs_diffuse = 0._r8
     patch_ground_abs_direct = 0._r8
     patch_ground_abs_diffuse = 0._r8
     patch_reflect_direct = 0._r8
     patch_reflect_diffuse = 0._r8

     old_sabg = solarabs_vars%sabg_patch
     old_sabg_snow = solarabs_vars%sabg_snow_patch
     old_sabg_pen = solarabs_vars%sabg_pen_patch
     solarabs_vars%mc_tree_abs_sw_patch = 0._r8
     solarabs_vars%mc_understory_abs_sw_patch = 0._r8
     solarabs_vars%mc_lower_abs_sw_patch = 0._r8
     solarabs_vars%mc_lower_par_direct_patch = 0._r8
     solarabs_vars%mc_lower_par_diffuse_patch = 0._r8
     solarabs_vars%mc_apar_closure_patch = 0._r8
     solarabs_vars%mc_sw_closure_patch = 0._r8

     ! Identify exactly one lower and one upper active bog unit per gridcell.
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
             pair_found, hollow_position, hummock_position)
        if (.not. pair_found) cycle
        paired_topounit(topounit_first+hollow_position-1) = .true.
        paired_topounit(topounit_first+hummock_position-1) = .true.
        pair_area(g) = top_pp%wtgcell(topounit_first+hollow_position-1) + &
             top_pp%wtgcell(topounit_first+hummock_position-1)
     end do

     ! Build tree properties over the paired bog and low-vascular properties
     ! over each receiving topounit. Nonvascular PFTs are lower-surface state,
     ! not a second physical patch in the radiation solve.
     do fp = 1, num_nourbanp
        p = filter_nourbanp(fp)
        t = veg_pp%topounit(p)
        if (.not. paired_topounit(t) .or. veg_pp%wtgcell(p) <= 0._r8) cycle
        g = veg_pp%gridcell(p)
        tree_patch(p) = veg_vp%woody(veg_pp%itype(p)) == 1._r8 .and. &
             index(trim(pftname(veg_pp%itype(p))), '_tree') > 0
        understory_patch(p) = .not. tree_patch(p) .and. &
             veg_pp%itype(p) > 0 .and. &
             nint(veg_vp%nonvascular(veg_pp%itype(p))) == 0 .and. &
             (canopystate_vars%elai_patch(p) + &
             canopystate_vars%esai_patch(p) > eps)

        if (tree_patch(p)) then
           tree_area(g) = tree_area(g) + veg_pp%wtgcell(p)
           do ib = 1, numrad
              tree_fabd(g,ib) = tree_fabd(g,ib) + &
                   veg_pp%wtgcell(p) * surfalb_vars%fabd_patch(p,ib)
              tree_fabi(g,ib) = tree_fabi(g,ib) + &
                   veg_pp%wtgcell(p) * surfalb_vars%fabi_patch(p,ib)
              tree_ftdd(g,ib) = tree_ftdd(g,ib) + &
                   veg_pp%wtgcell(p) * surfalb_vars%ftdd_patch(p,ib)
              tree_ftid(g,ib) = tree_ftid(g,ib) + &
                   veg_pp%wtgcell(p) * surfalb_vars%ftid_patch(p,ib)
              tree_ftii(g,ib) = tree_ftii(g,ib) + &
                   veg_pp%wtgcell(p) * surfalb_vars%ftii_patch(p,ib)
              tree_tau_beam(g,ib) = tree_tau_beam(g,ib) - &
                   veg_pp%wtgcell(p) * log(max(eps, min(1._r8, &
                   surfalb_vars%ftdd_patch(p,ib))))
              tree_tau_direct(g,ib) = tree_tau_direct(g,ib) - &
                   veg_pp%wtgcell(p) * log(max(eps, min(1._r8, &
                   surfalb_vars%ftdd_patch(p,ib) + &
                   surfalb_vars%ftid_patch(p,ib))))
              tree_tau_diffuse(g,ib) = tree_tau_diffuse(g,ib) - &
                   veg_pp%wtgcell(p) * log(max(eps, min(1._r8, &
                   surfalb_vars%ftii_patch(p,ib))))
           end do
        else if (understory_patch(p) .and. top_pp%wtgcell(t) > eps) then
           top_weight = veg_pp%wtgcell(p) / top_pp%wtgcell(t)
           understory_area(t) = understory_area(t) + top_weight
           do ib = 1, numrad
              understory_fabd(t,ib) = understory_fabd(t,ib) + &
                   top_weight * surfalb_vars%fabd_patch(p,ib)
              understory_fabi(t,ib) = understory_fabi(t,ib) + &
                   top_weight * surfalb_vars%fabi_patch(p,ib)
              understory_ftdd(t,ib) = understory_ftdd(t,ib) + &
                   top_weight * surfalb_vars%ftdd_patch(p,ib)
              understory_ftid(t,ib) = understory_ftid(t,ib) + &
                   top_weight * surfalb_vars%ftid_patch(p,ib)
              understory_ftii(t,ib) = understory_ftii(t,ib) + &
                   top_weight * surfalb_vars%ftii_patch(p,ib)
              understory_tau_beam(t,ib) = understory_tau_beam(t,ib) - &
                   top_weight * log(max(eps, min(1._r8, &
                   surfalb_vars%ftdd_patch(p,ib))))
              understory_tau_direct(t,ib) = &
                   understory_tau_direct(t,ib) - top_weight * &
                   log(max(eps, min(1._r8, &
                   surfalb_vars%ftdd_patch(p,ib) + &
                   surfalb_vars%ftid_patch(p,ib))))
              understory_tau_diffuse(t,ib) = &
                   understory_tau_diffuse(t,ib) - top_weight * &
                   log(max(eps, min(1._r8, &
                   surfalb_vars%ftii_patch(p,ib))))
           end do
        end if
     end do

     ! Convert patch optical properties to conservative layer operators while
     ! conserving leaf-area optical depth. Tree PFTs partition the prescribed
     ! tree-covered fraction. The local vascular understory is spread across
     ! the full topounit, so its patch LAI is diluted rather than duplicated.
     do g = bounds%begg, bounds%endg
        if (pair_area(g) <= eps .or. tree_area(g) <= eps) cycle
        tree_cover(g) = max(0._r8, min(1._r8, &
             1._r8 - bog_tree_gap_fraction))
        tree_gap = 1._r8 - tree_cover(g)
        do ib = 1, numrad
           weighted_loss = max(0._r8, tree_area(g) - &
                tree_ftdd(g,ib) - tree_ftid(g,ib))
           absorption_share = min(1._r8, max(0._r8, &
                tree_fabd(g,ib) / max(weighted_loss, eps)))
           transmission_beam = exp(-tree_tau_beam(g,ib) / &
                max(pair_area(g)*tree_cover(g), eps))
           transmission_total = exp(-tree_tau_direct(g,ib) / &
                max(pair_area(g)*tree_cover(g), eps))
           tree_ftdd(g,ib) = tree_gap + tree_cover(g) * &
                transmission_beam
           tree_ftid(g,ib) = tree_cover(g) * &
                max(0._r8, transmission_total-transmission_beam)
           tree_fabd(g,ib) = absorption_share * tree_cover(g) * &
                (1._r8-transmission_total)

           weighted_loss = max(0._r8, tree_area(g)-tree_ftii(g,ib))
           absorption_share = min(1._r8, max(0._r8, &
                tree_fabi(g,ib) / max(weighted_loss, eps)))
           transmission_total = exp(-tree_tau_diffuse(g,ib) / &
                max(pair_area(g)*tree_cover(g), eps))
           tree_ftii(g,ib) = tree_gap + tree_cover(g) * &
                transmission_total
           tree_fabi(g,ib) = absorption_share * tree_cover(g) * &
                (1._r8-transmission_total)

           ! The legacy two-stream coefficients include radiation returned
           ! from the underlying ground. They therefore cannot be stacked as
           ! independent canopy layers without first removing any effective
           ! gain. Retain their absorption/transmission proportions but
           ! normalize each incident stream to a conservative layer operator;
           ! the remaining fraction is reflected by the combined column.
           tree_fabd(g,ib) = max(0._r8, tree_fabd(g,ib))
           tree_ftdd(g,ib) = max(0._r8, tree_ftdd(g,ib))
           tree_ftid(g,ib) = max(0._r8, tree_ftid(g,ib))
           coefficient_total = tree_fabd(g,ib) + tree_ftdd(g,ib) + &
                tree_ftid(g,ib)
           if (coefficient_total > 1._r8) then
              tree_fabd(g,ib) = tree_fabd(g,ib) / coefficient_total
              tree_ftdd(g,ib) = tree_ftdd(g,ib) / coefficient_total
              tree_ftid(g,ib) = tree_ftid(g,ib) / coefficient_total
           end if
           tree_fabi(g,ib) = max(0._r8, tree_fabi(g,ib))
           tree_ftii(g,ib) = max(0._r8, tree_ftii(g,ib))
           coefficient_total = tree_fabi(g,ib) + tree_ftii(g,ib)
           if (coefficient_total > 1._r8) then
              tree_fabi(g,ib) = tree_fabi(g,ib) / coefficient_total
              tree_ftii(g,ib) = tree_ftii(g,ib) / coefficient_total
           end if
        end do
     end do
     do t = bounds%begt, bounds%endt
        if (.not. paired_topounit(t)) cycle
        understory_area(t) = max(0._r8, min(1._r8, understory_area(t)))
        do ib = 1, numrad
           if (understory_area(t) <= eps) then
              understory_fabd(t,ib) = 0._r8
              understory_fabi(t,ib) = 0._r8
              understory_ftdd(t,ib) = 1._r8
              understory_ftid(t,ib) = 0._r8
              understory_ftii(t,ib) = 1._r8
              cycle
           end if
           weighted_loss = max(0._r8, understory_area(t) - &
                understory_ftdd(t,ib) - understory_ftid(t,ib))
           absorption_share = min(1._r8, max(0._r8, &
                understory_fabd(t,ib) / max(weighted_loss, eps)))
           transmission_beam = exp(-understory_tau_beam(t,ib))
           transmission_total = exp(-understory_tau_direct(t,ib))
           understory_ftdd(t,ib) = transmission_beam
           understory_ftid(t,ib) = max(0._r8, &
                transmission_total-transmission_beam)
           understory_fabd(t,ib) = absorption_share * &
                (1._r8-transmission_total)

           weighted_loss = max(0._r8, understory_area(t) - &
                understory_ftii(t,ib))
           absorption_share = min(1._r8, max(0._r8, &
                understory_fabi(t,ib) / max(weighted_loss, eps)))
           transmission_total = exp(-understory_tau_diffuse(t,ib))
           understory_ftii(t,ib) = transmission_total
           understory_fabi(t,ib) = absorption_share * &
                (1._r8-transmission_total)
           understory_fabd(t,ib) = max(0._r8, understory_fabd(t,ib))
           understory_ftdd(t,ib) = max(0._r8, understory_ftdd(t,ib))
           understory_ftid(t,ib) = max(0._r8, understory_ftid(t,ib))
           coefficient_total = understory_fabd(t,ib) + &
                understory_ftdd(t,ib) + understory_ftid(t,ib)
           if (coefficient_total > 1._r8) then
              understory_fabd(t,ib) = understory_fabd(t,ib) / &
                   coefficient_total
              understory_ftdd(t,ib) = understory_ftdd(t,ib) / &
                   coefficient_total
              understory_ftid(t,ib) = understory_ftid(t,ib) / &
                   coefficient_total
           end if
           understory_fabi(t,ib) = max(0._r8, understory_fabi(t,ib))
           understory_ftii(t,ib) = max(0._r8, understory_ftii(t,ib))
           coefficient_total = understory_fabi(t,ib) + &
                understory_ftii(t,ib)
           if (coefficient_total > 1._r8) then
              understory_fabi(t,ib) = understory_fabi(t,ib) / &
                   coefficient_total
              understory_ftii(t,ib) = understory_ftii(t,ib) / &
                   coefficient_total
           end if
        end do
     end do

     ! Downward transfer, retaining direct and diffuse source attribution.
     do t = bounds%begt, bounds%endt
        if (.not. paired_topounit(t)) cycle
        g = top_pp%gridcell(t)
        do ib = 1, numrad
           incident_direct = max(0._r8, top_af%solad(t,ib))
           incident_diffuse = max(0._r8, top_af%solai(t,ib))

           tree_abs_direct(t,ib) = tree_fabd(g,ib) * incident_direct
           tree_abs_diffuse(t,ib) = tree_fabi(g,ib) * incident_diffuse
           below_tree_direct(t,ib) = tree_ftdd(g,ib) * incident_direct
           below_tree_diffuse_from_direct(t,ib) = &
                tree_ftid(g,ib) * incident_direct
           below_tree_diffuse_from_diffuse(t,ib) = &
                tree_ftii(g,ib) * incident_diffuse

           understory_abs_direct(t,ib) = &
                understory_fabd(t,ib) * below_tree_direct(t,ib) + &
                understory_fabi(t,ib) * &
                below_tree_diffuse_from_direct(t,ib)
           understory_abs_diffuse(t,ib) = &
                understory_fabi(t,ib) * &
                below_tree_diffuse_from_diffuse(t,ib)
           lower_direct(t,ib) = understory_ftdd(t,ib) * &
                below_tree_direct(t,ib)
           lower_diffuse_from_direct(t,ib) = &
                understory_ftid(t,ib) * below_tree_direct(t,ib) + &
                understory_ftii(t,ib) * &
                below_tree_diffuse_from_direct(t,ib)
           lower_diffuse_from_diffuse(t,ib) = &
                understory_ftii(t,ib) * &
                below_tree_diffuse_from_diffuse(t,ib)
           pair_tree_target_direct(g,ib) = pair_tree_target_direct(g,ib) + &
                top_pp%wtgcell(t) / max(pair_area(g),eps) * &
                tree_abs_direct(t,ib)
           pair_tree_target_diffuse(g,ib) = pair_tree_target_diffuse(g,ib) + &
                top_pp%wtgcell(t) / max(pair_area(g),eps) * &
                tree_abs_diffuse(t,ib)
        end do
     end do

     ! Tree absorption is represented on the tree PFT patches. The tree canopy
     ! is one physical layer spanning the hummock/hollow pair, so normalize it
     ! once over every active tree donor in the pair. Shrub and other vascular
     ! understory absorption remains normalized within its receiving topounit.
     do fp = 1, num_nourbanp
        p = filter_nourbanp(fp)
        t = veg_pp%topounit(p)
        if (.not. paired_topounit(t)) cycle
        g = veg_pp%gridcell(p)
        top_weight = veg_pp%wtgcell(p) / max(top_pp%wtgcell(t), eps)
        do ib = 1, numrad
           if (tree_patch(p)) then
              tree_denom_direct(g,ib) = tree_denom_direct(g,ib) + &
                   veg_pp%wtgcell(p) / max(pair_area(g),eps) * &
                   max(0._r8, top_af%solad(t,ib)) * &
                   surfalb_vars%fabd_patch(p,ib)
              tree_denom_diffuse(g,ib) = tree_denom_diffuse(g,ib) + &
                   veg_pp%wtgcell(p) / max(pair_area(g),eps) * &
                   max(0._r8, top_af%solai(t,ib)) * &
                   surfalb_vars%fabi_patch(p,ib)
           else if (understory_patch(p)) then
              local_score = surfalb_vars%fabd_patch(p,ib) * &
                   below_tree_direct(t,ib) + &
                   surfalb_vars%fabi_patch(p,ib) * &
                   below_tree_diffuse_from_direct(t,ib)
              understory_denom_direct(t,ib) = &
                   understory_denom_direct(t,ib) + top_weight * local_score
              local_score = surfalb_vars%fabi_patch(p,ib) * &
                   below_tree_diffuse_from_diffuse(t,ib)
              understory_denom_diffuse(t,ib) = &
                   understory_denom_diffuse(t,ib) + top_weight * local_score
           end if
        end do
     end do

     do fp = 1, num_nourbanp
        p = filter_nourbanp(fp)
        t = veg_pp%topounit(p)
        if (.not. paired_topounit(t)) cycle
        g = veg_pp%gridcell(p)
        do ib = 1, numrad
           if (tree_patch(p)) then
              local_score = max(0._r8, top_af%solad(t,ib)) * &
                   surfalb_vars%fabd_patch(p,ib)
              if (tree_denom_direct(g,ib) > eps) then
                 patch_veg_abs_direct(p,ib) = pair_tree_target_direct(g,ib) * &
                      local_score / tree_denom_direct(g,ib)
              end if
              local_score = max(0._r8, top_af%solai(t,ib)) * &
                   surfalb_vars%fabi_patch(p,ib)
              if (tree_denom_diffuse(g,ib) > eps) then
                 patch_veg_abs_diffuse(p,ib) = pair_tree_target_diffuse(g,ib) * &
                      local_score / tree_denom_diffuse(g,ib)
              end if
           else if (understory_patch(p)) then
              local_score = surfalb_vars%fabd_patch(p,ib) * &
                   below_tree_direct(t,ib) + &
                   surfalb_vars%fabi_patch(p,ib) * &
                   below_tree_diffuse_from_direct(t,ib)
              if (understory_denom_direct(t,ib) > eps) then
                 patch_veg_abs_direct(p,ib) = &
                      understory_abs_direct(t,ib) * local_score / &
                      understory_denom_direct(t,ib)
              end if
              local_score = surfalb_vars%fabi_patch(p,ib) * &
                   below_tree_diffuse_from_diffuse(t,ib)
              if (understory_denom_diffuse(t,ib) > eps) then
                 patch_veg_abs_diffuse(p,ib) = &
                      understory_abs_diffuse(t,ib) * local_score / &
                      understory_denom_diffuse(t,ib)
              end if
           end if
        end do
     end do

     ! The overlapping tree/understory representation is mapped back onto
     ! ELM's disjoint host patches for their individual energy solves. The
     ! mapped patch fluxes are densities per unit host-patch area, so an
     ! individual patch can absorb more than the radiation incident per unit
     ! topounit area. That is the expected consequence of representing a
     ! vertically overlapping canopy with disjoint biological patches. The
     ! conserved quantities are therefore the pair-area tree budget and the
     ! topounit-area understory budgets, not separate budgets on host patches.
     do fp = 1, num_nourbanp
        p = filter_nourbanp(fp)
        t = veg_pp%topounit(p)
        if (.not. paired_topounit(t) .or. top_pp%wtgcell(t) <= eps) cycle
        c = veg_pp%column(p)
        g = veg_pp%gridcell(p)
        top_weight = veg_pp%wtgcell(p) / top_pp%wtgcell(t)
        do ib = 1, numrad
           incident_direct = max(0._r8, top_af%solad(t,ib))
           incident_diffuse = max(0._r8, top_af%solai(t,ib))
           desired_ground_direct = lower_direct(t,ib) * &
                (1._r8-surfalb_vars%albgrd_col(c,ib)) + &
                lower_diffuse_from_direct(t,ib) * &
                (1._r8-surfalb_vars%albgri_col(c,ib))
           desired_ground_diffuse = lower_diffuse_from_diffuse(t,ib) * &
                (1._r8-surfalb_vars%albgri_col(c,ib))
           patch_ground_abs_direct(p,ib) = desired_ground_direct
           patch_ground_abs_diffuse(p,ib) = desired_ground_diffuse
           ground_target_direct(t,ib) = ground_target_direct(t,ib) + &
                top_weight * desired_ground_direct
           ground_target_diffuse(t,ib) = ground_target_diffuse(t,ib) + &
                top_weight * desired_ground_diffuse
           top_veg_abs_direct(t,ib) = top_veg_abs_direct(t,ib) + &
                top_weight * patch_veg_abs_direct(p,ib)
           top_veg_abs_diffuse(t,ib) = top_veg_abs_diffuse(t,ib) + &
                top_weight * patch_veg_abs_diffuse(p,ib)
           if (tree_patch(p)) then
              pair_tree_mapped_direct(g,ib) = pair_tree_mapped_direct(g,ib) + &
                   veg_pp%wtgcell(p) / max(pair_area(g),eps) * &
                   patch_veg_abs_direct(p,ib)
              pair_tree_mapped_diffuse(g,ib) = pair_tree_mapped_diffuse(g,ib) + &
                   veg_pp%wtgcell(p) / max(pair_area(g),eps) * &
                   patch_veg_abs_diffuse(p,ib)
           else if (understory_patch(p)) then
              top_understory_mapped_direct(t,ib) = &
                   top_understory_mapped_direct(t,ib) + &
                   top_weight * patch_veg_abs_direct(p,ib)
              top_understory_mapped_diffuse(t,ib) = &
                   top_understory_mapped_diffuse(t,ib) + &
                   top_weight * patch_veg_abs_diffuse(p,ib)
           end if
        end do
     end do

     ! The local understory must close within each topounit. Tree absorption
     ! closes over the complete physical pair and may be carried by a donor in
     ! the other topounit when a local tree PFT has no leaf or stem area.
     do t = bounds%begt, bounds%endt
        if (.not. paired_topounit(t)) cycle
        do ib = 1, numrad
           if (abs(top_understory_mapped_direct(t,ib) - &
                understory_abs_direct(t,ib)) > &
                radiation_tolerance .or. &
                abs(top_understory_mapped_diffuse(t,ib) - &
                understory_abs_diffuse(t,ib)) > &
                radiation_tolerance) then
              g = top_pp%gridcell(t)
              write(iulog,*) 'paired-bog local understory absorption closure failure'
              write(iulog,*) ' gridcell, topounit, radiation band = ', g, t, ib
              write(iulog,*) ' incident direct, diffuse = ', &
                   max(0._r8, top_af%solad(t,ib)), &
                   max(0._r8, top_af%solai(t,ib))
              write(iulog,*) ' understory targets direct, diffuse = ', &
                   understory_abs_direct(t,ib), understory_abs_diffuse(t,ib)
              write(iulog,*) ' understory mapped direct, diffuse = ', &
                   top_understory_mapped_direct(t,ib), &
                   top_understory_mapped_diffuse(t,ib)
              write(iulog,*) ' residual direct, diffuse = ', &
                   top_understory_mapped_direct(t,ib) - &
                   understory_abs_direct(t,ib), &
                   top_understory_mapped_diffuse(t,ib) - &
                   understory_abs_diffuse(t,ib)
              write(iulog,*) ' understory denominators direct, diffuse = ', &
                   understory_denom_direct(t,ib), &
                   understory_denom_diffuse(t,ib)
              write(iulog,*) ' paired patches: patch, topounit, pft, ', &
                   'tree, understory, wt_top, ELAI, ESAI, fabd, fabi'
              do fp = 1, num_nourbanp
                 p = filter_nourbanp(fp)
                 if (veg_pp%gridcell(p) /= g) cycle
                 if (.not. paired_topounit(veg_pp%topounit(p))) cycle
                 write(iulog,*) p, veg_pp%topounit(p), &
                      veg_pp%itype(p), trim(pftname(veg_pp%itype(p))), &
                      tree_patch(p), understory_patch(p), &
                      veg_pp%wtgcell(p) / &
                      max(top_pp%wtgcell(veg_pp%topounit(p)), eps), &
                      canopystate_vars%elai_patch(p), &
                      canopystate_vars%esai_patch(p), &
                      surfalb_vars%fabd_patch(p,ib), &
                      surfalb_vars%fabi_patch(p,ib)
              end do
              call endrun('paired-bog understory mapping does not conserve local absorption')
           end if
           incident_direct = max(0._r8, top_af%solad(t,ib))
           incident_diffuse = max(0._r8, top_af%solai(t,ib))
           top_reflect_direct(t,ib) = incident_direct - &
                tree_abs_direct(t,ib) - understory_abs_direct(t,ib) - &
                ground_target_direct(t,ib)
           top_reflect_diffuse(t,ib) = incident_diffuse - &
                tree_abs_diffuse(t,ib) - understory_abs_diffuse(t,ib) - &
                ground_target_diffuse(t,ib)
           if (top_reflect_direct(t,ib) < -radiation_tolerance .or. &
                top_reflect_diffuse(t,ib) < -radiation_tolerance) then
              write(iulog,*) 'paired-bog negative topounit reflection: t,band=', &
                   t, ib
              write(iulog,*) ' direct incident,veg,ground,reflect=', &
                   incident_direct, tree_abs_direct(t,ib) + &
                   understory_abs_direct(t,ib), &
                   ground_target_direct(t,ib), top_reflect_direct(t,ib)
              write(iulog,*) ' diffuse incident,veg,ground,reflect=', &
                   incident_diffuse, tree_abs_diffuse(t,ib) + &
                   understory_abs_diffuse(t,ib), &
                   ground_target_diffuse(t,ib), top_reflect_diffuse(t,ib)
              call endrun('paired-bog layered radiation produced negative topounit reflection')
           end if
           top_reflect_direct(t,ib) = max(0._r8, &
                top_reflect_direct(t,ib))
           top_reflect_diffuse(t,ib) = max(0._r8, &
                top_reflect_diffuse(t,ib))
        end do
     end do

     do g = bounds%begg, bounds%endg
        if (pair_area(g) <= eps) cycle
        do ib = 1, numrad
           if (abs(pair_tree_mapped_direct(g,ib) - &
                pair_tree_target_direct(g,ib)) > radiation_tolerance .or. &
                abs(pair_tree_mapped_diffuse(g,ib) - &
                pair_tree_target_diffuse(g,ib)) > radiation_tolerance) then
              write(iulog,*) 'paired-bog tree absorption closure failure'
              write(iulog,*) ' gridcell, radiation band = ', g, ib
              write(iulog,*) ' pair tree targets direct, diffuse = ', &
                   pair_tree_target_direct(g,ib), pair_tree_target_diffuse(g,ib)
              write(iulog,*) ' pair tree mapped direct, diffuse = ', &
                   pair_tree_mapped_direct(g,ib), pair_tree_mapped_diffuse(g,ib)
              write(iulog,*) ' pair tree denominators direct, diffuse = ', &
                   tree_denom_direct(g,ib), tree_denom_diffuse(g,ib)
              call endrun('paired-bog tree mapping does not conserve pair absorption')
           end if
        end do
     end do

     ! Replace patch radiation consistently for host photosynthesis, leaf
     ! energy, lower-surface energy, reflection, and exported albedo.
     do fp = 1, num_nourbanp
        p = filter_nourbanp(fp)
        t = veg_pp%topounit(p)
        if (.not. paired_topounit(t)) cycle
        c = veg_pp%column(p)

        solarabs_vars%sabv_patch(p) = 0._r8
        solarabs_vars%sabg_patch(p) = 0._r8
        solarabs_vars%sabg_soil_patch(p) = 0._r8
        solarabs_vars%sabg_snow_patch(p) = 0._r8
        solarabs_vars%fsa_patch(p) = 0._r8

        do ib = 1, numrad
           incident_direct = max(0._r8, top_af%solad(t,ib))
           incident_diffuse = max(0._r8, top_af%solai(t,ib))

           ! Reflection is a common topounit boundary flux. Assigning the
           ! same value to every disjoint host patch preserves its weighted
           ! mean while vegetation absorption remains attached to the PFT
           ! that owns the biological energy and photosynthesis response.
           patch_reflect_direct(p,ib) = top_reflect_direct(t,ib)
           patch_reflect_diffuse(p,ib) = top_reflect_diffuse(t,ib)

           if (incident_direct > eps) then
              surfalb_vars%albd_patch(p,ib) = &
                   patch_reflect_direct(p,ib) / incident_direct
           else
              surfalb_vars%albd_patch(p,ib) = 1._r8
           end if
           if (incident_diffuse > eps) then
              surfalb_vars%albi_patch(p,ib) = &
                   patch_reflect_diffuse(p,ib) / incident_diffuse
           else
              surfalb_vars%albi_patch(p,ib) = 1._r8
           end if

           solarabs_vars%sabv_patch(p) = solarabs_vars%sabv_patch(p) + &
                patch_veg_abs_direct(p,ib) + patch_veg_abs_diffuse(p,ib)
           solarabs_vars%sabg_patch(p) = solarabs_vars%sabg_patch(p) + &
                patch_ground_abs_direct(p,ib) + patch_ground_abs_diffuse(p,ib)
           solarabs_vars%sabg_soil_patch(p) = &
                solarabs_vars%sabg_soil_patch(p) + lower_direct(t,ib) * &
                (1._r8-surfalb_vars%albsod_col(c,ib)) + &
                (lower_diffuse_from_direct(t,ib) + &
                lower_diffuse_from_diffuse(t,ib)) * &
                (1._r8-surfalb_vars%albsoi_col(c,ib))
           solarabs_vars%sabg_snow_patch(p) = &
                solarabs_vars%sabg_snow_patch(p) + lower_direct(t,ib) * &
                (1._r8-surfalb_vars%albsnd_hst_col(c,ib)) + &
                (lower_diffuse_from_direct(t,ib) + &
                lower_diffuse_from_diffuse(t,ib)) * &
                (1._r8-surfalb_vars%albsni_hst_col(c,ib))
        end do

        if (col_pp%snl(c) == 0) then
           solarabs_vars%sabg_soil_patch(p) = solarabs_vars%sabg_patch(p)
           solarabs_vars%sabg_snow_patch(p) = solarabs_vars%sabg_patch(p)
        end if
        solarabs_vars%fsa_patch(p) = solarabs_vars%sabv_patch(p) + &
             solarabs_vars%sabg_patch(p)
        solarabs_vars%fsa_r_patch(p) = solarabs_vars%fsa_patch(p)
        solarabs_vars%fsr_patch(p) = sum(patch_reflect_direct(p,:)) + &
             sum(patch_reflect_diffuse(p,:))

        solarabs_vars%fsr_vis_d_patch(p) = patch_reflect_direct(p,1)
        solarabs_vars%fsr_vis_i_patch(p) = patch_reflect_diffuse(p,1)
        solarabs_vars%fsr_nir_d_patch(p) = patch_reflect_direct(p,2)
        solarabs_vars%fsr_nir_i_patch(p) = patch_reflect_diffuse(p,2)
        surfrad_vars%fsr_vis_d_patch(p) = patch_reflect_direct(p,1)
        surfrad_vars%fsr_vis_i_patch(p) = patch_reflect_diffuse(p,1)

        ! Preserve the existing snow-layer absorption shape while replacing
        ! its total with the multilayer lower-boundary shortwave.
        if (old_sabg_snow(p) > eps) then
           ratio = solarabs_vars%sabg_snow_patch(p) / old_sabg_snow(p)
           solarabs_vars%sabg_lyr_patch(p,:) = &
                solarabs_vars%sabg_lyr_patch(p,:) * ratio
        else
           solarabs_vars%sabg_lyr_patch(p,:) = 0._r8
           solarabs_vars%sabg_lyr_patch(p,col_pp%snl(c)+1) = &
                solarabs_vars%sabg_snow_patch(p)
        end if
        if (old_sabg(p) > eps) then
           solarabs_vars%sabg_pen_patch(p) = old_sabg_pen(p) * &
                solarabs_vars%sabg_patch(p) / old_sabg(p)
        else
           solarabs_vars%sabg_pen_patch(p) = 0._r8
        end if

        ! Rebuild visible leaf APAR before Photosynthesis consumes it. Total
        ! vegetation absorption includes stems, whereas APAR is a leaf flux.
        ! Scale the native leaf profile by the patch's redistributed total
        ! vegetation absorption; this preserves the native leaf/stem split.
        apar_target_direct = 0._r8
        apar_target_diffuse = 0._r8
        if (tree_patch(p)) then
           apar_direct_denom = 0._r8
           apar_diffuse_denom = 0._r8
           do iv = 1, surfalb_vars%nrad_patch(p)
              apar_direct_denom = apar_direct_denom + &
                   max(0._r8, top_af%solad(t,1)) * &
                   (surfalb_vars%fabd_sun_z_patch(p,iv) * &
                   canopystate_vars%laisun_z_patch(p,iv) + &
                   surfalb_vars%fabd_sha_z_patch(p,iv) * &
                   canopystate_vars%laisha_z_patch(p,iv))
              apar_diffuse_denom = apar_diffuse_denom + &
                   max(0._r8, top_af%solai(t,1)) * &
                   (surfalb_vars%fabi_sun_z_patch(p,iv) * &
                   canopystate_vars%laisun_z_patch(p,iv) + &
                   surfalb_vars%fabi_sha_z_patch(p,iv) * &
                   canopystate_vars%laisha_z_patch(p,iv))
           end do
           scale_direct = 0._r8
           scale_diffuse = 0._r8
           native_veg_direct = max(0._r8, top_af%solad(t,1)) * &
                surfalb_vars%fabd_patch(p,1)
           native_veg_diffuse = max(0._r8, top_af%solai(t,1)) * &
                surfalb_vars%fabi_patch(p,1)
           if (native_veg_direct > eps) scale_direct = &
                patch_veg_abs_direct(p,1) / native_veg_direct
           if (native_veg_diffuse > eps) scale_diffuse = &
                patch_veg_abs_diffuse(p,1) / native_veg_diffuse
           apar_target_direct = scale_direct * apar_direct_denom
           apar_target_diffuse = scale_diffuse * apar_diffuse_denom
           do iv = 1, surfalb_vars%nrad_patch(p)
              solarabs_vars%parsun_z_patch(p,iv) = scale_direct * &
                   max(0._r8, top_af%solad(t,1)) * &
                   surfalb_vars%fabd_sun_z_patch(p,iv) + scale_diffuse * &
                   max(0._r8, top_af%solai(t,1)) * &
                   surfalb_vars%fabi_sun_z_patch(p,iv)
              solarabs_vars%parsha_z_patch(p,iv) = scale_direct * &
                   max(0._r8, top_af%solad(t,1)) * &
                   surfalb_vars%fabd_sha_z_patch(p,iv) + scale_diffuse * &
                   max(0._r8, top_af%solai(t,1)) * &
                   surfalb_vars%fabi_sha_z_patch(p,iv)
           end do
        else if (understory_patch(p)) then
           ! The topounit understory operator is constructed from area-weighted
           ! optical depth above. Map its conserved visible absorption back to
           ! the disjoint biological patch while retaining the patch's existing
           ! sunlit/shaded vertical shape.
           apar_direct_denom = 0._r8
           apar_diffuse_denom = 0._r8
           do iv = 1, surfalb_vars%nrad_patch(p)
              apar_direct_denom = apar_direct_denom + &
                   below_tree_direct(t,1) * &
                   (surfalb_vars%fabd_sun_z_patch(p,iv) * &
                   canopystate_vars%laisun_z_patch(p,iv) + &
                   surfalb_vars%fabd_sha_z_patch(p,iv) * &
                   canopystate_vars%laisha_z_patch(p,iv)) + &
                   below_tree_diffuse_from_direct(t,1) * &
                   (surfalb_vars%fabi_sun_z_patch(p,iv) * &
                   canopystate_vars%laisun_z_patch(p,iv) + &
                   surfalb_vars%fabi_sha_z_patch(p,iv) * &
                   canopystate_vars%laisha_z_patch(p,iv))
              apar_diffuse_denom = apar_diffuse_denom + &
                   below_tree_diffuse_from_diffuse(t,1) * &
                   (surfalb_vars%fabi_sun_z_patch(p,iv) * &
                   canopystate_vars%laisun_z_patch(p,iv) + &
                   surfalb_vars%fabi_sha_z_patch(p,iv) * &
                   canopystate_vars%laisha_z_patch(p,iv))
           end do
           scale_direct = 0._r8
           scale_diffuse = 0._r8
           native_veg_direct = below_tree_direct(t,1) * &
                surfalb_vars%fabd_patch(p,1) + &
                below_tree_diffuse_from_direct(t,1) * &
                surfalb_vars%fabi_patch(p,1)
           native_veg_diffuse = below_tree_diffuse_from_diffuse(t,1) * &
                surfalb_vars%fabi_patch(p,1)
           if (native_veg_direct > eps) scale_direct = &
                patch_veg_abs_direct(p,1) / native_veg_direct
           if (native_veg_diffuse > eps) scale_diffuse = &
                patch_veg_abs_diffuse(p,1) / native_veg_diffuse
           apar_target_direct = scale_direct * apar_direct_denom
           apar_target_diffuse = scale_diffuse * apar_diffuse_denom
           do iv = 1, surfalb_vars%nrad_patch(p)
              solarabs_vars%parsun_z_patch(p,iv) = scale_direct * &
                   (below_tree_direct(t,1) * &
                   surfalb_vars%fabd_sun_z_patch(p,iv) + &
                   below_tree_diffuse_from_direct(t,1) * &
                   surfalb_vars%fabi_sun_z_patch(p,iv)) + &
                   scale_diffuse * below_tree_diffuse_from_diffuse(t,1) * &
                   surfalb_vars%fabi_sun_z_patch(p,iv)
              solarabs_vars%parsha_z_patch(p,iv) = scale_direct * &
                   (below_tree_direct(t,1) * &
                   surfalb_vars%fabd_sha_z_patch(p,iv) + &
                   below_tree_diffuse_from_direct(t,1) * &
                   surfalb_vars%fabi_sha_z_patch(p,iv)) + &
                   scale_diffuse * below_tree_diffuse_from_diffuse(t,1) * &
                   surfalb_vars%fabi_sha_z_patch(p,iv)
           end do
        else
           do iv = 1, surfalb_vars%nrad_patch(p)
              solarabs_vars%parsun_z_patch(p,iv) = 0._r8
              solarabs_vars%parsha_z_patch(p,iv) = 0._r8
           end do
        end if

        mapped_apar = sum(solarabs_vars%parsun_z_patch(p,1:surfalb_vars%nrad_patch(p)) * &
             canopystate_vars%laisun_z_patch(p,1:surfalb_vars%nrad_patch(p))) + &
             sum(solarabs_vars%parsha_z_patch(p,1:surfalb_vars%nrad_patch(p)) * &
             canopystate_vars%laisha_z_patch(p,1:surfalb_vars%nrad_patch(p)))
        if (tree_patch(p) .or. understory_patch(p)) then
           solarabs_vars%mc_apar_closure_patch(p) = mapped_apar - &
                apar_target_direct - apar_target_diffuse
           if (abs(solarabs_vars%mc_apar_closure_patch(p)) > radiation_tolerance) then
              call endrun('paired-bog mapped APAR does not conserve visible vegetation absorption')
           end if
        end if

        tree_abs_total = sum(tree_abs_direct(t,:)) + &
             sum(tree_abs_diffuse(t,:))
        understory_abs_total = sum(understory_abs_direct(t,:)) + &
             sum(understory_abs_diffuse(t,:))
        solarabs_vars%mc_tree_abs_sw_patch(p) = tree_abs_total
        solarabs_vars%mc_understory_abs_sw_patch(p) = understory_abs_total
        solarabs_vars%mc_lower_abs_sw_patch(p) = solarabs_vars%sabg_patch(p)
        solarabs_vars%mc_lower_par_direct_patch(p) = lower_direct(t,1)
        solarabs_vars%mc_lower_par_diffuse_patch(p) = &
             lower_diffuse_from_direct(t,1) + &
             lower_diffuse_from_diffuse(t,1)
        incident_total = sum(max(0._r8, top_af%solad(t,:))) + &
             sum(max(0._r8, top_af%solai(t,:)))
        solarabs_vars%mc_sw_closure_patch(p) = &
             sum(tree_abs_direct(t,:) + tree_abs_diffuse(t,:) + &
             understory_abs_direct(t,:) + understory_abs_diffuse(t,:) + &
             ground_target_direct(t,:) + ground_target_diffuse(t,:) + &
             top_reflect_direct(t,:) + top_reflect_diffuse(t,:)) - &
             incident_total
     end do

   end subroutine ApplyPairedBogLayeredRadiation

!------------------------------------------------------------------------------

   subroutine CanopySunShadeFractions(num_nourbanp, filter_nourbanp,  &
                                      atm2lnd_vars, surfalb_vars,     &
                                      canopystate_vars, solarabs_vars)

      ! ------------------------------------------------------------------------------------
      ! This subroutine calculates and returns patch vectors of
      !
      ! 1) absorbed PAR for sunlit leaves in canopy layer
      ! 2) absorbed PAR for shaded leaves in canopy layer
      ! 3) sunlit leaf area
      ! 4) shaded  leaf area
      ! 5) sunlit leaf area for canopy layer
      ! 6) shaded leaf area for canopy layer
      ! 7) sunlit fraction of canopy
      !
      ! This routine has a counterpart when the ed model is turned on.
      ! CLMEDInterf_CanopySunShadeFracs()
      ! If changes are applied to this routine, please take a moment to review that
      ! subroutine as well and consider if any new information related to these types of
      ! variables also needs to be augmented in that routine as well.
      ! ------------------------------------------------------------------------------------

      !$acc routine seq
      implicit none

      ! Arguments (in)

      integer, intent(in)                   :: num_nourbanp       ! size of the nonurban filter
      integer, intent(in)                   :: filter_nourbanp(:)    ! patch filter for non-urban points
      type(atm2lnd_type), intent(in)        :: atm2lnd_vars
      type(surfalb_type), intent(in)        :: surfalb_vars

      ! Arguments (inout)
      type(canopystate_type), intent(inout) :: canopystate_vars
      type(solarabs_type), intent(inout)    :: solarabs_vars

      ! local variables
      integer           :: fp                         ! non-urban filter patch index
      integer           :: p                          ! patch index
      integer           :: t                          ! topounit index
      integer           :: iv                         ! canopy layer index
      integer,parameter :: ipar = 1                   ! The band index for PAR

      associate(   &
            tlai_z      => surfalb_vars%tlai_z_patch,     & ! tlai increment for canopy layer
            fsun_z      => surfalb_vars%fsun_z_patch,     & ! sunlit fraction of canopy layer
            elai        => canopystate_vars%elai_patch,   & ! one-sided leaf area index
            forc_solad  => top_af%solad,                  & ! direct beam radiation (W/m**2)
            forc_solai  => top_af%solai,                  & ! diffuse radiation (W/m**2)
            fabd_sun_z  => surfalb_vars%fabd_sun_z_patch, & ! absorbed sunlit leaf direct PAR
            fabd_sha_z  => surfalb_vars%fabd_sha_z_patch, & ! absorbed shaded leaf direct PAR
            fabi_sun_z  => surfalb_vars%fabi_sun_z_patch, & ! absorbed sunlit leaf diffuse PAR
            fabi_sha_z  => surfalb_vars%fabi_sha_z_patch, & ! absorbed shaded leaf diffuse PAR
            nrad        => surfalb_vars%nrad_patch,       & ! number of canopy layers
            parsun_z    => solarabs_vars%parsun_z_patch,  & ! absorbed PAR for sunlit leaves
            parsha_z    => solarabs_vars%parsha_z_patch,  & ! absorbed PAR for shaded leaves
            laisun      => canopystate_vars%laisun_patch, & ! sunlit leaf area
            laisha      => canopystate_vars%laisha_patch, & ! shaded  leaf area
            laisun_z    => canopystate_vars%laisun_z_patch, & ! sunlit leaf area for canopy layer
            laisha_z    => canopystate_vars%laisha_z_patch, & ! shaded leaf area for canopy layer
            fsun        => canopystate_vars%fsun_patch)       ! sunlit fraction of canopy

        do fp = 1,num_nourbanp

           p = filter_nourbanp(fp)
           t = veg_pp%topounit(p)

           do iv = 1, nrad(p)
              parsun_z(p,iv) = 0._r8
              parsha_z(p,iv) = 0._r8
              laisun_z(p,iv) = 0._r8
              laisha_z(p,iv) = 0._r8
           end do

           ! Loop over patches to calculate laisun_z and laisha_z for each layer.
           ! Derive canopy laisun, laisha, and fsun from layer sums.
           ! If sun/shade big leaf code, nrad=1 and fsun_z(p,1) and tlai_z(p,1) from
           ! SurfaceAlbedo is canopy integrated so that layer value equals canopy value.

           laisun(p) = 0._r8
           laisha(p) = 0._r8
           do iv = 1, nrad(p)
              laisun_z(p,iv) = tlai_z(p,iv) * fsun_z(p,iv)
              laisha_z(p,iv) = tlai_z(p,iv) * (1._r8 - fsun_z(p,iv))
              laisun(p) = laisun(p) + laisun_z(p,iv)
              laisha(p) = laisha(p) + laisha_z(p,iv)
           end do
           if (elai(p) > 0._r8) then
              fsun(p) = laisun(p) / elai(p)
           else
              fsun(p) = 0._r8
           end if

           ! Absorbed PAR profile through canopy
           ! If sun/shade big leaf code, nrad=1 and fluxes from SurfaceAlbedo
           ! are canopy integrated so that layer values equal big leaf values.

           do iv = 1, nrad(p)
              parsun_z(p,iv) = forc_solad(t,ipar)*fabd_sun_z(p,iv) + &
                   forc_solai(t,ipar)*fabi_sun_z(p,iv)
              parsha_z(p,iv) = forc_solad(t,ipar)*fabd_sha_z(p,iv) + &
                   forc_solai(t,ipar)*fabi_sha_z(p,iv)
           end do

        end do ! end of fp = 1,num_nourbanp loop
      end associate

      return

   end subroutine CanopySunShadeFractions

end module SurfaceRadiationMod
