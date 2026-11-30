module MicrobeMethaneMod

  ! State and lifecycle owner for the revised microbial methane backend.
  ! The ELM driver selects this backend instead of CH4Mod when enabled.
  ! DOM, bacteria, and fungi remain authoritative decomposition pools.

  use shr_kind_mod, only : r8 => shr_kind_r8
  use decompMod, only : bounds_type
  use elm_varctl, only : use_microbe_methane, use_legacy_ch4_with_microbe, &
       use_elm_microbe_methane_transport, &
       use_microbe_nonbog_lateral_gas_transport, &
       use_clm_microbe_humhol_saturation, use_clm_microbe_dom_relaxation, &
       use_microbe_observed_dom_calibration, &
       use_microbe_aqueous_transport, use_microbe_lateral_aqueous_transport, &
       use_microbe_dom_preferential_flow, &
       use_microbe_zwt_macrodispersion, use_humhol, use_c14
  use pio, only : file_desc_t

  implicit none
  private
  save

  type, public :: microbe_methane_type
     ! Carbon-bearing state is g C m-3 soil; gas state is mol gas m-3 bulk soil.
     ! Partition values are concentrations, not area-weighted bulk copies.
     real(r8), pointer :: acetate_c_unsat_col(:,:) => null()
     real(r8), pointer :: acetate_c_sat_col(:,:) => null()
     real(r8), pointer :: acetate_methanogen_c_unsat_col(:,:) => null()
     real(r8), pointer :: acetate_methanogen_c_sat_col(:,:) => null()
     real(r8), pointer :: h2_methanogen_c_unsat_col(:,:) => null()
     real(r8), pointer :: h2_methanogen_c_sat_col(:,:) => null()
     real(r8), pointer :: aerobic_methanotroph_c_unsat_col(:,:) => null()
     real(r8), pointer :: aerobic_methanotroph_c_sat_col(:,:) => null()
     real(r8), pointer :: anaerobic_methanotroph_c_unsat_col(:,:) => null()
     real(r8), pointer :: anaerobic_methanotroph_c_sat_col(:,:) => null()
     real(r8), pointer :: conc_ch4_unsat_col(:,:) => null()
     real(r8), pointer :: conc_ch4_sat_col(:,:) => null()
     ! Diagnostic dissolved concentration reconstructed from the conserved
     ! bulk inventory using liquid volume and equilibrium phase capacity.
     real(r8), pointer :: ch4_porewater_col(:,:) => null()
     real(r8), pointer :: ch4_porewater_unsat_col(:,:) => null()
     real(r8), pointer :: ch4_porewater_sat_col(:,:) => null()
     real(r8), pointer :: conc_o2_unsat_col(:,:) => null()
     real(r8), pointer :: conc_o2_sat_col(:,:) => null()
     real(r8), pointer :: conc_co2_unsat_col(:,:) => null()
     real(r8), pointer :: conc_co2_sat_col(:,:) => null()
     real(r8), pointer :: conc_h2_unsat_col(:,:) => null()
     real(r8), pointer :: conc_h2_sat_col(:,:) => null()
     ! Passive C14-equivalent carbon state for the revised methane pools.
     ! Organic fields use g C-equivalent m-3 and gas fields use mol
     ! C-equivalent m-3, matching their corresponding bulk state.
     real(r8), pointer :: c14_acetate_c_unsat_col(:,:) => null()
     real(r8), pointer :: c14_acetate_c_sat_col(:,:) => null()
     real(r8), pointer :: c14_acetate_methanogen_c_unsat_col(:,:) => null()
     real(r8), pointer :: c14_acetate_methanogen_c_sat_col(:,:) => null()
     real(r8), pointer :: c14_h2_methanogen_c_unsat_col(:,:) => null()
     real(r8), pointer :: c14_h2_methanogen_c_sat_col(:,:) => null()
     real(r8), pointer :: c14_aerobic_methanotroph_c_unsat_col(:,:) => null()
     real(r8), pointer :: c14_aerobic_methanotroph_c_sat_col(:,:) => null()
     real(r8), pointer :: c14_anaerobic_methanotroph_c_unsat_col(:,:) => null()
     real(r8), pointer :: c14_anaerobic_methanotroph_c_sat_col(:,:) => null()
     real(r8), pointer :: c14_conc_ch4_unsat_col(:,:) => null()
     real(r8), pointer :: c14_conc_ch4_sat_col(:,:) => null()
     real(r8), pointer :: c14_conc_co2_unsat_col(:,:) => null()
     real(r8), pointer :: c14_conc_co2_sat_col(:,:) => null()
     ! Diagnostic shared-O2 limiter before ELM applies the parameter-file
     ! mino2lim floor.
     real(r8), pointer :: o2_stress_unsat_col(:,:) => null()
     real(r8), pointer :: o2_stress_sat_col(:,:) => null()
     real(r8), pointer :: o2_stress_above_wt_col(:,:) => null()
     real(r8), pointer :: o2_stress_below_wt_col(:,:) => null()
     ! Geometric layer fraction below ZWT within the non-inundated area.
     real(r8), pointer :: unsat_wt_saturated_fraction_col(:,:) => null()

     ! Future conservative partition remapping uses this prior-step fraction.
     real(r8), pointer :: sat_fraction_previous_col(:) => null()

     ! Adapter-owned accounting fields. DOM is deliberately excluded from
     ! additional_carbon_col because it is already in ELM's decomp pools.
     real(r8), pointer :: additional_carbon_col(:) => null()
     real(r8), pointer :: surface_carbon_flux_col(:) => null()
     ! Net lateral CH4 plus CO2 carbon transfer, positive into the column.
     real(r8), pointer :: lateral_carbon_flux_col(:) => null()
     real(r8), pointer :: lateral_nitrogen_flux_col(:) => null()
     real(r8), pointer :: lateral_phosphorus_flux_col(:) => null()
     real(r8), pointer :: lateral_dom_c_flux_col(:) => null()
     real(r8), pointer :: lateral_acetate_c_flux_col(:) => null()
     real(r8), pointer :: lateral_dom_n_flux_col(:) => null()
     real(r8), pointer :: lateral_nh4_flux_col(:) => null()
     real(r8), pointer :: lateral_no3_flux_col(:) => null()
     real(r8), pointer :: lateral_dom_p_flux_col(:) => null()
     real(r8), pointer :: lateral_solution_p_flux_col(:) => null()
     ! Physical aqueous-transport diagnostics. Interface arrays store the
     ! downward-positive flux through the lower face of each decomposition layer.
     real(r8), pointer :: dom_porewater_c_col(:,:) => null()
     real(r8), pointer :: dom_advective_flux_col(:,:) => null()
     real(r8), pointer :: dom_diffusive_flux_col(:,:) => null()
     real(r8), pointer :: dom_macrodispersion_scalar_col(:,:) => null()
     real(r8), pointer :: dom_diffusion_conductivity_col(:,:) => null()
     ! Mineral-N transport uses the same conservative aqueous operator as DOM.
     ! NH4 remains one authoritative total (dissolved plus sorbed) pool; only
     ! its instantaneous equilibrium dissolved fraction is mobile.
     real(r8), pointer :: mineral_nh4_porewater_col(:,:) => null()
     real(r8), pointer :: mineral_no3_porewater_col(:,:) => null()
     real(r8), pointer :: mineral_nh4_mobile_fraction_col(:,:) => null()
     real(r8), pointer :: mineral_nh4_advective_flux_col(:,:) => null()
     real(r8), pointer :: mineral_nh4_diffusive_flux_col(:,:) => null()
     real(r8), pointer :: mineral_no3_advective_flux_col(:,:) => null()
     real(r8), pointer :: mineral_no3_diffusive_flux_col(:,:) => null()
     real(r8), pointer :: dom_complete_bypass_tendency_col(:,:) => null()
     real(r8), pointer :: dom_complete_bypass_carbon_flux_col(:) => null()
     real(r8), pointer :: dom_complete_bypass_nitrogen_flux_col(:) => null()
     real(r8), pointer :: dom_complete_bypass_phosphorus_flux_col(:) => null()
     ! Layer-resolved DOM budget rates. Positive source and loss fields are
     ! stored as magnitudes; net tendency and convergence retain their signs.
     real(r8), pointer :: dom_cascade_production_col(:,:) => null()
     real(r8), pointer :: dom_litter1_production_col(:,:) => null()
     real(r8), pointer :: dom_other_litter_production_col(:,:) => null()
     real(r8), pointer :: dom_som_production_col(:,:) => null()
     real(r8), pointer :: dom_standard_microbe_return_col(:,:) => null()
     real(r8), pointer :: dom_guild_mortality_return_col(:,:) => null()
     real(r8), pointer :: dom_standard_microbe_uptake_col(:,:) => null()
     real(r8), pointer :: dom_fermentation_col(:,:) => null()
     real(r8), pointer :: dom_to_som_col(:,:) => null()
     real(r8), pointer :: dom_cascade_respiration_col(:,:) => null()
     real(r8), pointer :: dom_internal_transport_convergence_col(:,:) => null()
     real(r8), pointer :: dom_lateral_transport_tendency_col(:,:) => null()
     real(r8), pointer :: dom_drainage_loss_col(:,:) => null()
     real(r8), pointer :: dom_net_tendency_col(:,:) => null()
     real(r8), pointer :: dom_profile_restoring_col(:,:) => null()
     real(r8), pointer :: dom_budget_residual_col(:,:) => null()
     real(r8), pointer :: aqueous_carbon_export_col(:) => null()
     real(r8), pointer :: aqueous_nitrogen_export_col(:) => null()
     real(r8), pointer :: aqueous_phosphorus_export_col(:) => null()
     real(r8), pointer :: dom_bottom_carbon_export_col(:) => null()
     real(r8), pointer :: dom_bottom_nitrogen_export_col(:) => null()
     real(r8), pointer :: dom_bottom_phosphorus_export_col(:) => null()
     real(r8), pointer :: dom_carbon_transport_residual_col(:) => null()
     real(r8), pointer :: dom_nitrogen_transport_residual_col(:) => null()
     real(r8), pointer :: dom_phosphorus_transport_residual_col(:) => null()
     real(r8), pointer :: mineral_nh4_export_col(:) => null()
     real(r8), pointer :: mineral_no3_export_col(:) => null()
     real(r8), pointer :: mineral_nh4_transport_residual_col(:) => null()
     real(r8), pointer :: mineral_no3_transport_residual_col(:) => null()
     real(r8), pointer :: surface_ch4_flux_col(:) => null()
     real(r8), pointer :: surface_co2_flux_col(:) => null()
     real(r8), pointer :: c14_surface_ch4_flux_col(:) => null()
     real(r8), pointer :: c14_surface_co2_flux_col(:) => null()
     ! Area-weighted CH4 surface pathways in g C m-2 s-1, positive to air.
     real(r8), pointer :: ch4_surface_diffusion_col(:) => null()
     real(r8), pointer :: ch4_surface_diffusion_unsat_col(:) => null()
     real(r8), pointer :: ch4_surface_diffusion_sat_col(:) => null()
     real(r8), pointer :: ch4_surface_aerenchyma_col(:) => null()
     real(r8), pointer :: ch4_surface_aerenchyma_unsat_col(:) => null()
     real(r8), pointer :: ch4_surface_aerenchyma_sat_col(:) => null()
     real(r8), pointer :: ch4_surface_ebullition_col(:) => null()
     real(r8), pointer :: ch4_surface_ebullition_unsat_col(:) => null()
     real(r8), pointer :: ch4_surface_ebullition_sat_col(:) => null()
     real(r8), pointer :: ch4_production_col(:) => null()
     real(r8), pointer :: ch4_oxidation_col(:) => null()
     ! Area-weighted contributions; each pair sums to its bulk diagnostic.
     real(r8), pointer :: ch4_production_unsat_col(:) => null()
     real(r8), pointer :: ch4_production_sat_col(:) => null()
     real(r8), pointer :: ch4_acetoclastic_production_col(:) => null()
     real(r8), pointer :: ch4_acetoclastic_production_unsat_col(:) => null()
     real(r8), pointer :: ch4_acetoclastic_production_sat_col(:) => null()
     real(r8), pointer :: ch4_hydrogenotrophic_production_col(:) => null()
     real(r8), pointer :: ch4_hydrogenotrophic_production_unsat_col(:) => null()
     real(r8), pointer :: ch4_hydrogenotrophic_production_sat_col(:) => null()
     real(r8), pointer :: ch4_oxidation_unsat_col(:) => null()
     real(r8), pointer :: ch4_oxidation_sat_col(:) => null()
     real(r8), pointer :: ch4_aerobic_oxidation_col(:) => null()
     real(r8), pointer :: ch4_aerobic_oxidation_unsat_col(:) => null()
     real(r8), pointer :: ch4_aerobic_oxidation_sat_col(:) => null()
     real(r8), pointer :: ch4_aerobic_oxidation_pre_o2_col(:) => null()
     real(r8), pointer :: ch4_aerobic_oxidation_pre_o2_unsat_col(:) => null()
     real(r8), pointer :: ch4_aerobic_oxidation_pre_o2_sat_col(:) => null()
     real(r8), pointer :: ch4_anaerobic_oxidation_col(:) => null()
     real(r8), pointer :: ch4_anaerobic_oxidation_unsat_col(:) => null()
     real(r8), pointer :: ch4_anaerobic_oxidation_sat_col(:) => null()
   contains
     procedure, public  :: Init
     procedure, private :: InitAllocate
     procedure, private :: InitCold
     procedure, private :: InitHistory
     procedure, private :: ReadParams
     procedure, public  :: Repartition
     procedure, public  :: Advance
     procedure, private :: UpdateAdditionalCarbon
     procedure, public  :: Restart
  end type microbe_methane_type

contains

  subroutine Init(this, bounds)
    class(microbe_methane_type) :: this
    type(bounds_type), intent(in) :: bounds

    if (.not. use_microbe_methane .or. use_legacy_ch4_with_microbe) return
    call this%ReadParams()
    call this%InitAllocate(bounds)
    call this%InitCold(bounds)
    call this%InitHistory(bounds)
  end subroutine Init

  subroutine InitAllocate(this, bounds)
    use elm_varpar, only : nlevdecomp_full
    use shr_infnan_mod, only : nan => shr_infnan_nan, assignment(=)

    class(microbe_methane_type) :: this
    type(bounds_type), intent(in) :: bounds
    integer :: begc, endc

    begc = bounds%begc
    endc = bounds%endc
    allocate(this%acetate_c_unsat_col(begc:endc,1:nlevdecomp_full)); this%acetate_c_unsat_col = nan
    allocate(this%acetate_c_sat_col(begc:endc,1:nlevdecomp_full)); this%acetate_c_sat_col = nan
    allocate(this%acetate_methanogen_c_unsat_col(begc:endc,1:nlevdecomp_full)); &
         this%acetate_methanogen_c_unsat_col = nan
    allocate(this%acetate_methanogen_c_sat_col(begc:endc,1:nlevdecomp_full)); &
         this%acetate_methanogen_c_sat_col = nan
    allocate(this%h2_methanogen_c_unsat_col(begc:endc,1:nlevdecomp_full)); this%h2_methanogen_c_unsat_col = nan
    allocate(this%h2_methanogen_c_sat_col(begc:endc,1:nlevdecomp_full)); this%h2_methanogen_c_sat_col = nan
    allocate(this%aerobic_methanotroph_c_unsat_col(begc:endc,1:nlevdecomp_full)); &
         this%aerobic_methanotroph_c_unsat_col = nan
    allocate(this%aerobic_methanotroph_c_sat_col(begc:endc,1:nlevdecomp_full)); &
         this%aerobic_methanotroph_c_sat_col = nan
    allocate(this%anaerobic_methanotroph_c_unsat_col(begc:endc,1:nlevdecomp_full)); &
         this%anaerobic_methanotroph_c_unsat_col = nan
    allocate(this%anaerobic_methanotroph_c_sat_col(begc:endc,1:nlevdecomp_full)); &
         this%anaerobic_methanotroph_c_sat_col = nan
    allocate(this%conc_ch4_unsat_col(begc:endc,1:nlevdecomp_full)); this%conc_ch4_unsat_col = nan
    allocate(this%conc_ch4_sat_col(begc:endc,1:nlevdecomp_full)); this%conc_ch4_sat_col = nan
    allocate(this%ch4_porewater_col(begc:endc,1:nlevdecomp_full)); this%ch4_porewater_col = nan
    allocate(this%ch4_porewater_unsat_col(begc:endc,1:nlevdecomp_full)); &
         this%ch4_porewater_unsat_col = nan
    allocate(this%ch4_porewater_sat_col(begc:endc,1:nlevdecomp_full)); &
         this%ch4_porewater_sat_col = nan
    allocate(this%conc_o2_unsat_col(begc:endc,1:nlevdecomp_full)); this%conc_o2_unsat_col = nan
    allocate(this%conc_o2_sat_col(begc:endc,1:nlevdecomp_full)); this%conc_o2_sat_col = nan
    allocate(this%conc_co2_unsat_col(begc:endc,1:nlevdecomp_full)); this%conc_co2_unsat_col = nan
    allocate(this%conc_co2_sat_col(begc:endc,1:nlevdecomp_full)); this%conc_co2_sat_col = nan
    allocate(this%conc_h2_unsat_col(begc:endc,1:nlevdecomp_full)); this%conc_h2_unsat_col = nan
    allocate(this%conc_h2_sat_col(begc:endc,1:nlevdecomp_full)); this%conc_h2_sat_col = nan
    if (use_c14) then
       allocate(this%c14_acetate_c_unsat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_acetate_c_unsat_col = nan
       allocate(this%c14_acetate_c_sat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_acetate_c_sat_col = nan
       allocate(this%c14_acetate_methanogen_c_unsat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_acetate_methanogen_c_unsat_col = nan
       allocate(this%c14_acetate_methanogen_c_sat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_acetate_methanogen_c_sat_col = nan
       allocate(this%c14_h2_methanogen_c_unsat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_h2_methanogen_c_unsat_col = nan
       allocate(this%c14_h2_methanogen_c_sat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_h2_methanogen_c_sat_col = nan
       allocate(this%c14_aerobic_methanotroph_c_unsat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_aerobic_methanotroph_c_unsat_col = nan
       allocate(this%c14_aerobic_methanotroph_c_sat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_aerobic_methanotroph_c_sat_col = nan
       allocate(this%c14_anaerobic_methanotroph_c_unsat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_anaerobic_methanotroph_c_unsat_col = nan
       allocate(this%c14_anaerobic_methanotroph_c_sat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_anaerobic_methanotroph_c_sat_col = nan
       allocate(this%c14_conc_ch4_unsat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_conc_ch4_unsat_col = nan
       allocate(this%c14_conc_ch4_sat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_conc_ch4_sat_col = nan
       allocate(this%c14_conc_co2_unsat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_conc_co2_unsat_col = nan
       allocate(this%c14_conc_co2_sat_col(begc:endc,1:nlevdecomp_full)); &
            this%c14_conc_co2_sat_col = nan
    end if
    allocate(this%o2_stress_unsat_col(begc:endc,1:nlevdecomp_full)); this%o2_stress_unsat_col = nan
    allocate(this%o2_stress_sat_col(begc:endc,1:nlevdecomp_full)); this%o2_stress_sat_col = nan
    allocate(this%o2_stress_above_wt_col(begc:endc,1:nlevdecomp_full)); &
         this%o2_stress_above_wt_col = nan
    allocate(this%o2_stress_below_wt_col(begc:endc,1:nlevdecomp_full)); &
         this%o2_stress_below_wt_col = nan
    allocate(this%unsat_wt_saturated_fraction_col(begc:endc,1:nlevdecomp_full)); &
         this%unsat_wt_saturated_fraction_col = nan
    allocate(this%sat_fraction_previous_col(begc:endc)); this%sat_fraction_previous_col = nan
    allocate(this%additional_carbon_col(begc:endc)); this%additional_carbon_col = nan
    allocate(this%surface_carbon_flux_col(begc:endc)); this%surface_carbon_flux_col = nan
    allocate(this%lateral_carbon_flux_col(begc:endc)); this%lateral_carbon_flux_col = nan
    allocate(this%lateral_nitrogen_flux_col(begc:endc)); this%lateral_nitrogen_flux_col = nan
    allocate(this%lateral_phosphorus_flux_col(begc:endc)); this%lateral_phosphorus_flux_col = nan
    allocate(this%lateral_dom_c_flux_col(begc:endc)); this%lateral_dom_c_flux_col = nan
    allocate(this%lateral_acetate_c_flux_col(begc:endc)); this%lateral_acetate_c_flux_col = nan
    allocate(this%lateral_dom_n_flux_col(begc:endc)); this%lateral_dom_n_flux_col = nan
    allocate(this%lateral_nh4_flux_col(begc:endc)); this%lateral_nh4_flux_col = nan
    allocate(this%lateral_no3_flux_col(begc:endc)); this%lateral_no3_flux_col = nan
    allocate(this%lateral_dom_p_flux_col(begc:endc)); this%lateral_dom_p_flux_col = nan
    allocate(this%lateral_solution_p_flux_col(begc:endc)); &
         this%lateral_solution_p_flux_col = nan
    allocate(this%dom_advective_flux_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_advective_flux_col = nan
    allocate(this%dom_porewater_c_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_porewater_c_col = nan
    allocate(this%dom_diffusive_flux_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_diffusive_flux_col = nan
    allocate(this%dom_macrodispersion_scalar_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_macrodispersion_scalar_col = nan
    allocate(this%dom_diffusion_conductivity_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_diffusion_conductivity_col = nan
    allocate(this%mineral_nh4_porewater_col(begc:endc,1:nlevdecomp_full)); &
         this%mineral_nh4_porewater_col = nan
    allocate(this%mineral_no3_porewater_col(begc:endc,1:nlevdecomp_full)); &
         this%mineral_no3_porewater_col = nan
    allocate(this%mineral_nh4_mobile_fraction_col(begc:endc,1:nlevdecomp_full)); &
         this%mineral_nh4_mobile_fraction_col = nan
    allocate(this%mineral_nh4_advective_flux_col(begc:endc,1:nlevdecomp_full)); &
         this%mineral_nh4_advective_flux_col = nan
    allocate(this%mineral_nh4_diffusive_flux_col(begc:endc,1:nlevdecomp_full)); &
         this%mineral_nh4_diffusive_flux_col = nan
    allocate(this%mineral_no3_advective_flux_col(begc:endc,1:nlevdecomp_full)); &
         this%mineral_no3_advective_flux_col = nan
    allocate(this%mineral_no3_diffusive_flux_col(begc:endc,1:nlevdecomp_full)); &
         this%mineral_no3_diffusive_flux_col = nan
    allocate(this%dom_complete_bypass_tendency_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_complete_bypass_tendency_col = nan
    allocate(this%dom_complete_bypass_carbon_flux_col(begc:endc)); &
         this%dom_complete_bypass_carbon_flux_col = nan
    allocate(this%dom_complete_bypass_nitrogen_flux_col(begc:endc)); &
         this%dom_complete_bypass_nitrogen_flux_col = nan
    allocate(this%dom_complete_bypass_phosphorus_flux_col(begc:endc)); &
         this%dom_complete_bypass_phosphorus_flux_col = nan
    allocate(this%dom_cascade_production_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_cascade_production_col = nan
    allocate(this%dom_litter1_production_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_litter1_production_col = nan
    allocate(this%dom_other_litter_production_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_other_litter_production_col = nan
    allocate(this%dom_som_production_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_som_production_col = nan
    allocate(this%dom_standard_microbe_return_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_standard_microbe_return_col = nan
    allocate(this%dom_guild_mortality_return_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_guild_mortality_return_col = nan
    allocate(this%dom_standard_microbe_uptake_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_standard_microbe_uptake_col = nan
    allocate(this%dom_fermentation_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_fermentation_col = nan
    allocate(this%dom_to_som_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_to_som_col = nan
    allocate(this%dom_cascade_respiration_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_cascade_respiration_col = nan
    allocate(this%dom_internal_transport_convergence_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_internal_transport_convergence_col = nan
    allocate(this%dom_lateral_transport_tendency_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_lateral_transport_tendency_col = nan
    allocate(this%dom_drainage_loss_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_drainage_loss_col = nan
    allocate(this%dom_net_tendency_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_net_tendency_col = nan
    allocate(this%dom_profile_restoring_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_profile_restoring_col = nan
    allocate(this%dom_budget_residual_col(begc:endc,1:nlevdecomp_full)); &
         this%dom_budget_residual_col = nan
    allocate(this%aqueous_carbon_export_col(begc:endc)); this%aqueous_carbon_export_col = nan
    allocate(this%aqueous_nitrogen_export_col(begc:endc)); this%aqueous_nitrogen_export_col = nan
    allocate(this%aqueous_phosphorus_export_col(begc:endc)); &
         this%aqueous_phosphorus_export_col = nan
    allocate(this%dom_bottom_carbon_export_col(begc:endc)); &
         this%dom_bottom_carbon_export_col = nan
    allocate(this%dom_bottom_nitrogen_export_col(begc:endc)); &
         this%dom_bottom_nitrogen_export_col = nan
    allocate(this%dom_bottom_phosphorus_export_col(begc:endc)); &
         this%dom_bottom_phosphorus_export_col = nan
    allocate(this%dom_carbon_transport_residual_col(begc:endc)); &
         this%dom_carbon_transport_residual_col = nan
    allocate(this%dom_nitrogen_transport_residual_col(begc:endc)); &
         this%dom_nitrogen_transport_residual_col = nan
    allocate(this%dom_phosphorus_transport_residual_col(begc:endc)); &
         this%dom_phosphorus_transport_residual_col = nan
    allocate(this%mineral_nh4_export_col(begc:endc)); this%mineral_nh4_export_col = nan
    allocate(this%mineral_no3_export_col(begc:endc)); this%mineral_no3_export_col = nan
    allocate(this%mineral_nh4_transport_residual_col(begc:endc)); &
         this%mineral_nh4_transport_residual_col = nan
    allocate(this%mineral_no3_transport_residual_col(begc:endc)); &
         this%mineral_no3_transport_residual_col = nan
    allocate(this%surface_ch4_flux_col(begc:endc)); this%surface_ch4_flux_col = nan
    allocate(this%surface_co2_flux_col(begc:endc)); this%surface_co2_flux_col = nan
    allocate(this%c14_surface_ch4_flux_col(begc:endc)); this%c14_surface_ch4_flux_col = nan
    allocate(this%c14_surface_co2_flux_col(begc:endc)); this%c14_surface_co2_flux_col = nan
    allocate(this%ch4_surface_diffusion_col(begc:endc)); this%ch4_surface_diffusion_col = nan
    allocate(this%ch4_surface_diffusion_unsat_col(begc:endc)); &
         this%ch4_surface_diffusion_unsat_col = nan
    allocate(this%ch4_surface_diffusion_sat_col(begc:endc)); this%ch4_surface_diffusion_sat_col = nan
    allocate(this%ch4_surface_aerenchyma_col(begc:endc)); this%ch4_surface_aerenchyma_col = nan
    allocate(this%ch4_surface_aerenchyma_unsat_col(begc:endc)); &
         this%ch4_surface_aerenchyma_unsat_col = nan
    allocate(this%ch4_surface_aerenchyma_sat_col(begc:endc)); &
         this%ch4_surface_aerenchyma_sat_col = nan
    allocate(this%ch4_surface_ebullition_col(begc:endc)); this%ch4_surface_ebullition_col = nan
    allocate(this%ch4_surface_ebullition_unsat_col(begc:endc)); &
         this%ch4_surface_ebullition_unsat_col = nan
    allocate(this%ch4_surface_ebullition_sat_col(begc:endc)); this%ch4_surface_ebullition_sat_col = nan
    allocate(this%ch4_production_col(begc:endc)); this%ch4_production_col = nan
    allocate(this%ch4_oxidation_col(begc:endc)); this%ch4_oxidation_col = nan
    allocate(this%ch4_production_unsat_col(begc:endc)); this%ch4_production_unsat_col = nan
    allocate(this%ch4_production_sat_col(begc:endc)); this%ch4_production_sat_col = nan
    allocate(this%ch4_acetoclastic_production_col(begc:endc)); &
         this%ch4_acetoclastic_production_col = nan
    allocate(this%ch4_acetoclastic_production_unsat_col(begc:endc)); &
         this%ch4_acetoclastic_production_unsat_col = nan
    allocate(this%ch4_acetoclastic_production_sat_col(begc:endc)); &
         this%ch4_acetoclastic_production_sat_col = nan
    allocate(this%ch4_hydrogenotrophic_production_col(begc:endc)); &
         this%ch4_hydrogenotrophic_production_col = nan
    allocate(this%ch4_hydrogenotrophic_production_unsat_col(begc:endc)); &
         this%ch4_hydrogenotrophic_production_unsat_col = nan
    allocate(this%ch4_hydrogenotrophic_production_sat_col(begc:endc)); &
         this%ch4_hydrogenotrophic_production_sat_col = nan
    allocate(this%ch4_oxidation_unsat_col(begc:endc)); this%ch4_oxidation_unsat_col = nan
    allocate(this%ch4_oxidation_sat_col(begc:endc)); this%ch4_oxidation_sat_col = nan
    allocate(this%ch4_aerobic_oxidation_col(begc:endc)); this%ch4_aerobic_oxidation_col = nan
    allocate(this%ch4_aerobic_oxidation_unsat_col(begc:endc)); this%ch4_aerobic_oxidation_unsat_col = nan
    allocate(this%ch4_aerobic_oxidation_sat_col(begc:endc)); this%ch4_aerobic_oxidation_sat_col = nan
    allocate(this%ch4_aerobic_oxidation_pre_o2_col(begc:endc)); &
         this%ch4_aerobic_oxidation_pre_o2_col = nan
    allocate(this%ch4_aerobic_oxidation_pre_o2_unsat_col(begc:endc)); &
         this%ch4_aerobic_oxidation_pre_o2_unsat_col = nan
    allocate(this%ch4_aerobic_oxidation_pre_o2_sat_col(begc:endc)); &
         this%ch4_aerobic_oxidation_pre_o2_sat_col = nan
    allocate(this%ch4_anaerobic_oxidation_col(begc:endc)); this%ch4_anaerobic_oxidation_col = nan
    allocate(this%ch4_anaerobic_oxidation_unsat_col(begc:endc)); &
         this%ch4_anaerobic_oxidation_unsat_col = nan
    allocate(this%ch4_anaerobic_oxidation_sat_col(begc:endc)); this%ch4_anaerobic_oxidation_sat_col = nan
  end subroutine InitAllocate

  subroutine ReadParams(this)
    use MicrobeMethaneParamsMod, only : assertMicrobeMethaneParamsRead
    class(microbe_methane_type) :: this
    call assertMicrobeMethaneParamsRead()
  end subroutine ReadParams

  subroutine InitCold(this, bounds)
    use elm_varpar, only : nlevdecomp
    use elm_varcon, only : c14ratio
    use ColumnType, only : col_pp
    use MicrobeMethaneParamsMod, only : MicrobeMethaneParamsInst

    class(microbe_methane_type) :: this
    type(bounds_type), intent(in) :: bounds
    integer :: c
    real(r8) :: biomass_seed

    biomass_seed = MicrobeMethaneParamsInst%mfg_biomass_min
    ! History aggregation can inspect the complete allocated decomposition
    ! dimension, including inactive columns and levels below nlevdecomp. Keep
    ! those entries finite and carbon-neutral; active soil levels are seeded
    ! below.
    this%acetate_c_unsat_col = 0._r8
    this%acetate_c_sat_col = 0._r8
    this%acetate_methanogen_c_unsat_col = 0._r8
    this%acetate_methanogen_c_sat_col = 0._r8
    this%h2_methanogen_c_unsat_col = 0._r8
    this%h2_methanogen_c_sat_col = 0._r8
    this%aerobic_methanotroph_c_unsat_col = 0._r8
    this%aerobic_methanotroph_c_sat_col = 0._r8
    this%anaerobic_methanotroph_c_unsat_col = 0._r8
    this%anaerobic_methanotroph_c_sat_col = 0._r8
    this%conc_ch4_unsat_col = 0._r8
    this%conc_ch4_sat_col = 0._r8
    this%ch4_porewater_col = 0._r8
    this%ch4_porewater_unsat_col = 0._r8
    this%ch4_porewater_sat_col = 0._r8
    this%conc_o2_unsat_col = 0._r8
    this%conc_o2_sat_col = 0._r8
    this%conc_co2_unsat_col = 0._r8
    this%conc_co2_sat_col = 0._r8
    this%conc_h2_unsat_col = 0._r8
    this%conc_h2_sat_col = 0._r8
    if (use_c14) then
       this%c14_acetate_c_unsat_col = 0._r8
       this%c14_acetate_c_sat_col = 0._r8
       this%c14_acetate_methanogen_c_unsat_col = 0._r8
       this%c14_acetate_methanogen_c_sat_col = 0._r8
       this%c14_h2_methanogen_c_unsat_col = 0._r8
       this%c14_h2_methanogen_c_sat_col = 0._r8
       this%c14_aerobic_methanotroph_c_unsat_col = 0._r8
       this%c14_aerobic_methanotroph_c_sat_col = 0._r8
       this%c14_anaerobic_methanotroph_c_unsat_col = 0._r8
       this%c14_anaerobic_methanotroph_c_sat_col = 0._r8
       this%c14_conc_ch4_unsat_col = 0._r8
       this%c14_conc_ch4_sat_col = 0._r8
       this%c14_conc_co2_unsat_col = 0._r8
       this%c14_conc_co2_sat_col = 0._r8
    end if
    this%o2_stress_unsat_col = 0._r8
    this%o2_stress_sat_col = 0._r8
    this%o2_stress_above_wt_col = 0._r8
    this%o2_stress_below_wt_col = 0._r8
    this%unsat_wt_saturated_fraction_col = 0._r8
    this%sat_fraction_previous_col = 0._r8
    this%additional_carbon_col = 0._r8
    this%surface_carbon_flux_col = 0._r8
    this%lateral_carbon_flux_col = 0._r8
    this%lateral_nitrogen_flux_col = 0._r8
    this%lateral_phosphorus_flux_col = 0._r8
    this%lateral_dom_c_flux_col = 0._r8
    this%lateral_acetate_c_flux_col = 0._r8
    this%lateral_dom_n_flux_col = 0._r8
    this%lateral_nh4_flux_col = 0._r8
    this%lateral_no3_flux_col = 0._r8
    this%lateral_dom_p_flux_col = 0._r8
    this%lateral_solution_p_flux_col = 0._r8
    this%dom_advective_flux_col = 0._r8
    this%dom_porewater_c_col = 0._r8
    this%dom_diffusive_flux_col = 0._r8
    this%dom_macrodispersion_scalar_col = 0._r8
    this%dom_diffusion_conductivity_col = 0._r8
    this%mineral_nh4_porewater_col = 0._r8
    this%mineral_no3_porewater_col = 0._r8
    this%mineral_nh4_mobile_fraction_col = 0._r8
    this%mineral_nh4_advective_flux_col = 0._r8
    this%mineral_nh4_diffusive_flux_col = 0._r8
    this%mineral_no3_advective_flux_col = 0._r8
    this%mineral_no3_diffusive_flux_col = 0._r8
    this%dom_complete_bypass_tendency_col = 0._r8
    this%dom_complete_bypass_carbon_flux_col = 0._r8
    this%dom_complete_bypass_nitrogen_flux_col = 0._r8
    this%dom_complete_bypass_phosphorus_flux_col = 0._r8
    this%dom_cascade_production_col = 0._r8
    this%dom_litter1_production_col = 0._r8
    this%dom_other_litter_production_col = 0._r8
    this%dom_som_production_col = 0._r8
    this%dom_standard_microbe_return_col = 0._r8
    this%dom_guild_mortality_return_col = 0._r8
    this%dom_standard_microbe_uptake_col = 0._r8
    this%dom_fermentation_col = 0._r8
    this%dom_to_som_col = 0._r8
    this%dom_cascade_respiration_col = 0._r8
    this%dom_internal_transport_convergence_col = 0._r8
    this%dom_lateral_transport_tendency_col = 0._r8
    this%dom_drainage_loss_col = 0._r8
    this%dom_net_tendency_col = 0._r8
    this%dom_profile_restoring_col = 0._r8
    this%dom_budget_residual_col = 0._r8
    this%aqueous_carbon_export_col = 0._r8
    this%aqueous_nitrogen_export_col = 0._r8
    this%aqueous_phosphorus_export_col = 0._r8
    this%dom_bottom_carbon_export_col = 0._r8
    this%dom_bottom_nitrogen_export_col = 0._r8
    this%dom_bottom_phosphorus_export_col = 0._r8
    this%dom_carbon_transport_residual_col = 0._r8
    this%dom_nitrogen_transport_residual_col = 0._r8
    this%dom_phosphorus_transport_residual_col = 0._r8
    this%mineral_nh4_export_col = 0._r8
    this%mineral_no3_export_col = 0._r8
    this%mineral_nh4_transport_residual_col = 0._r8
    this%mineral_no3_transport_residual_col = 0._r8
    this%surface_ch4_flux_col = 0._r8
    this%surface_co2_flux_col = 0._r8
    this%c14_surface_ch4_flux_col = 0._r8
    this%c14_surface_co2_flux_col = 0._r8
    this%ch4_surface_diffusion_col = 0._r8
    this%ch4_surface_diffusion_unsat_col = 0._r8
    this%ch4_surface_diffusion_sat_col = 0._r8
    this%ch4_surface_aerenchyma_col = 0._r8
    this%ch4_surface_aerenchyma_unsat_col = 0._r8
    this%ch4_surface_aerenchyma_sat_col = 0._r8
    this%ch4_surface_ebullition_col = 0._r8
    this%ch4_surface_ebullition_unsat_col = 0._r8
    this%ch4_surface_ebullition_sat_col = 0._r8
    this%ch4_production_col = 0._r8
    this%ch4_oxidation_col = 0._r8
    this%ch4_production_unsat_col = 0._r8
    this%ch4_production_sat_col = 0._r8
    this%ch4_acetoclastic_production_col = 0._r8
    this%ch4_acetoclastic_production_unsat_col = 0._r8
    this%ch4_acetoclastic_production_sat_col = 0._r8
    this%ch4_hydrogenotrophic_production_col = 0._r8
    this%ch4_hydrogenotrophic_production_unsat_col = 0._r8
    this%ch4_hydrogenotrophic_production_sat_col = 0._r8
    this%ch4_oxidation_unsat_col = 0._r8
    this%ch4_oxidation_sat_col = 0._r8
    this%ch4_aerobic_oxidation_col = 0._r8
    this%ch4_aerobic_oxidation_unsat_col = 0._r8
    this%ch4_aerobic_oxidation_sat_col = 0._r8
    this%ch4_aerobic_oxidation_pre_o2_col = 0._r8
    this%ch4_aerobic_oxidation_pre_o2_unsat_col = 0._r8
    this%ch4_aerobic_oxidation_pre_o2_sat_col = 0._r8
    this%ch4_anaerobic_oxidation_col = 0._r8
    this%ch4_anaerobic_oxidation_unsat_col = 0._r8
    this%ch4_anaerobic_oxidation_sat_col = 0._r8

    do c = bounds%begc, bounds%endc
       if (col_pp%is_soil(c) .or. col_pp%is_crop(c)) then
          this%acetate_c_unsat_col(c,1:nlevdecomp) = 0._r8
          this%acetate_c_sat_col(c,1:nlevdecomp) = 0._r8
          this%acetate_methanogen_c_unsat_col(c,1:nlevdecomp) = biomass_seed
          this%acetate_methanogen_c_sat_col(c,1:nlevdecomp) = biomass_seed
          this%h2_methanogen_c_unsat_col(c,1:nlevdecomp) = biomass_seed
          this%h2_methanogen_c_sat_col(c,1:nlevdecomp) = biomass_seed
          this%aerobic_methanotroph_c_unsat_col(c,1:nlevdecomp) = biomass_seed
          this%aerobic_methanotroph_c_sat_col(c,1:nlevdecomp) = biomass_seed
          this%anaerobic_methanotroph_c_unsat_col(c,1:nlevdecomp) = biomass_seed
          this%anaerobic_methanotroph_c_sat_col(c,1:nlevdecomp) = biomass_seed
          this%conc_ch4_unsat_col(c,1:nlevdecomp) = 0._r8
          this%conc_ch4_sat_col(c,1:nlevdecomp) = 0._r8
          this%conc_o2_unsat_col(c,1:nlevdecomp) = 0._r8
          this%conc_o2_sat_col(c,1:nlevdecomp) = 0._r8
          this%conc_co2_unsat_col(c,1:nlevdecomp) = 0._r8
          this%conc_co2_sat_col(c,1:nlevdecomp) = 0._r8
          this%conc_h2_unsat_col(c,1:nlevdecomp) = 0._r8
          this%conc_h2_sat_col(c,1:nlevdecomp) = 0._r8
          if (use_c14) then
             this%c14_acetate_c_unsat_col(c,1:nlevdecomp) = 0._r8
             this%c14_acetate_c_sat_col(c,1:nlevdecomp) = 0._r8
             this%c14_acetate_methanogen_c_unsat_col(c,1:nlevdecomp) = &
                  c14ratio * biomass_seed
             this%c14_acetate_methanogen_c_sat_col(c,1:nlevdecomp) = &
                  c14ratio * biomass_seed
             this%c14_h2_methanogen_c_unsat_col(c,1:nlevdecomp) = c14ratio * biomass_seed
             this%c14_h2_methanogen_c_sat_col(c,1:nlevdecomp) = c14ratio * biomass_seed
             this%c14_aerobic_methanotroph_c_unsat_col(c,1:nlevdecomp) = &
                  c14ratio * biomass_seed
             this%c14_aerobic_methanotroph_c_sat_col(c,1:nlevdecomp) = &
                  c14ratio * biomass_seed
             this%c14_anaerobic_methanotroph_c_unsat_col(c,1:nlevdecomp) = &
                  c14ratio * biomass_seed
             this%c14_anaerobic_methanotroph_c_sat_col(c,1:nlevdecomp) = &
                  c14ratio * biomass_seed
             this%c14_conc_ch4_unsat_col(c,1:nlevdecomp) = 0._r8
             this%c14_conc_ch4_sat_col(c,1:nlevdecomp) = 0._r8
             this%c14_conc_co2_unsat_col(c,1:nlevdecomp) = 0._r8
             this%c14_conc_co2_sat_col(c,1:nlevdecomp) = 0._r8
          end if
          this%o2_stress_unsat_col(c,1:nlevdecomp) = 0._r8
          this%o2_stress_sat_col(c,1:nlevdecomp) = 0._r8
          this%o2_stress_above_wt_col(c,1:nlevdecomp) = 0._r8
          this%o2_stress_below_wt_col(c,1:nlevdecomp) = 0._r8
          this%unsat_wt_saturated_fraction_col(c,1:nlevdecomp) = 0._r8
          this%additional_carbon_col(c) = 0._r8
          this%surface_carbon_flux_col(c) = 0._r8
          this%lateral_carbon_flux_col(c) = 0._r8
          this%lateral_nitrogen_flux_col(c) = 0._r8
          this%lateral_phosphorus_flux_col(c) = 0._r8
          this%surface_ch4_flux_col(c) = 0._r8
          this%surface_co2_flux_col(c) = 0._r8
          this%c14_surface_ch4_flux_col(c) = 0._r8
          this%c14_surface_co2_flux_col(c) = 0._r8
       end if
    end do
    call this%UpdateAdditionalCarbon(bounds)
  end subroutine InitCold

  subroutine InitHistory(this, bounds)
    use histFileMod, only : hist_addfld_decomp, hist_addfld1d

    class(microbe_methane_type) :: this
    type(bounds_type), intent(in) :: bounds

    call add_state('MM_ACETATE_C_UNSAT', 'gC/m^3', &
         'acetate carbon concentration in unsaturated subarea', this%acetate_c_unsat_col)
    call add_state('MM_ACETATE_C_SAT', 'gC/m^3', &
         'acetate carbon concentration in saturated subarea', this%acetate_c_sat_col)
    call add_state('MM_ACET_METH_C_UNSAT', 'gC/m^3', &
         'acetoclastic methanogen biomass carbon in unsaturated subarea', &
         this%acetate_methanogen_c_unsat_col)
    call add_state('MM_ACET_METH_C_SAT', 'gC/m^3', &
         'acetoclastic methanogen biomass carbon in saturated subarea', &
         this%acetate_methanogen_c_sat_col)
    call add_state('MM_H2_METH_C_UNSAT', 'gC/m^3', &
         'hydrogenotrophic methanogen biomass carbon in unsaturated subarea', &
         this%h2_methanogen_c_unsat_col)
    call add_state('MM_H2_METH_C_SAT', 'gC/m^3', &
         'hydrogenotrophic methanogen biomass carbon in saturated subarea', &
         this%h2_methanogen_c_sat_col)
    call add_state('MM_AER_METHANOTROPH_C_UNSAT', 'gC/m^3', &
         'aerobic methanotroph biomass carbon in unsaturated subarea', &
         this%aerobic_methanotroph_c_unsat_col)
    call add_state('MM_AER_METHANOTROPH_C_SAT', 'gC/m^3', &
         'aerobic methanotroph biomass carbon in saturated subarea', &
         this%aerobic_methanotroph_c_sat_col)
    call add_state('MM_ANAER_METHANOTROPH_C_UNSAT', 'gC/m^3', &
         'anaerobic methanotroph biomass carbon in unsaturated subarea', &
         this%anaerobic_methanotroph_c_unsat_col)
    call add_state('MM_ANAER_METHANOTROPH_C_SAT', 'gC/m^3', &
         'anaerobic methanotroph biomass carbon in saturated subarea', &
         this%anaerobic_methanotroph_c_sat_col)
    call add_state('MM_CONC_CH4_UNSAT', 'mol/m^3', &
         'bulk-soil methane inventory density in unsaturated subarea', this%conc_ch4_unsat_col)
    call add_state('MM_CONC_CH4_SAT', 'mol/m^3', &
         'bulk-soil methane inventory density in saturated subarea', this%conc_ch4_sat_col)
    call hist_addfld_decomp(fname='MM_CH4_POREWATER', units='mol/m^3 water', &
         type2d='levdcmp', avgflag='A', &
         long_name='area-weighted dissolved porewater methane inferred from bulk inventory', &
         ptr_col=this%ch4_porewater_col, default='inactive')
    call hist_addfld_decomp(fname='MM_CH4_POREWATER_UNSAT', units='mol/m^3 water', &
         type2d='levdcmp', avgflag='A', &
         long_name='unsaturated-subarea dissolved porewater methane inferred from bulk inventory', &
         ptr_col=this%ch4_porewater_unsat_col, default='inactive')
    call hist_addfld_decomp(fname='MM_CH4_POREWATER_SAT', units='mol/m^3 water', &
         type2d='levdcmp', avgflag='A', &
         long_name='saturated-subarea dissolved porewater methane inferred from bulk inventory', &
         ptr_col=this%ch4_porewater_sat_col, default='inactive')
    call add_state('MM_CONC_O2_UNSAT', 'mol/m^3', &
         'bulk-soil oxygen inventory density in unsaturated subarea', this%conc_o2_unsat_col)
    call add_state('MM_CONC_O2_SAT', 'mol/m^3', &
         'bulk-soil oxygen inventory density in saturated subarea', this%conc_o2_sat_col)
    call add_state('MM_CONC_CO2_UNSAT', 'mol/m^3', &
         'bulk-soil carbon dioxide inventory density in unsaturated subarea', this%conc_co2_unsat_col)
    call add_state('MM_CONC_CO2_SAT', 'mol/m^3', &
         'bulk-soil carbon dioxide inventory density in saturated subarea', this%conc_co2_sat_col)
    if (use_c14) then
       call add_state('C14_MM_ACETATE_C_UNSAT', 'gC14/m^3', &
            'C14-equivalent acetate carbon in unsaturated subarea', &
            this%c14_acetate_c_unsat_col)
       call add_state('C14_MM_ACETATE_C_SAT', 'gC14/m^3', &
            'C14-equivalent acetate carbon in saturated subarea', &
            this%c14_acetate_c_sat_col)
       call add_state('C14_MM_ACET_METH_C_UNSAT', 'gC14/m^3', &
            'C14-equivalent acetoclastic methanogen biomass in unsaturated subarea', &
            this%c14_acetate_methanogen_c_unsat_col)
       call add_state('C14_MM_ACET_METH_C_SAT', 'gC14/m^3', &
            'C14-equivalent acetoclastic methanogen biomass in saturated subarea', &
            this%c14_acetate_methanogen_c_sat_col)
       call add_state('C14_MM_H2_METH_C_UNSAT', 'gC14/m^3', &
            'C14-equivalent hydrogenotrophic methanogen biomass in unsaturated subarea', &
            this%c14_h2_methanogen_c_unsat_col)
       call add_state('C14_MM_H2_METH_C_SAT', 'gC14/m^3', &
            'C14-equivalent hydrogenotrophic methanogen biomass in saturated subarea', &
            this%c14_h2_methanogen_c_sat_col)
       call add_state('C14_MM_AER_METHANOTROPH_C_UNSAT', 'gC14/m^3', &
            'C14-equivalent aerobic methanotroph biomass in unsaturated subarea', &
            this%c14_aerobic_methanotroph_c_unsat_col)
       call add_state('C14_MM_AER_METHANOTROPH_C_SAT', 'gC14/m^3', &
            'C14-equivalent aerobic methanotroph biomass in saturated subarea', &
            this%c14_aerobic_methanotroph_c_sat_col)
       call add_state('C14_MM_ANAER_METHANOTROPH_C_UNSAT', 'gC14/m^3', &
            'C14-equivalent anaerobic methanotroph biomass in unsaturated subarea', &
            this%c14_anaerobic_methanotroph_c_unsat_col)
       call add_state('C14_MM_ANAER_METHANOTROPH_C_SAT', 'gC14/m^3', &
            'C14-equivalent anaerobic methanotroph biomass in saturated subarea', &
            this%c14_anaerobic_methanotroph_c_sat_col)
       call add_state('C14_MM_CONC_CH4_UNSAT', 'molC14/m^3', &
            'C14-equivalent methane inventory in unsaturated subarea', &
            this%c14_conc_ch4_unsat_col)
       call add_state('C14_MM_CONC_CH4_SAT', 'molC14/m^3', &
            'C14-equivalent methane inventory in saturated subarea', &
            this%c14_conc_ch4_sat_col)
       call add_state('C14_MM_CONC_CO2_UNSAT', 'molC14/m^3', &
            'C14-equivalent carbon dioxide inventory in unsaturated subarea', &
            this%c14_conc_co2_unsat_col)
       call add_state('C14_MM_CONC_CO2_SAT', 'molC14/m^3', &
            'C14-equivalent carbon dioxide inventory in saturated subarea', &
            this%c14_conc_co2_sat_col)
       call hist_addfld1d(fname='C14_MM_SURFACE_CH4_FLUX', units='gC14/m^2/s', &
            avgflag='A', long_name='C14-equivalent revised methane CH4 flux; positive to atmosphere', &
            ptr_col=this%c14_surface_ch4_flux_col, default='inactive')
       call hist_addfld1d(fname='C14_MM_SURFACE_CO2_FLUX', units='gC14/m^2/s', &
            avgflag='A', long_name='C14-equivalent revised methane CO2 flux; positive to atmosphere', &
            ptr_col=this%c14_surface_co2_flux_col, default='inactive')
    end if
    call add_state('MM_CONC_H2_UNSAT', 'mol/m^3', &
         'bulk-soil hydrogen inventory density in unsaturated subarea', this%conc_h2_unsat_col)
    call add_state('MM_CONC_H2_SAT', 'mol/m^3', &
         'bulk-soil hydrogen inventory density in saturated subarea', this%conc_h2_sat_col)
    call hist_addfld_decomp(fname='MM_O2_STRESS_UNSAT', units='1', type2d='levdcmp', &
         avgflag='A', &
         long_name='water-table-weighted oxygen stress in non-inundated subarea before decomposition floor', &
         ptr_col=this%o2_stress_unsat_col, default='inactive')
    call hist_addfld_decomp(fname='MM_O2_STRESS_SAT', units='1', type2d='levdcmp', &
         avgflag='A', &
         long_name='raw shared oxygen stress in saturated subarea before decomposition floor', &
         ptr_col=this%o2_stress_sat_col, default='inactive')
    call hist_addfld_decomp(fname='MM_O2_STRESS_ABOVE_WT', units='1', type2d='levdcmp', &
         avgflag='A', &
         long_name='endpoint oxygen stress using above-water-table reaction environment', &
         ptr_col=this%o2_stress_above_wt_col, default='inactive')
    call hist_addfld_decomp(fname='MM_O2_STRESS_BELOW_WT', units='1', type2d='levdcmp', &
         avgflag='A', &
         long_name='endpoint oxygen stress using below-water-table reaction environment', &
         ptr_col=this%o2_stress_below_wt_col, default='inactive')
    call hist_addfld_decomp(fname='MM_UNSAT_WT_SAT_FRAC', units='1', type2d='levdcmp', &
         avgflag='A', &
         long_name='fraction of layer below ZWT within revised-methane non-inundated area', &
         ptr_col=this%unsat_wt_saturated_fraction_col, default='inactive')
    call hist_addfld1d(fname='MM_ADDITIONAL_C', units='gC/m^2', avgflag='A', &
         long_name='revised methane carbon storage excluding authoritative DOM', &
         ptr_col=this%additional_carbon_col, default='inactive')
    call hist_addfld1d(fname='MM_SURFACE_C_FLUX', units='gC/m^2/s', avgflag='A', &
         long_name='net revised methane CH4 plus CO2 carbon flux; positive to atmosphere', &
         ptr_col=this%surface_carbon_flux_col, default='inactive')
    call hist_addfld1d(fname='MM_LATERAL_C_FLUX', units='gC/m^2/s', avgflag='A', &
         long_name='net gas plus aqueous lateral carbon transfer; positive into column', &
         ptr_col=this%lateral_carbon_flux_col, default='inactive')
    call hist_addfld1d(fname='MM_LATERAL_N_FLUX', units='gN/m^2/s', avgflag='A', &
         long_name='net aqueous DOM plus mineral nitrogen lateral transfer; positive into column', &
         ptr_col=this%lateral_nitrogen_flux_col, default='inactive')
    call hist_addfld1d(fname='MM_LATERAL_P_FLUX', units='gP/m^2/s', avgflag='A', &
         long_name='net aqueous DOM plus solution phosphorus lateral transfer; positive into column', &
         ptr_col=this%lateral_phosphorus_flux_col, default='inactive')
    call hist_addfld1d(fname='MM_LATERAL_DOM_C_FLUX', units='gC/m^2/s', avgflag='A', &
         long_name='net lateral dissolved organic carbon transfer; positive into column', &
         ptr_col=this%lateral_dom_c_flux_col, default='inactive')
    call hist_addfld1d(fname='MM_LATERAL_ACETATE_C_FLUX', units='gC/m^2/s', avgflag='A', &
         long_name='net lateral acetate carbon transfer; positive into column', &
         ptr_col=this%lateral_acetate_c_flux_col, default='inactive')
    call hist_addfld1d(fname='MM_LATERAL_DOM_N_FLUX', units='gN/m^2/s', avgflag='A', &
         long_name='net lateral dissolved organic nitrogen transfer; positive into column', &
         ptr_col=this%lateral_dom_n_flux_col, default='inactive')
    call hist_addfld1d(fname='MM_LATERAL_NH4_FLUX', units='gN/m^2/s', avgflag='A', &
         long_name='net lateral dissolved ammonium transfer; positive into column', &
         ptr_col=this%lateral_nh4_flux_col, default='inactive')
    call hist_addfld1d(fname='MM_LATERAL_NO3_FLUX', units='gN/m^2/s', avgflag='A', &
         long_name='net lateral nitrate transfer; positive into column', &
         ptr_col=this%lateral_no3_flux_col, default='inactive')
    call hist_addfld1d(fname='MM_LATERAL_DOM_P_FLUX', units='gP/m^2/s', avgflag='A', &
         long_name='net lateral dissolved organic phosphorus transfer; positive into column', &
         ptr_col=this%lateral_dom_p_flux_col, default='inactive')
    call hist_addfld1d(fname='MM_LATERAL_SOLUTION_P_FLUX', units='gP/m^2/s', avgflag='A', &
         long_name='net lateral inorganic solution phosphorus transfer; positive into column', &
         ptr_col=this%lateral_solution_p_flux_col, default='inactive')
    call hist_addfld_decomp(fname='MM_DOM_ADV_FLUX', units='gC/m^2/s', type2d='levdcmp', &
         avgflag='A', long_name='downward DOM carbon advective flux at lower layer face', &
         ptr_col=this%dom_advective_flux_col, default='inactive')
    call hist_addfld_decomp(fname='MM_DOM_POREWATER_C', units='gC/m^3', type2d='levdcmp', &
         avgflag='A', &
         long_name='mobile porewater DOM carbon; zero below minimum liquid fraction', &
         ptr_col=this%dom_porewater_c_col, default='inactive')
    call hist_addfld_decomp(fname='MM_DOM_DIFF_FLUX', units='gC/m^2/s', type2d='levdcmp', &
         avgflag='A', long_name='downward DOM carbon diffusive flux at lower layer face', &
         ptr_col=this%dom_diffusive_flux_col, default='inactive')
    call hist_addfld_decomp(fname='MM_DOM_MACRODISP_SCALAR', units='1', type2d='levdcmp', &
         avgflag='A', long_name='layer scalar applied to saturated DOM macrodispersion', &
         ptr_col=this%dom_macrodispersion_scalar_col, default='inactive')
    call hist_addfld_decomp(fname='MM_DOM_DIFF_CONDUCTIVITY', units='m2/s', type2d='levdcmp', &
         avgflag='A', long_name='total layer DOM diffusion and dispersion conductivity', &
         ptr_col=this%dom_diffusion_conductivity_col, default='inactive')
    call hist_addfld_decomp(fname='MM_NH4_POREWATER', units='gN/m^3 water', type2d='levdcmp', &
         avgflag='A', long_name='equilibrium dissolved ammonium concentration', &
         ptr_col=this%mineral_nh4_porewater_col, default='inactive')
    call hist_addfld_decomp(fname='MM_NO3_POREWATER', units='gN/m^3 water', type2d='levdcmp', &
         avgflag='A', long_name='dissolved nitrate concentration', &
         ptr_col=this%mineral_no3_porewater_col, default='inactive')
    call hist_addfld_decomp(fname='MM_NH4_MOBILE_FRAC', units='1', type2d='levdcmp', &
         avgflag='A', long_name='equilibrium dissolved fraction of total ammonium', &
         ptr_col=this%mineral_nh4_mobile_fraction_col, default='inactive')
    call hist_addfld_decomp(fname='MM_NH4_ADV_FLUX', units='gN/m^2/s', type2d='levdcmp', &
         avgflag='A', long_name='downward dissolved ammonium advective flux at lower layer face', &
         ptr_col=this%mineral_nh4_advective_flux_col, default='inactive')
    call hist_addfld_decomp(fname='MM_NH4_DIFF_FLUX', units='gN/m^2/s', type2d='levdcmp', &
         avgflag='A', long_name='downward dissolved ammonium diffusive flux at lower layer face', &
         ptr_col=this%mineral_nh4_diffusive_flux_col, default='inactive')
    call hist_addfld_decomp(fname='MM_NO3_ADV_FLUX', units='gN/m^2/s', type2d='levdcmp', &
         avgflag='A', long_name='downward nitrate advective flux at lower layer face', &
         ptr_col=this%mineral_no3_advective_flux_col, default='inactive')
    call hist_addfld_decomp(fname='MM_NO3_DIFF_FLUX', units='gN/m^2/s', type2d='levdcmp', &
         avgflag='A', long_name='downward nitrate diffusive flux at lower layer face', &
         ptr_col=this%mineral_no3_diffusive_flux_col, default='inactive')
    call add_dom_budget_rate('MM_DOM_PREFERENTIAL_FLOW_TEND', &
         'diagnostic complete-bypass DOM carbon tendency; negative donor and positive receiver', &
         this%dom_complete_bypass_tendency_col)
    call add_aqueous_flux('MM_DOM_PREFERENTIAL_FLOW_C', 'gC/m^2/s', &
         'DOM carbon transferred directly from upper peat to the water-table layer', &
         this%dom_complete_bypass_carbon_flux_col)
    call add_aqueous_flux('MM_DOM_PREFERENTIAL_FLOW_N', 'gN/m^2/s', &
         'DOM nitrogen transferred directly from upper peat to the water-table layer', &
         this%dom_complete_bypass_nitrogen_flux_col)
    call add_aqueous_flux('MM_DOM_PREFERENTIAL_FLOW_P', 'gP/m^2/s', &
         'DOM phosphorus transferred directly from upper peat to the water-table layer', &
         this%dom_complete_bypass_phosphorus_flux_col)
    call add_dom_budget_rate('MM_DOM_CASCADE_PROD', &
         'DOM carbon production by standard decomposition-cascade transfers', &
         this%dom_cascade_production_col)
    call add_dom_budget_rate('MM_DOM_L1_PROD', &
         'DOM carbon production by metabolic Litter-1 solubilization', &
         this%dom_litter1_production_col)
    call add_dom_budget_rate('MM_DOM_OTHER_LITTER_PROD', &
         'DOM carbon production by cellulose and lignin litter solubilization', &
         this%dom_other_litter_production_col)
    call add_dom_budget_rate('MM_DOM_SOM_PROD', &
         'DOM carbon production by SOM1 through SOM4 solubilization', &
         this%dom_som_production_col)
    call add_dom_budget_rate('MM_DOM_STD_MICROBE_RETURN', &
         'DOM carbon returned by standard bacteria and fungi turnover', &
         this%dom_standard_microbe_return_col)
    call add_dom_budget_rate('MM_DOM_GUILD_MORT_RETURN', &
         'DOM carbon returned by revised-methane microbial guild mortality', &
         this%dom_guild_mortality_return_col)
    call add_dom_budget_rate('MM_DOM_STD_MICROBE_UPTAKE', &
         'DOM carbon transferred to standard decomposition bacteria and fungi; positive loss', &
         this%dom_standard_microbe_uptake_col)
    call add_dom_budget_rate('MM_DOM_FERMENTATION', &
         'DOM carbon consumed by revised-methane fermentation to acetate; positive loss', &
         this%dom_fermentation_col)
    call add_dom_budget_rate('MM_DOM_TO_SOM', &
         'DOM carbon transferred to standard decomposition SOM pools; positive loss', &
         this%dom_to_som_col)
    call add_dom_budget_rate('MM_DOM_CASCADE_RESP', &
         'direct respiration associated with DOM donor transitions; positive loss', &
         this%dom_cascade_respiration_col)
    call add_dom_budget_rate('MM_DOM_TRANSPORT_CONV', &
         'internal aqueous DOM transport convergence excluding bottom drainage; signed', &
         this%dom_internal_transport_convergence_col)
    call add_dom_budget_rate('MM_DOM_LATERAL_TEND', &
         'DOM carbon tendency from water-flux-driven bog topounit exchange; signed', &
         this%dom_lateral_transport_tendency_col)
    call add_dom_budget_rate('MM_DOM_DRAINAGE_LOSS', &
         'lower-boundary DOM drainage assigned to the bottom layer; positive loss', &
         this%dom_drainage_loss_col)
    call add_dom_budget_rate('MM_DOM_NET_TENDENCY', &
         'net DOM carbon tendency from cascade reactions, methane reactions, and aqueous transport', &
         this%dom_net_tendency_col)
    call add_dom_budget_rate('MM_DOM_PROFILE_RESTORE', &
         'calibration-only external DOM carbon source or sink restoring the observed profile; signed', &
         this%dom_profile_restoring_col)
    call add_dom_budget_rate('MM_DOM_BUDGET_RESIDUAL', &
         'DOM net tendency minus the sum of diagnosed source, loss, and transport terms', &
         this%dom_budget_residual_col)
    call add_aqueous_flux('MM_AQUEOUS_C_EXPORT', 'gC/m^2/s', &
         'DOM plus acetate aqueous carbon export', this%aqueous_carbon_export_col)
    call add_aqueous_flux('MM_AQUEOUS_N_EXPORT', 'gN/m^2/s', &
         'DOM plus mineral aqueous nitrogen export', this%aqueous_nitrogen_export_col)
    call add_aqueous_flux('MM_AQUEOUS_P_EXPORT', 'gP/m^2/s', &
         'DOM aqueous phosphorus export', this%aqueous_phosphorus_export_col)
    call add_aqueous_flux('MM_DOM_BOTTOM_C_EXPORT', 'gC/m^2/s', &
         'DOM carbon export through the bottom boundary', this%dom_bottom_carbon_export_col)
    call add_aqueous_flux('MM_DOM_BOTTOM_N_EXPORT', 'gN/m^2/s', &
         'DOM nitrogen export through the bottom boundary', this%dom_bottom_nitrogen_export_col)
    call add_aqueous_flux('MM_DOM_BOTTOM_P_EXPORT', 'gP/m^2/s', &
         'DOM phosphorus export through the bottom boundary', this%dom_bottom_phosphorus_export_col)
    call add_aqueous_flux('MM_DOM_C_TRANSPORT_RESIDUAL', 'gC/m^2', &
         'DOM carbon aqueous-transport inventory residual per timestep', &
         this%dom_carbon_transport_residual_col)
    call add_aqueous_flux('MM_DOM_N_TRANSPORT_RESIDUAL', 'gN/m^2', &
         'DOM nitrogen aqueous-transport inventory residual per timestep', &
         this%dom_nitrogen_transport_residual_col)
    call add_aqueous_flux('MM_DOM_P_TRANSPORT_RESIDUAL', 'gP/m^2', &
         'DOM phosphorus aqueous-transport inventory residual per timestep', &
         this%dom_phosphorus_transport_residual_col)
    call add_aqueous_flux('MM_NH4_BOTTOM_EXPORT', 'gN/m^2/s', &
         'dissolved ammonium export through the bottom boundary', &
         this%mineral_nh4_export_col)
    call add_aqueous_flux('MM_NO3_BOTTOM_EXPORT', 'gN/m^2/s', &
         'nitrate export through the bottom boundary', this%mineral_no3_export_col)
    call add_aqueous_flux('MM_NH4_TRANSPORT_RESIDUAL', 'gN/m^2', &
         'ammonium aqueous-transport inventory residual per timestep', &
         this%mineral_nh4_transport_residual_col)
    call add_aqueous_flux('MM_NO3_TRANSPORT_RESIDUAL', 'gN/m^2', &
         'nitrate aqueous-transport inventory residual per timestep', &
         this%mineral_no3_transport_residual_col)
    call hist_addfld1d(fname='MM_SURFACE_CH4_FLUX', units='kgC/m^2/s', avgflag='A', &
         long_name='net revised methane CH4 carbon flux; positive to atmosphere', &
         ptr_col=this%surface_ch4_flux_col, default='inactive')
    call hist_addfld1d(fname='MM_SURFACE_CO2_FLUX', units='gC/m^2/s', avgflag='A', &
         long_name='net revised methane CO2 carbon flux; positive to atmosphere', &
         ptr_col=this%surface_co2_flux_col, default='inactive')
    call add_ch4_surface_path('MM_CH4_SURF_DIFF', &
         'surface CH4 diffusion', this%ch4_surface_diffusion_col)
    call add_ch4_surface_path('MM_CH4_SURF_DIFF_UNSAT', &
         'area-weighted unsaturated-subarea surface CH4 diffusion', &
         this%ch4_surface_diffusion_unsat_col)
    call add_ch4_surface_path('MM_CH4_SURF_DIFF_SAT', &
         'area-weighted saturated-subarea surface CH4 diffusion', &
         this%ch4_surface_diffusion_sat_col)
    call add_ch4_surface_path('MM_CH4_SURF_AERE', &
         'surface CH4 aerenchyma transport', this%ch4_surface_aerenchyma_col)
    call add_ch4_surface_path('MM_CH4_SURF_AERE_UNSAT', &
         'area-weighted unsaturated-subarea surface CH4 aerenchyma transport', &
         this%ch4_surface_aerenchyma_unsat_col)
    call add_ch4_surface_path('MM_CH4_SURF_AERE_SAT', &
         'area-weighted saturated-subarea surface CH4 aerenchyma transport', &
         this%ch4_surface_aerenchyma_sat_col)
    call add_ch4_surface_path('MM_CH4_SURF_EBUL', &
         'surface CH4 ebullition', this%ch4_surface_ebullition_col)
    call add_ch4_surface_path('MM_CH4_SURF_EBUL_UNSAT', &
         'area-weighted unsaturated-subarea surface CH4 ebullition', &
         this%ch4_surface_ebullition_unsat_col)
    call add_ch4_surface_path('MM_CH4_SURF_EBUL_SAT', &
         'area-weighted saturated-subarea surface CH4 ebullition', &
         this%ch4_surface_ebullition_sat_col)
    call hist_addfld1d(fname='MM_CH4_PROD', units='gC/m^2/s', avgflag='A', &
         long_name='gross revised methane production integrated over the soil column', &
         ptr_col=this%ch4_production_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID', units='gC/m^2/s', avgflag='A', &
         long_name='gross revised methane oxidation integrated over the soil column', &
         ptr_col=this%ch4_oxidation_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_PROD_UNSAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted gross methane production from unsaturated subarea', &
         ptr_col=this%ch4_production_unsat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_PROD_SAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted gross methane production from saturated subarea', &
         ptr_col=this%ch4_production_sat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_PROD_ACET', units='gC/m^2/s', avgflag='A', &
         long_name='gross acetoclastic methane production integrated over the soil column', &
         ptr_col=this%ch4_acetoclastic_production_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_PROD_ACET_UNSAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted acetoclastic methane production from unsaturated subarea', &
         ptr_col=this%ch4_acetoclastic_production_unsat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_PROD_ACET_SAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted acetoclastic methane production from saturated subarea', &
         ptr_col=this%ch4_acetoclastic_production_sat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_PROD_H2', units='gC/m^2/s', avgflag='A', &
         long_name='gross hydrogenotrophic methane production integrated over the soil column', &
         ptr_col=this%ch4_hydrogenotrophic_production_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_PROD_H2_UNSAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted hydrogenotrophic methane production from unsaturated subarea', &
         ptr_col=this%ch4_hydrogenotrophic_production_unsat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_PROD_H2_SAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted hydrogenotrophic methane production from saturated subarea', &
         ptr_col=this%ch4_hydrogenotrophic_production_sat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID_UNSAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted gross methane oxidation from unsaturated subarea', &
         ptr_col=this%ch4_oxidation_unsat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID_SAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted gross methane oxidation from saturated subarea', &
         ptr_col=this%ch4_oxidation_sat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID_AER', units='gC/m^2/s', avgflag='A', &
         long_name='gross aerobic methane oxidation integrated over the soil column', &
         ptr_col=this%ch4_aerobic_oxidation_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID_AER_UNSAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted aerobic methane oxidation from unsaturated subarea', &
         ptr_col=this%ch4_aerobic_oxidation_unsat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID_AER_SAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted aerobic methane oxidation from saturated subarea', &
         ptr_col=this%ch4_aerobic_oxidation_sat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID_AER_PREO2', units='gC/m^2/s', avgflag='A', &
         long_name='aerobic methane oxidation after CH4 limitation and before shared O2 limitation', &
         ptr_col=this%ch4_aerobic_oxidation_pre_o2_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID_AER_PREO2_UNSAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted pre-O2-limit aerobic methane oxidation from unsaturated subarea', &
         ptr_col=this%ch4_aerobic_oxidation_pre_o2_unsat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID_AER_PREO2_SAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted pre-O2-limit aerobic methane oxidation from saturated subarea', &
         ptr_col=this%ch4_aerobic_oxidation_pre_o2_sat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID_AOM', units='gC/m^2/s', avgflag='A', &
         long_name='gross anaerobic methane oxidation integrated over the soil column', &
         ptr_col=this%ch4_anaerobic_oxidation_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID_AOM_UNSAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted anaerobic methane oxidation from unsaturated subarea', &
         ptr_col=this%ch4_anaerobic_oxidation_unsat_col, default='inactive')
    call hist_addfld1d(fname='MM_CH4_OXID_AOM_SAT', units='gC/m^2/s', avgflag='A', &
         long_name='area-weighted anaerobic methane oxidation from saturated subarea', &
         ptr_col=this%ch4_anaerobic_oxidation_sat_col, default='inactive')
    call hist_addfld1d(fname='MM_SAT_FRACTION', units='1', avgflag='A', &
         long_name='revised methane saturated-area fraction', &
         ptr_col=this%sat_fraction_previous_col, default='inactive')

  contains
    subroutine add_state(name, units, long_name, field)
      character(len=*), intent(in) :: name, units, long_name
      real(r8), pointer, intent(inout) :: field(:,:)
      call hist_addfld_decomp(fname=name, units=units, type2d='levdcmp', &
           avgflag='A', long_name=long_name, ptr_col=field, default='inactive')
    end subroutine add_state

    subroutine add_ch4_surface_path(name, long_name, field)
      character(len=*), intent(in) :: name, long_name
      real(r8), pointer, intent(in) :: field(:)
      call hist_addfld1d(fname=name, units='gC/m^2/s', avgflag='A', &
           long_name=trim(long_name)//'; positive to atmosphere', &
           ptr_col=field, default='inactive')
    end subroutine add_ch4_surface_path

    subroutine add_aqueous_flux(name, units, long_name, field)
      character(len=*), intent(in) :: name, units, long_name
      real(r8), pointer, intent(inout) :: field(:)
      call hist_addfld1d(fname=name, units=units, avgflag='A', &
           long_name=long_name, ptr_col=field, default='inactive')
    end subroutine add_aqueous_flux

    subroutine add_dom_budget_rate(name, long_name, field)
      character(len=*), intent(in) :: name, long_name
      real(r8), pointer, intent(inout) :: field(:,:)
      call hist_addfld_decomp(fname=name, units='gC/m^3/s', type2d='levdcmp', &
           avgflag='A', long_name=long_name, ptr_col=field, default='inactive')
    end subroutine add_dom_budget_rate
  end subroutine InitHistory

  subroutine Repartition(this, bounds, num_soilc, filter_soilc, saturated_fraction)
    use elm_varpar, only : nlevdecomp
    use MicrobeGasTransportMod, only : repartitionMicrobeMethaneScalar

    class(microbe_methane_type) :: this
    type(bounds_type), intent(in) :: bounds
    integer, intent(in) :: num_soilc
    integer, intent(in) :: filter_soilc(:)
    real(r8), intent(in) :: saturated_fraction(bounds%begc:bounds%endc)
    integer :: c, fc, j
    real(r8) :: old_fraction, new_fraction

    if (.not. use_microbe_methane .or. use_legacy_ch4_with_microbe) return

    do fc = 1, num_soilc
       c = filter_soilc(fc)
       old_fraction = this%sat_fraction_previous_col(c)
       new_fraction = min(1._r8, max(0._r8, saturated_fraction(c)))
       do j = 1, nlevdecomp
          call repartition_pair(this%acetate_c_unsat_col(c,j), this%acetate_c_sat_col(c,j))
          call repartition_pair(this%acetate_methanogen_c_unsat_col(c,j), &
               this%acetate_methanogen_c_sat_col(c,j))
          call repartition_pair(this%h2_methanogen_c_unsat_col(c,j), &
               this%h2_methanogen_c_sat_col(c,j))
          call repartition_pair(this%aerobic_methanotroph_c_unsat_col(c,j), &
               this%aerobic_methanotroph_c_sat_col(c,j))
          call repartition_pair(this%anaerobic_methanotroph_c_unsat_col(c,j), &
               this%anaerobic_methanotroph_c_sat_col(c,j))
          call repartition_pair(this%conc_ch4_unsat_col(c,j), this%conc_ch4_sat_col(c,j))
          call repartition_pair(this%conc_o2_unsat_col(c,j), this%conc_o2_sat_col(c,j))
          call repartition_pair(this%conc_co2_unsat_col(c,j), this%conc_co2_sat_col(c,j))
          call repartition_pair(this%conc_h2_unsat_col(c,j), this%conc_h2_sat_col(c,j))
          if (use_c14) then
             call repartition_pair(this%c14_acetate_c_unsat_col(c,j), &
                  this%c14_acetate_c_sat_col(c,j))
             call repartition_pair(this%c14_acetate_methanogen_c_unsat_col(c,j), &
                  this%c14_acetate_methanogen_c_sat_col(c,j))
             call repartition_pair(this%c14_h2_methanogen_c_unsat_col(c,j), &
                  this%c14_h2_methanogen_c_sat_col(c,j))
             call repartition_pair(this%c14_aerobic_methanotroph_c_unsat_col(c,j), &
                  this%c14_aerobic_methanotroph_c_sat_col(c,j))
             call repartition_pair(this%c14_anaerobic_methanotroph_c_unsat_col(c,j), &
                  this%c14_anaerobic_methanotroph_c_sat_col(c,j))
             call repartition_pair(this%c14_conc_ch4_unsat_col(c,j), &
                  this%c14_conc_ch4_sat_col(c,j))
             call repartition_pair(this%c14_conc_co2_unsat_col(c,j), &
                  this%c14_conc_co2_sat_col(c,j))
          end if
       end do
       this%sat_fraction_previous_col(c) = new_fraction
    end do

  contains
    subroutine repartition_pair(unsaturated_concentration, saturated_concentration)
      real(r8), intent(inout) :: unsaturated_concentration, saturated_concentration
      real(r8) :: repartitioned_unsaturated, repartitioned_saturated

      call repartitionMicrobeMethaneScalar(old_fraction, new_fraction, &
           unsaturated_concentration, saturated_concentration, &
           repartitioned_unsaturated, repartitioned_saturated)
      unsaturated_concentration = repartitioned_unsaturated
      saturated_concentration = repartitioned_saturated
    end subroutine repartition_pair
  end subroutine Repartition

  subroutine Advance(this, bounds, num_soilc, filter_soilc, num_soilp, filter_soilp, &
       dt, atm2lnd_vars, &
       col_es, col_ws, col_wf, chemstate_vars, soilstate_vars, soilhydrology_vars, &
       ground_conductance_patch, ch4_vars, cnstate_vars, col_cs, c14_col_cs, &
       col_cf, veg_cf, col_ns, col_nf, col_ps)
    ! Mutable ELM boundary for the pure revised-methane kernels. Every update
    ! for one column is staged locally, checked, and then committed once.
    use abortutils, only : endrun
    use shr_log_mod, only : errMsg => shr_log_errMsg
    use elm_varctl, only : iulog
    use elm_varpar, only : nlevdecomp, i_dom, ndecomp_cascade_transitions
    use elm_varcon, only : denh2o, denice, tfrz, d_con_w, d_con_g, catomw, rgas, spval
    use elm_varcon, only : c14ratio
    use elm_varcon, only : c_h_inv, kh_theta, kh_tbase
    use ColumnType, only : col_pp
    use TopounitType, only : top_pp
    use ColumnDataType, only : column_energy_state, column_water_state, column_water_flux
    use ColumnDataType, only : column_carbon_state, column_carbon_flux
    use ColumnDataType, only : column_nitrogen_state, column_nitrogen_flux
    use ColumnDataType, only : column_phosphorus_state
    use CNStateType, only : cnstate_type
    use VegetationType, only : veg_pp
    use VegetationDataType, only : vegetation_carbon_flux
    use pftvarcon, only : noveg
    use atm2lndType, only : atm2lnd_type
    use ChemStateType, only : chemstate_type
    use SoilStateType, only : soilstate_type
    use SoilHydrologyType, only : soilhydrology_type
    use CH4Mod, only : ch4_type, CH4ParamsInst
    use SharedParamsMod, only : ParamsShareInst
    use subgridAveMod, only : p2c
    use MicrobeDecompMod, only : MicrobeDecompParamsInst
    use CNDecompCascadeConType, only : decomp_cascade_con
    use MicrobeMethaneParamsMod, only : MicrobeMethaneParamsInst
    use MicrobeMethaneReactionMod, only : microbe_methane_reaction_state_type
    use MicrobeMethaneReactionMod, only : microbe_methane_reaction_environment_type
    use MicrobeMethaneStateUpdateMod, only : microbe_methane_reaction_transaction_type
    use MicrobeMethaneStateUpdateMod, only : advanceMicrobeMethaneReactionLayer
    use MicrobeMethaneStateUpdateMod, only : advanceMicrobeMethaneAcetateTransport
    use MicrobeMethaneStateUpdateMod, only : advanceMicrobeMethaneDOMRelaxation
    use MicrobeMethaneStateUpdateMod, only : advanceMicrobeMethaneDOMProfileRestoration
    use MicrobeMethaneStateUpdateMod, only : advanceMicrobeMethaneTracerRelaxation
    use MicrobeMethaneStateUpdateMod, only : advanceMicrobeAqueousTracerTransport
    use MicrobeMethaneStateUpdateMod, only : advanceMicrobeLateralAqueousTracer
    use MicrobeMethaneStateUpdateMod, only : advanceMicrobeDOMCompleteBypass
    use MicrobeMethaneStateUpdateMod, only : advanceMicrobeMethaneGasTransport
    use MicrobeMethaneStateUpdateMod, only : microbeMethaneColumnAdditionalCarbon
    use MicrobeMethaneStateUpdateMod, only : microbeMethaneSurfaceCarbonFlux
    use MicrobeMethaneStateUpdateMod, only : microbeMethaneCH4SurfaceFluxKgC
    use MicrobeMethaneStateUpdateMod, only : microbeMethaneCO2Correction
    use MicrobeMethaneIsotopeMod, only : advanceMicrobeMethaneCarbonTracerReactionLayer
    use MicrobeMethaneIsotopeMod, only : advanceMicrobeMethaneCarbonTracerGasTransport
    use C14DecayMod, only : C14DecayFactor
    use timeInfoMod, only : dayspyr_mod
    use MicrobeGasTransportMod, only : repartitionMicrobeMethaneScalar
    use MicrobeGasTransportMod, only : microbeMethaneEffectiveAqueousDiffusivity
    use MicrobeGasTransportMod, only : computeMicrobeTopounitLateralDiffusion
    use MicrobeGasTransportMod, only : microbe_gas_ch4, microbe_gas_o2
    use MicrobeGasTransportMod, only : microbe_gas_co2, microbe_gas_h2
    use MicrobeGasTransportMod, only : microbe_gas_count
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

    class(microbe_methane_type) :: this
    type(bounds_type), intent(in) :: bounds
    integer, intent(in) :: num_soilc
    integer, intent(in) :: filter_soilc(:)
    integer, intent(in) :: num_soilp
    integer, intent(in) :: filter_soilp(:)
    real(r8), intent(in) :: dt
    type(atm2lnd_type), intent(in) :: atm2lnd_vars
    type(column_energy_state), intent(in) :: col_es
    type(column_water_state), intent(in) :: col_ws
    type(column_water_flux), intent(in) :: col_wf
    type(chemstate_type), intent(in) :: chemstate_vars
    type(soilstate_type), intent(in) :: soilstate_vars
    type(soilhydrology_type), intent(in) :: soilhydrology_vars
    real(r8), intent(in) :: ground_conductance_patch(bounds%begp:)
    type(ch4_type), intent(inout) :: ch4_vars
    type(cnstate_type), intent(in) :: cnstate_vars
    type(column_carbon_state), intent(inout) :: col_cs
    type(column_carbon_state), intent(inout) :: c14_col_cs
    type(column_carbon_flux), intent(in) :: col_cf
    type(vegetation_carbon_flux), intent(in) :: veg_cf
    type(column_nitrogen_state), intent(inout) :: col_ns
    type(column_nitrogen_flux), intent(in) :: col_nf
    type(column_phosphorus_state), intent(inout) :: col_ps

    type(microbe_methane_reaction_state_type) :: unsaturated_state(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: saturated_state(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: unsaturated_work(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: saturated_work(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: unsaturated_candidate(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: saturated_candidate(nlevdecomp)
    type(microbe_methane_reaction_environment_type) :: unsaturated_environment
    type(microbe_methane_reaction_environment_type) :: saturated_environment
    type(microbe_methane_reaction_transaction_type) :: reaction(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: c14_unsaturated_state(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: c14_saturated_state(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: c14_unsaturated_work(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: c14_saturated_work(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: c14_unsaturated_candidate(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: c14_saturated_candidate(nlevdecomp)
    real(r8) :: dom_c(nlevdecomp), dom_n(nlevdecomp), dom_p(nlevdecomp)
    real(r8) :: c14_dom_c(nlevdecomp), updated_c14_dom_c(nlevdecomp)
    real(r8) :: c14_reaction_residual(nlevdecomp)
    real(r8) :: c14_dummy_n(nlevdecomp), c14_dummy_p(nlevdecomp)
    real(r8) :: updated_c14_dummy_n(nlevdecomp), updated_c14_dummy_p(nlevdecomp)
    real(r8) :: c14_transport_tendency(nlevdecomp)
    real(r8) :: c14_solute_advective_flux(0:nlevdecomp)
    real(r8) :: c14_solute_diffusive_flux(0:nlevdecomp)
    real(r8) :: c14_acetate_concentration(nlevdecomp)
    real(r8) :: updated_c14_acetate(nlevdecomp)
    real(r8) :: updated_dom_c(nlevdecomp), updated_dom_n(nlevdecomp)
    real(r8) :: updated_dom_p(nlevdecomp), dom_relaxation_rate(nlevdecomp)
    real(r8) :: target_dom_c(nlevdecomp), dom_profile_restoring_rate(nlevdecomp)
    real(r8) :: liquid_fraction(nlevdecomp), porosity(nlevdecomp)
    real(r8) :: water_flux(0:nlevdecomp)
    real(r8) :: mineral_n_water_flux(0:nlevdecomp)
    real(r8) :: dom_diffusion_conductivity(nlevdecomp)
    real(r8) :: acetate_diffusion_conductivity(nlevdecomp)
    real(r8) :: nh4_diffusion_conductivity(nlevdecomp)
    real(r8) :: no3_diffusion_conductivity(nlevdecomp)
    real(r8) :: solute_advective_flux(0:nlevdecomp)
    real(r8) :: solute_diffusive_flux(0:nlevdecomp)
    real(r8) :: solute_tendency(nlevdecomp)
    real(r8) :: dom_transport_tendency(nlevdecomp)
    real(r8) :: dom_complete_bypass_tendency(nlevdecomp)
    real(r8) :: acetate_concentration(nlevdecomp), updated_acetate(nlevdecomp)
    real(r8) :: dom_mobile_fraction(nlevdecomp), acetate_mobile_fraction(nlevdecomp)
    real(r8) :: mineral_n(nlevdecomp), mineral_no3(nlevdecomp)
    real(r8) :: updated_mineral_n(nlevdecomp), updated_mineral_no3(nlevdecomp)
    real(r8) :: mineral_nh4_mobile_fraction(nlevdecomp)
    real(r8) :: mineral_no3_mobile_fraction(nlevdecomp), mineral_p(nlevdecomp)
    real(r8) :: layer_thickness(nlevdecomp), layer_depth(nlevdecomp)
    real(r8) :: unsaturated_diffusivity(nlevdecomp,microbe_gas_count)
    real(r8) :: saturated_diffusivity(nlevdecomp,microbe_gas_count)
    real(r8) :: unsaturated_transport_capacity(nlevdecomp,microbe_gas_count)
    real(r8) :: saturated_transport_capacity(nlevdecomp,microbe_gas_count)
    real(r8) :: unsaturated_acetate_diffusivity(nlevdecomp)
    real(r8) :: saturated_acetate_diffusivity(nlevdecomp)
    real(r8) :: surface_equilibrium(microbe_gas_count)
    real(r8) :: aerenchyma_equilibrium(nlevdecomp,microbe_gas_count)
    real(r8) :: aerenchyma_exchange_rate(nlevdecomp,microbe_gas_count)
    real(r8) :: aerenchyma_minimum_emission(nlevdecomp,microbe_gas_count)
    real(r8) :: unsaturated_surface_conductance(microbe_gas_count)
    real(r8) :: saturated_surface_conductance(microbe_gas_count)
    real(r8) :: ch4_ebullition_threshold(nlevdecomp)
    real(r8) :: unsaturated_ebullition_activation(nlevdecomp)
    real(r8) :: saturated_ebullition_activation(nlevdecomp)
    real(r8) :: interface_flux(0:nlevdecomp,microbe_gas_count)
    real(r8) :: c14_interface_flux(0:nlevdecomp,microbe_gas_count)
    real(r8) :: aerenchyma_flux(nlevdecomp,microbe_gas_count)
    real(r8) :: c14_aerenchyma_flux(nlevdecomp,microbe_gas_count)
    real(r8) :: ch4_ebullition_loss(nlevdecomp)
    real(r8) :: c14_ch4_ebullition_loss(nlevdecomp)
    real(r8) :: unsaturated_surface_diffusive_flux(microbe_gas_count)
    real(r8) :: unsaturated_surface_aerenchyma_flux(microbe_gas_count)
    real(r8) :: unsaturated_surface_flux(microbe_gas_count)
    real(r8) :: saturated_surface_flux(microbe_gas_count)
    real(r8) :: unsaturated_surface_ebullition_flux
    real(r8) :: acetate_interface_flux(0:nlevdecomp)
    real(r8) :: acetate_tendency(nlevdecomp)
    real(r8) :: ground_conductance_col(bounds%begc:bounds%endc)
    real(r8) :: atmospheric_c14_ratio_col(bounds%begc:bounds%endc)
    real(r8) :: root_fraction_col(bounds%begc:bounds%endc,1:nlevdecomp)
    real(r8) :: root_respiration_col_vr(bounds%begc:bounds%endc,1:nlevdecomp)
    real(r8) :: partial_pressure(microbe_gas_count)
    real(r8) :: c14_surface_equilibrium(microbe_gas_count)
    real(r8) :: c14_surface_flux(microbe_gas_count)
    real(r8) :: c14_unsaturated_surface_flux(microbe_gas_count)
    real(r8) :: c14_saturated_surface_flux(microbe_gas_count)
    real(r8) :: liquid_saturation, thawed_fraction, moisture_scalar
    real(r8) :: saturation_scalar, fraction, old_fraction, depth_scale
    real(r8) :: plant_transport_activity
    real(r8) :: unsaturated_area_saturated_fraction
    real(r8) :: bulk_surface_flux(microbe_gas_count)
    real(r8) :: saturated_surface_diffusive_flux(microbe_gas_count)
    real(r8) :: saturated_surface_aerenchyma_flux(microbe_gas_count)
    real(r8) :: saturated_surface_ebullition_flux
    real(r8) :: c14_unsaturated_gas_residual, c14_saturated_gas_residual
    real(r8) :: unsaturated_gas_residual, saturated_gas_residual
    real(r8) :: unsaturated_acetate_residual, saturated_acetate_residual
    real(r8) :: c14_unsaturated_acetate_residual, c14_saturated_acetate_residual
    real(r8) :: c14_dom_transport_residual, c14_dom_export
    real(r8) :: c14_complete_bypass_flux, c14_complete_bypass_residual
    real(r8) :: c14_dummy_flux_n, c14_dummy_flux_p
    real(r8) :: c14_dummy_residual_n, c14_dummy_residual_p
    real(r8) :: dom_carbon_residual, dom_nitrogen_residual, dom_phosphorus_residual
    real(r8) :: dom_carbon_export, dom_nitrogen_export, dom_phosphorus_export
    real(r8) :: mineral_nh4_export, mineral_no3_export
    real(r8) :: mineral_nh4_residual, mineral_no3_residual
    real(r8) :: dom_complete_bypass_carbon_flux
    real(r8) :: dom_complete_bypass_nitrogen_flux
    real(r8) :: dom_complete_bypass_phosphorus_flux
    real(r8) :: dom_complete_bypass_carbon_residual
    real(r8) :: dom_complete_bypass_nitrogen_residual
    real(r8) :: dom_complete_bypass_phosphorus_residual
    real(r8) :: unsaturated_acetate_export, saturated_acetate_export
    real(r8) :: aqueous_temperature_scalar, relative_liquid_saturation
    real(r8) :: saturated_macrodispersion_scalar
    real(r8) :: c14_decay_factor
    logical :: column_valid
    logical :: unsaturated_acetate_valid, saturated_acetate_valid
    logical :: unsaturated_gas_valid, saturated_gas_valid
    logical :: dom_relaxation_valid
    logical :: dom_profile_restoration_valid
    logical :: dom_carbon_transport_valid, dom_nitrogen_transport_valid
    logical :: dom_phosphorus_transport_valid
    logical :: mineral_nh4_transport_valid, mineral_no3_transport_valid
    logical :: dom_complete_bypass_valid
    logical :: c14_reaction_valid(nlevdecomp)
    logical :: c14_dom_transport_valid, c14_complete_bypass_valid
    logical :: c14_unsaturated_acetate_valid, c14_saturated_acetate_valid
    logical :: c14_unsaturated_gas_valid, c14_saturated_gas_valid
    logical :: aerenchyma_allows_influx(microbe_gas_count)
    integer :: c, donor_pool, fc, fp, g, gas, j, p, receiver_pool, transition
    character(len=512) :: message

    if (.not. use_microbe_methane .or. use_legacy_ch4_with_microbe) return
    if (dt <= 0._r8) then
       call endrun(msg=' ERROR: revised methane adapter requires a positive timestep'//&
            errMsg(__FILE__, __LINE__))
    end if
    if (use_c14 .and. use_microbe_observed_dom_calibration) then
       call endrun(msg=' ERROR: C14 revised methane does not yet define the isotope signature '//&
            'of the imposed observed-DOM calibration source'//errMsg(__FILE__, __LINE__))
    end if

    this%surface_carbon_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%lateral_carbon_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%lateral_nitrogen_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%lateral_phosphorus_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%lateral_dom_c_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%lateral_acetate_c_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%lateral_dom_n_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%lateral_nh4_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%lateral_no3_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%lateral_dom_p_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%lateral_solution_p_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%dom_advective_flux_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_porewater_c_col(bounds%begc:bounds%endc,:) = 0._r8
    this%ch4_porewater_col(bounds%begc:bounds%endc,:) = 0._r8
    this%ch4_porewater_unsat_col(bounds%begc:bounds%endc,:) = 0._r8
    this%ch4_porewater_sat_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_diffusive_flux_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_macrodispersion_scalar_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_diffusion_conductivity_col(bounds%begc:bounds%endc,:) = 0._r8
    this%mineral_nh4_porewater_col(bounds%begc:bounds%endc,:) = 0._r8
    this%mineral_no3_porewater_col(bounds%begc:bounds%endc,:) = 0._r8
    this%mineral_nh4_mobile_fraction_col(bounds%begc:bounds%endc,:) = 0._r8
    this%mineral_nh4_advective_flux_col(bounds%begc:bounds%endc,:) = 0._r8
    this%mineral_nh4_diffusive_flux_col(bounds%begc:bounds%endc,:) = 0._r8
    this%mineral_no3_advective_flux_col(bounds%begc:bounds%endc,:) = 0._r8
    this%mineral_no3_diffusive_flux_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_complete_bypass_tendency_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_complete_bypass_carbon_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%dom_complete_bypass_nitrogen_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%dom_complete_bypass_phosphorus_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%dom_cascade_production_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_litter1_production_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_other_litter_production_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_som_production_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_standard_microbe_return_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_guild_mortality_return_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_standard_microbe_uptake_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_fermentation_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_to_som_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_cascade_respiration_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_internal_transport_convergence_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_lateral_transport_tendency_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_drainage_loss_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_net_tendency_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_profile_restoring_col(bounds%begc:bounds%endc,:) = 0._r8
    this%dom_budget_residual_col(bounds%begc:bounds%endc,:) = 0._r8
    this%aqueous_carbon_export_col(bounds%begc:bounds%endc) = 0._r8
    this%aqueous_nitrogen_export_col(bounds%begc:bounds%endc) = 0._r8
    this%aqueous_phosphorus_export_col(bounds%begc:bounds%endc) = 0._r8
    this%dom_bottom_carbon_export_col(bounds%begc:bounds%endc) = 0._r8
    this%dom_bottom_nitrogen_export_col(bounds%begc:bounds%endc) = 0._r8
    this%dom_bottom_phosphorus_export_col(bounds%begc:bounds%endc) = 0._r8
    this%dom_carbon_transport_residual_col(bounds%begc:bounds%endc) = 0._r8
    this%dom_nitrogen_transport_residual_col(bounds%begc:bounds%endc) = 0._r8
    this%dom_phosphorus_transport_residual_col(bounds%begc:bounds%endc) = 0._r8
    this%mineral_nh4_export_col(bounds%begc:bounds%endc) = 0._r8
    this%mineral_no3_export_col(bounds%begc:bounds%endc) = 0._r8
    this%mineral_nh4_transport_residual_col(bounds%begc:bounds%endc) = 0._r8
    this%mineral_no3_transport_residual_col(bounds%begc:bounds%endc) = 0._r8
    this%surface_ch4_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%surface_co2_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%c14_surface_ch4_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%c14_surface_co2_flux_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_surface_diffusion_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_surface_diffusion_unsat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_surface_diffusion_sat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_surface_aerenchyma_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_surface_aerenchyma_unsat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_surface_aerenchyma_sat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_surface_ebullition_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_surface_ebullition_unsat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_surface_ebullition_sat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_production_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_oxidation_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_production_unsat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_production_sat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_acetoclastic_production_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_acetoclastic_production_unsat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_acetoclastic_production_sat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_hydrogenotrophic_production_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_hydrogenotrophic_production_unsat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_hydrogenotrophic_production_sat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_oxidation_unsat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_oxidation_sat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_aerobic_oxidation_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_aerobic_oxidation_unsat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_aerobic_oxidation_sat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_aerobic_oxidation_pre_o2_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_aerobic_oxidation_pre_o2_unsat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_aerobic_oxidation_pre_o2_sat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_anaerobic_oxidation_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_anaerobic_oxidation_unsat_col(bounds%begc:bounds%endc) = 0._r8
    this%ch4_anaerobic_oxidation_sat_col(bounds%begc:bounds%endc) = 0._r8

    call p2c(bounds, num_soilc, filter_soilc, &
         ground_conductance_patch(bounds%begp:bounds%endp), &
         ground_conductance_col(bounds%begc:bounds%endc))
    if (use_c14) then
       call p2c(bounds, num_soilc, filter_soilc, &
            cnstate_vars%rc14_atm_patch(bounds%begp:bounds%endp), &
            atmospheric_c14_ratio_col(bounds%begc:bounds%endc))
    end if
    ! Legacy CH4 computes this column average inside its solver. Revised mode
    ! bypasses that solver, so it must establish its own plant-transport
    ! input directly from the authoritative patch root profile.
    call p2c(bounds, nlevdecomp, &
         soilstate_vars%rootfr_patch(bounds%begp:bounds%endp,1:nlevdecomp), &
         root_fraction_col(bounds%begc:bounds%endc,1:nlevdecomp), 0)

    ! CH4Mod normally constructs this profile inside ch4_prod. Revised mode
    ! bypasses that routine, so col_cf%rr_vr remains at its initialization
    ! fill value. Reproduce the legacy patch-to-column weighting here from
    ! the authoritative root respiration flux and root profile.
    root_respiration_col_vr = 0._r8
    do fp = 1, num_soilp
       p = filter_soilp(fp)
       c = veg_pp%column(p)
       if (.not. col_pp%is_fates(c)) then
          if (veg_pp%wtcol(p) > 0._r8 .and. veg_pp%itype(p) /= noveg) then
             do j = 1, nlevdecomp
                root_respiration_col_vr(c,j) = root_respiration_col_vr(c,j) + &
                     veg_cf%rr(p) * soilstate_vars%rootfr_patch(p,j) * veg_pp%wtcol(p)
             end do
          end if
       end if
    end do

    do fc = 1, num_soilc
       c = filter_soilc(fc)
       g = col_pp%gridcell(c)
       ! Preserve the original CLM-Microbe seasonal/productivity limitation
       ! on plant-mediated gas transport.  Instantaneous root respiration is
       ! used as a proxy for active root/plant conductance and is normalized
       ! by the column annual NPP accumulator.  Without this factor, every
       ! thawed root in the column acts as a full-strength atmospheric O2
       ! conduit, including during dormant periods.
       plant_transport_activity = 0._r8
       if (ieee_is_finite(col_cf%rr(c)) .and. &
            ieee_is_finite(col_cf%annsum_npp(c)) .and. &
            col_cf%annsum_npp(c) > 0._r8) then
          plant_transport_activity = min(1._r8, &
               max(1.e-9_r8, col_cf%rr(c)) * 1.e6_r8 / &
               max(col_cf%annsum_npp(c), 0.01_r8))
       end if
       fraction = clampUnitInterval(max(soilhydrology_vars%fsat_col(c), &
            col_ws%frac_h2osfc(c)))
       if (use_clm_microbe_humhol_saturation) fraction = 0.99_r8
       old_fraction = clampUnitInterval(this%sat_fraction_previous_col(c))
       ! ELM hydrology reports interface water flux in mm s-1, positive
       ! downward. Convert once to the m s-1 required by solute transport.
       ! The top value is the net soil-water boundary and can be negative
       ! when ground evaporation exceeds infiltration. Dissolved organic
       ! matter must not leave with water vapor, so only the downward clean-
       ! water infiltration component is admitted here. A future surface-
       ! water/runoff solute pathway must use an explicit aqueous surface pool.
       if (use_microbe_aqueous_transport) then
          if (any(.not. ieee_is_finite(col_wf%qflx_adv(c,0:nlevdecomp))) .or. &
               any(abs(col_wf%qflx_adv(c,0:nlevdecomp)) >= 0.5_r8 * spval)) then
             write(message,'(a,i0)') &
                  ' ERROR: invalid or uninitialized aqueous-transport water flux for column ', c
             call endrun(msg=trim(message)//errMsg(__FILE__, __LINE__))
          end if
       end if
       water_flux = 1.e-3_r8 * col_wf%qflx_adv(c,0:nlevdecomp)
       water_flux(0) = max(0._r8, water_flux(0))
       ! Experimental unresolved mineral-N mass-flow sensitivity. Scaling the
       ! advecting velocity only for mineral N preserves tracer conservation
       ! while leaving hydrology and all other aqueous tracers unchanged.
       mineral_n_water_flux = water_flux * &
            MicrobeMethaneParamsInst%aqueous_mineral_n_advection_multiplier

       partial_pressure(microbe_gas_ch4) = atmosphericPartialPressure( &
            atm2lnd_vars%forc_pch4_grc(g), atm2lnd_vars%forc_pbot_downscaled_col(c), &
            MicrobeMethaneParamsInst%atmospheric_ch4_mixing_ratio)
       partial_pressure(microbe_gas_o2) = atmosphericPartialPressure( &
            atm2lnd_vars%forc_po2_grc(g), atm2lnd_vars%forc_pbot_downscaled_col(c), &
            MicrobeMethaneParamsInst%atmospheric_o2_mixing_ratio)
       partial_pressure(microbe_gas_co2) = atmosphericPartialPressure( &
            atm2lnd_vars%forc_pco2_grc(g), atm2lnd_vars%forc_pbot_downscaled_col(c), &
            MicrobeMethaneParamsInst%atmospheric_co2_mixing_ratio)
       partial_pressure(microbe_gas_h2) = atmosphericPartialPressure(0._r8, &
            atm2lnd_vars%forc_pbot_downscaled_col(c), &
            MicrobeMethaneParamsInst%atmospheric_h2_mixing_ratio)
       if (any(.not. ieee_is_finite(partial_pressure)) .or. &
            any(partial_pressure < 0._r8)) then
          write(message,'(a,i0)') ' ERROR: invalid revised methane atmospheric boundary for column ', c
          call endrun(msg=trim(message)//errMsg(__FILE__, __LINE__))
       end if

       ! CH4 and H2 plant transport are one-way emission pathways. Their
       ! thresholds must not replace the atmospheric Henry-law equilibrium or
       ! create an artificial atmospheric source when soil concentrations are low.
       aerenchyma_minimum_emission = 0._r8
       aerenchyma_minimum_emission(:,microbe_gas_ch4) = &
            1.e-3_r8 * MicrobeMethaneParamsInst%ch4_transport_threshold
       aerenchyma_minimum_emission(:,microbe_gas_h2) = &
            1.e-3_r8 * MicrobeMethaneParamsInst%h2_plant_transport_threshold
       aerenchyma_allows_influx = .true.
       aerenchyma_allows_influx(microbe_gas_ch4) = .false.
       aerenchyma_allows_influx(microbe_gas_h2) = .false.

       call gatherColumnState(c, unsaturated_state, saturated_state)
       call repartitionColumnState(old_fraction, fraction, unsaturated_state, saturated_state)
       unsaturated_work = unsaturated_state
       saturated_work = saturated_state
       c14_unsaturated_surface_flux = 0._r8
       c14_saturated_surface_flux = 0._r8
       if (use_c14) then
          call gatherC14ColumnState(c, c14_unsaturated_state, c14_saturated_state)
          call repartitionColumnState(old_fraction, fraction, c14_unsaturated_state, &
               c14_saturated_state)
          ! C14Decay has already decayed ELM's standard pools at this point in
          ! the driver. Apply the same physical Libby decay to the old
          ! revised-methane inventory before routing this step's reactions.
          ! Newly formed products therefore enter after decay, matching the
          ! existing ELM operator order. Explicit methane pools and guilds
          ! have no defensible AD-spinup cascade factor.
          c14_decay_factor = C14DecayFactor(dt, dayspyr_mod)
          call scaleC14ColumnState(c14_unsaturated_state, c14_decay_factor)
          call scaleC14ColumnState(c14_saturated_state, c14_decay_factor)
          c14_unsaturated_work = c14_unsaturated_state
          c14_saturated_work = c14_saturated_state
       end if
       column_valid = .true.

       do j = 1, nlevdecomp
          layer_thickness(j) = col_pp%dz(c,j)
          layer_depth(j) = col_pp%z(c,j)
          dom_c(j) = col_cs%decomp_cpools_vr(c,j,i_dom)
          if (use_c14) c14_dom_c(j) = c14_col_cs%decomp_cpools_vr(c,j,i_dom)
          dom_n(j) = col_ns%decomp_npools_vr(c,j,i_dom)
          dom_p(j) = col_ps%decomp_ppools_vr(c,j,i_dom)
          ! The standard cascade has already updated the authoritative DOM
          ! state by this point. Reconstruct its gross source and loss rates
          ! from the exact transition fluxes used by CarbonStateUpdate1.
          this%dom_net_tendency_col(c,j) = &
               col_cf%decomp_cpools_sourcesink(c,j,i_dom) / dt
          do transition = 1, ndecomp_cascade_transitions
             donor_pool = decomp_cascade_con%cascade_donor_pool(transition)
             receiver_pool = decomp_cascade_con%cascade_receiver_pool(transition)
             if (receiver_pool == i_dom) then
                this%dom_cascade_production_col(c,j) = &
                     this%dom_cascade_production_col(c,j) + &
                     col_cf%decomp_cascade_ctransfer_vr(c,j,transition)
                select case (trim(decomp_cascade_con%cascade_step_name(transition)))
                case ('L1DOM')
                   this%dom_litter1_production_col(c,j) = &
                        this%dom_litter1_production_col(c,j) + &
                        col_cf%decomp_cascade_ctransfer_vr(c,j,transition)
                case ('L2DOM', 'L3DOM', 'MLDOM')
                   this%dom_other_litter_production_col(c,j) = &
                        this%dom_other_litter_production_col(c,j) + &
                        col_cf%decomp_cascade_ctransfer_vr(c,j,transition)
                case ('S1DOM', 'S2DOM', 'S3DOM', 'S4DOM')
                   this%dom_som_production_col(c,j) = &
                        this%dom_som_production_col(c,j) + &
                        col_cf%decomp_cascade_ctransfer_vr(c,j,transition)
                case ('BDOM', 'FDOM')
                   this%dom_standard_microbe_return_col(c,j) = &
                        this%dom_standard_microbe_return_col(c,j) + &
                        col_cf%decomp_cascade_ctransfer_vr(c,j,transition)
                end select
             end if
             if (donor_pool == i_dom) then
                this%dom_cascade_respiration_col(c,j) = &
                     this%dom_cascade_respiration_col(c,j) + &
                     col_cf%decomp_cascade_hr_vr(c,j,transition)
                if (receiver_pool > 0) then
                   if (decomp_cascade_con%is_microbial_biomass(receiver_pool)) then
                      this%dom_standard_microbe_uptake_col(c,j) = &
                           this%dom_standard_microbe_uptake_col(c,j) + &
                           col_cf%decomp_cascade_ctransfer_vr(c,j,transition)
                   else if (decomp_cascade_con%is_soil(receiver_pool)) then
                      this%dom_to_som_col(c,j) = this%dom_to_som_col(c,j) + &
                           col_cf%decomp_cascade_ctransfer_vr(c,j,transition)
                   end if
                end if
             end if
          end do
          mineral_n(j) = col_ns%smin_nh4_vr(c,j)
          mineral_no3(j) = col_ns%smin_no3_vr(c,j)
          mineral_p(j) = col_ps%solutionp_vr(c,j)

          liquid_saturation = layerLiquidSaturation(c, j)
          unsaturated_area_saturated_fraction = layerSaturatedThicknessFraction(c, j)
          this%unsat_wt_saturated_fraction_col(c,j) = &
               unsaturated_area_saturated_fraction
          thawed_fraction = layerThawedFraction(c, j)
          liquid_fraction(j) = max(0._r8, col_ws%h2osoi_liq(c,j)) / &
               (denh2o * max(layer_thickness(j), tiny(1._r8)))
          porosity(j) = max(soilstate_vars%watsat_col(c,j), tiny(1._r8))
          relative_liquid_saturation = clampUnitInterval(liquid_fraction(j) / porosity(j))
          if (MicrobeMethaneParamsInst%aqueous_dom_mobile_saturation_exponent > 0._r8) then
             dom_mobile_fraction(j) = &
                  MicrobeMethaneParamsInst%aqueous_dom_mobile_fraction * &
                  relative_liquid_saturation ** &
                  MicrobeMethaneParamsInst%aqueous_dom_mobile_saturation_exponent
          else
             ! Exponent zero exactly preserves the existing constant-mobile-
             ! fraction behavior without relying on the 0**0 convention.
             dom_mobile_fraction(j) = MicrobeMethaneParamsInst%aqueous_dom_mobile_fraction
          end if
          acetate_mobile_fraction(j) = &
               MicrobeMethaneParamsInst%aqueous_acetate_mobile_fraction
          ! Linear equilibrium partitioning of the authoritative total NH4
          ! pool: C_total = (theta + rho_b*Kd) C_aq. The existing transport
          ! operator expects the mobile fraction of total bulk concentration,
          ! so f_aq = theta/(theta + rho_b*Kd). NO3 is treated as fully mobile.
          mineral_nh4_mobile_fraction(j) = liquid_fraction(j) / &
               max(liquid_fraction(j) + max(0._r8, soilstate_vars%bd_col(c,j)) * &
               MicrobeMethaneParamsInst%aqueous_nh4_partition_coefficient, &
               tiny(1._r8))
          mineral_no3_mobile_fraction(j) = 1._r8
          aqueous_temperature_scalar = &
               (max(col_es%t_soisno(c,j), tiny(1._r8)) / &
               MicrobeMethaneParamsInst%aqueous_diffusion_t_ref) ** &
               MicrobeMethaneParamsInst%aqueous_diffusion_temperature_exponent
          if (use_microbe_zwt_macrodispersion) then
             saturated_macrodispersion_scalar = &
                  layerSaturatedThicknessFraction(c, j)
          else if (MicrobeMethaneParamsInst%saturation_reaction_threshold < 1._r8) then
             saturated_macrodispersion_scalar = clampUnitInterval( &
                  (relative_liquid_saturation - &
                  MicrobeMethaneParamsInst%saturation_reaction_threshold) / &
                  (1._r8 - MicrobeMethaneParamsInst%saturation_reaction_threshold))
          else if (relative_liquid_saturation >= 1._r8) then
             saturated_macrodispersion_scalar = 1._r8
          else
             saturated_macrodispersion_scalar = 0._r8
          end if
          ! These are theta*D_eff [m2 s-1], the conductivity multiplying
          ! a porewater concentration gradient. Mechanical dispersion uses
          ! alpha*abs(q). By default, the DOM-only macrodispersion term ramps
          ! from zero at the reaction saturation threshold to its full value at
          ! complete liquid saturation. The optional ZWT mapping instead uses
          ! the geometric fraction of each layer below the connected water
          ! table. Harmonic face conductance combines adjacent layer values.
          ! Liquid volume and thawed fraction suppress both mappings as water
          ! freezes or disappears.
          dom_diffusion_conductivity(j) = thawed_fraction * &
               (liquid_fraction(j) * &
               MicrobeMethaneParamsInst%aqueous_dom_molecular_diffusivity * &
               relative_liquid_saturation ** &
               MicrobeMethaneParamsInst%aqueous_solute_tortuosity_exponent * &
               aqueous_temperature_scalar + &
               MicrobeMethaneParamsInst%aqueous_solute_dispersivity * &
               0.5_r8 * (abs(water_flux(j-1)) + abs(water_flux(j))))
          ! Keep the default-zero path algebraically identical to the original
          ! operator so enabling the parameter in a standard file is BFB when
          ! the new process is not requested.
          if (MicrobeMethaneParamsInst%aqueous_dom_saturated_macrodispersion > 0._r8) then
             dom_diffusion_conductivity(j) = dom_diffusion_conductivity(j) + &
                  thawed_fraction * liquid_fraction(j) * &
                  MicrobeMethaneParamsInst%aqueous_dom_saturated_macrodispersion * &
                  saturated_macrodispersion_scalar
          end if
          this%dom_macrodispersion_scalar_col(c,j) = saturated_macrodispersion_scalar
          this%dom_diffusion_conductivity_col(c,j) = dom_diffusion_conductivity(j)
          acetate_diffusion_conductivity(j) = thawed_fraction * &
               (liquid_fraction(j) * &
               MicrobeMethaneParamsInst%aqueous_acetate_molecular_diffusivity * &
               relative_liquid_saturation ** &
               MicrobeMethaneParamsInst%aqueous_solute_tortuosity_exponent * &
               aqueous_temperature_scalar + &
               MicrobeMethaneParamsInst%aqueous_solute_dispersivity * &
               0.5_r8 * (abs(water_flux(j-1)) + abs(water_flux(j))))
          if (MicrobeMethaneParamsInst%aqueous_dom_saturated_macrodispersion > 0._r8) then
             acetate_diffusion_conductivity(j) = acetate_diffusion_conductivity(j) + &
                  thawed_fraction * liquid_fraction(j) * &
                  MicrobeMethaneParamsInst%aqueous_dom_saturated_macrodispersion * &
                  saturated_macrodispersion_scalar
          end if
          nh4_diffusion_conductivity(j) = thawed_fraction * &
               (liquid_fraction(j) * &
               MicrobeMethaneParamsInst%aqueous_nh4_molecular_diffusivity * &
               relative_liquid_saturation ** &
               MicrobeMethaneParamsInst%aqueous_solute_tortuosity_exponent * &
               aqueous_temperature_scalar + &
               MicrobeMethaneParamsInst%aqueous_solute_dispersivity * &
               0.5_r8 * (abs(water_flux(j-1)) + abs(water_flux(j))))
          no3_diffusion_conductivity(j) = thawed_fraction * &
               (liquid_fraction(j) * &
               MicrobeMethaneParamsInst%aqueous_no3_molecular_diffusivity * &
               relative_liquid_saturation ** &
               MicrobeMethaneParamsInst%aqueous_solute_tortuosity_exponent * &
               aqueous_temperature_scalar + &
               MicrobeMethaneParamsInst%aqueous_solute_dispersivity * &
               0.5_r8 * (abs(water_flux(j-1)) + abs(water_flux(j))))
          ! The saturated coefficient represents water-path mixing rather than
          ! a DOM-specific reaction and is therefore shared by acetate and dissolved N.
          if (MicrobeMethaneParamsInst%aqueous_dom_saturated_macrodispersion > 0._r8) then
             nh4_diffusion_conductivity(j) = nh4_diffusion_conductivity(j) + &
                  thawed_fraction * liquid_fraction(j) * &
                  MicrobeMethaneParamsInst%aqueous_dom_saturated_macrodispersion * &
                  saturated_macrodispersion_scalar
             no3_diffusion_conductivity(j) = no3_diffusion_conductivity(j) + &
                  thawed_fraction * liquid_fraction(j) * &
                  MicrobeMethaneParamsInst%aqueous_dom_saturated_macrodispersion * &
                  saturated_macrodispersion_scalar
          end if
          moisture_scalar = soilMoistureResponse(soilstate_vars%soilpsi_col(c,j), &
               soilstate_vars%sucsat_col(c,j), &
               MicrobeMethaneParamsInst%soil_water_potential_min)
          saturation_scalar = clampUnitInterval(liquid_saturation / &
               max(MicrobeMethaneParamsInst%saturation_reaction_threshold, tiny(1._r8)))
          unsaturated_environment%soil_temperature = col_es%t_soisno(c,j)
          ! Native ELM allocates chemstate soil pH but does not currently
          ! populate it. External chemistry backends that do populate it are
          ! rejected by the revised-methane configuration gate. Use the named
          ! named parameter-file fallback until Phase 4 adds a spatial
          ! soil-pH input; acetate feedback can still lower the effective pH
          ! inside the reaction kernel.
          unsaturated_environment%soil_ph = MicrobeMethaneParamsInst%soil_ph_fallback
          unsaturated_environment%dom_fermentation_scalar = &
               moisture_scalar * saturation_scalar
          unsaturated_environment%aerobic_acetate_oxidation_scalar = &
               moisture_scalar * (1._r8 - saturation_scalar)
          unsaturated_environment%elm_aerobic_o2_demand = &
               elmAerobicOxygenDemand(c, j, root_respiration_col_vr(c,j))
          saturated_environment%soil_temperature = col_es%t_soisno(c,j)
          saturated_environment%soil_ph = MicrobeMethaneParamsInst%soil_ph_fallback
          saturated_environment%dom_fermentation_scalar = moisture_scalar
          saturated_environment%aerobic_acetate_oxidation_scalar = 0._r8
          saturated_environment%elm_aerobic_o2_demand = &
               unsaturated_environment%elm_aerobic_o2_demand

          call advanceMicrobeMethaneReactionLayer(dom_c(j), dom_n(j), dom_p(j), &
               mineral_n(j), mineral_p(j), fraction, &
               unsaturated_area_saturated_fraction, unsaturated_work(j), &
               saturated_work(j), unsaturated_environment, saturated_environment, &
               MicrobeMethaneParamsInst, MicrobeDecompParamsInst%cn_dom, &
               MicrobeDecompParamsInst%cp_dom, dt, reaction(j))
          if (.not. reaction(j)%valid) column_valid = .false.
          if (use_c14 .and. reaction(j)%valid) then
             call advanceMicrobeMethaneCarbonTracerReactionLayer( &
                  dom_c(j), reaction(j)%dom_c, fraction, &
                  unsaturated_work(j), saturated_work(j), &
                  reaction(j)%unsaturated_state, reaction(j)%saturated_state, &
                  reaction(j)%unsaturated_rates, reaction(j)%saturated_rates, &
                  MicrobeMethaneParamsInst, dt, c14_dom_c(j), &
                  c14_unsaturated_work(j), c14_saturated_work(j), &
                  updated_c14_dom_c(j), c14_unsaturated_candidate(j), &
                  c14_saturated_candidate(j), c14_reaction_residual(j), &
                  c14_reaction_valid(j))
             column_valid = column_valid .and. c14_reaction_valid(j)
             c14_dom_c(j) = updated_c14_dom_c(j)
             c14_unsaturated_work(j) = c14_unsaturated_candidate(j)
             c14_saturated_work(j) = c14_saturated_candidate(j)
          end if
          this%dom_fermentation_col(c,j) = 1.5_r8 * catomw * &
               ((1._r8 - fraction) * reaction(j)%unsaturated_rates%dom_to_acetate_c + &
               fraction * reaction(j)%saturated_rates%dom_to_acetate_c)
          this%dom_guild_mortality_return_col(c,j) = catomw * &
               ((1._r8 - fraction) * &
               (reaction(j)%unsaturated_rates%acetate_methanogen_mortality_c + &
               reaction(j)%unsaturated_rates%h2_methanogen_mortality_c + &
               reaction(j)%unsaturated_rates%aerobic_methanotroph_mortality_c + &
               reaction(j)%unsaturated_rates%anaerobic_methanotroph_mortality_c) + &
               fraction * &
               (reaction(j)%saturated_rates%acetate_methanogen_mortality_c + &
               reaction(j)%saturated_rates%h2_methanogen_mortality_c + &
               reaction(j)%saturated_rates%aerobic_methanotroph_mortality_c + &
               reaction(j)%saturated_rates%anaerobic_methanotroph_mortality_c))
          this%dom_net_tendency_col(c,j) = this%dom_net_tendency_col(c,j) + &
               (reaction(j)%dom_c - dom_c(j)) / dt
          this%o2_stress_unsat_col(c,j) = reaction(j)%unsaturated_rates%oxygen_stress
          this%o2_stress_sat_col(c,j) = reaction(j)%saturated_rates%oxygen_stress
          this%o2_stress_above_wt_col(c,j) = &
               reaction(j)%oxygen_stress_above_water_table
          this%o2_stress_below_wt_col(c,j) = &
               reaction(j)%oxygen_stress_below_water_table
          dom_c(j) = reaction(j)%dom_c
          dom_n(j) = reaction(j)%dom_n
          dom_p(j) = reaction(j)%dom_p
          mineral_n(j) = reaction(j)%mineral_n
          mineral_p(j) = reaction(j)%mineral_p
          unsaturated_work(j) = reaction(j)%unsaturated_state
          saturated_work(j) = reaction(j)%saturated_state

          do gas = 1, microbe_gas_count
             call gasTransportProperties(c, j, gas, .false., &
                  unsaturated_transport_capacity(j,gas), &
                  unsaturated_diffusivity(j,gas))
             call gasTransportProperties(c, j, gas, .true., &
                  saturated_transport_capacity(j,gas), &
                  saturated_diffusivity(j,gas))
             aerenchyma_equilibrium(j,gas) = henryEquilibriumConcentration( &
                  partial_pressure(gas), col_es%t_soisno(c,j), gas)
          end do
          if (use_elm_microbe_methane_transport) then
             unsaturated_acetate_diffusivity(j) = &
                  MicrobeMethaneParamsInst%dom_diffusivity * liquid_saturation * thawed_fraction
             saturated_acetate_diffusivity(j) = &
                  MicrobeMethaneParamsInst%dom_diffusivity * thawed_fraction
          else
             ! CLM-Microbe applies the same aqueous Fickian coefficient to
             ! both area partitions and scales it only by temperature.
             unsaturated_acetate_diffusivity(j) = legacyFickianAcetateDiffusivity( &
                  col_es%t_soisno(c,j))
             saturated_acetate_diffusivity(j) = unsaturated_acetate_diffusivity(j)
          end if

          ! The legacy coefficient is dimensionally m s-1: division by a
          ! finite layer depth converts it to the s-1 rate required by the
          ! plant exchange kernel.
          depth_scale = max(layer_depth(j), 0.5_r8 * layer_thickness(j), tiny(1._r8))
          aerenchyma_exchange_rate(j,:) = MicrobeMethaneParamsInst%plant_transport_coefficient * &
               validRootFraction(root_fraction_col(c,j)) * plant_transport_activity / depth_scale
          aerenchyma_exchange_rate(j,microbe_gas_ch4) = &
               aerenchyma_exchange_rate(j,microbe_gas_ch4) * &
               exp(-layer_depth(j) / MicrobeMethaneParamsInst%ch4_h2_root_efold_depth)
          aerenchyma_exchange_rate(j,microbe_gas_h2) = &
               aerenchyma_exchange_rate(j,microbe_gas_h2) * &
               exp(-layer_depth(j) / MicrobeMethaneParamsInst%ch4_h2_root_efold_depth)
          aerenchyma_exchange_rate(j,microbe_gas_o2) = &
               aerenchyma_exchange_rate(j,microbe_gas_o2) * &
               exp(-layer_depth(j) / MicrobeMethaneParamsInst%o2_root_efold_depth) * &
               (1._r8 - MicrobeMethaneParamsInst%plant_o2_consumption_fraction)
          aerenchyma_exchange_rate(j,microbe_gas_co2) = &
               aerenchyma_exchange_rate(j,microbe_gas_co2) * &
               exp(-layer_depth(j) / MicrobeMethaneParamsInst%ch4_h2_root_efold_depth) * &
               MicrobeMethaneParamsInst%plant_co2_flux_fraction
          if (col_es%t_soisno(c,j) < MicrobeMethaneParamsInst%transport_thaw_threshold) then
             aerenchyma_exchange_rate(j,:) = 0._r8
          end if
          ch4_ebullition_threshold(j) = &
               1.e-3_r8 * MicrobeMethaneParamsInst%ch4_transport_threshold
          unsaturated_ebullition_activation(j) = thawed_fraction * &
               unsaturated_area_saturated_fraction * &
               exp(-layer_depth(j) / MicrobeMethaneParamsInst%ebullition_efold_depth)
          saturated_ebullition_activation(j) = thawed_fraction * &
               exp(-layer_depth(j) / MicrobeMethaneParamsInst%ebullition_efold_depth)
          dom_relaxation_rate(j) = MicrobeMethaneParamsInst%dom_relaxation_rate * &
               (max(col_es%t_soisno(c,j), tiny(1._r8)) / &
               MicrobeMethaneParamsInst%aqueous_diffusion_t_ref) ** &
               MicrobeMethaneParamsInst%aqueous_diffusion_temperature_exponent
       end do

       ! Complete-bypass sensitivity bound: a parameterized fraction of
       ! positive infiltration samples mobile DOM in the upper donor zone and
       ! transfers it directly to the first layer intersecting the water table.
       ! The normal matrix aqueous operator still runs below; this diagnostic
       ! intentionally represents the limiting no-intermediate-mixing case.
       dom_complete_bypass_tendency = 0._r8
       dom_complete_bypass_carbon_flux = 0._r8
       dom_complete_bypass_nitrogen_flux = 0._r8
       dom_complete_bypass_phosphorus_flux = 0._r8
       dom_complete_bypass_carbon_residual = 0._r8
       dom_complete_bypass_nitrogen_residual = 0._r8
       dom_complete_bypass_phosphorus_residual = 0._r8
       dom_complete_bypass_valid = .true.
       if (use_microbe_dom_preferential_flow) then
          call advanceMicrobeDOMCompleteBypass(dom_c, dom_n, dom_p, layer_thickness, &
               liquid_fraction, dom_mobile_fraction, &
               MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, &
               soilhydrology_vars%zwt_col(c), water_flux(0), &
               MicrobeMethaneParamsInst%dom_complete_bypass_fraction, dt, &
               updated_dom_c, updated_dom_n, updated_dom_p, &
               dom_complete_bypass_tendency, dom_complete_bypass_carbon_flux, &
               dom_complete_bypass_nitrogen_flux, dom_complete_bypass_phosphorus_flux, &
               dom_complete_bypass_carbon_residual, &
               dom_complete_bypass_nitrogen_residual, &
               dom_complete_bypass_phosphorus_residual, dom_complete_bypass_valid)
          dom_c = updated_dom_c
          dom_n = updated_dom_n
          dom_p = updated_dom_p
          if (use_c14) then
             ! The bypass removal fraction depends on water and mobile
             ! fraction, not concentration. Applying the same conservative
             ! operator therefore transfers the passive tracer with the exact
             ! accepted bulk pathway while retaining each donor signature.
             c14_dummy_n = c14_dom_c
             c14_dummy_p = c14_dom_c
             call advanceMicrobeDOMCompleteBypass(c14_dom_c, c14_dummy_n, c14_dummy_p, &
                  layer_thickness, liquid_fraction, dom_mobile_fraction, &
                  MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, &
                  soilhydrology_vars%zwt_col(c), water_flux(0), &
                  MicrobeMethaneParamsInst%dom_complete_bypass_fraction, dt, &
                  updated_c14_dom_c, updated_c14_dummy_n, updated_c14_dummy_p, &
                  c14_transport_tendency, c14_complete_bypass_flux, &
                  c14_dummy_flux_n, c14_dummy_flux_p, &
                  c14_complete_bypass_residual, c14_dummy_residual_n, &
                  c14_dummy_residual_p, c14_complete_bypass_valid)
             c14_dom_c = updated_c14_dom_c
             column_valid = column_valid .and. c14_complete_bypass_valid
          end if
          this%dom_complete_bypass_tendency_col(c,1:nlevdecomp) = &
               dom_complete_bypass_tendency
          this%dom_complete_bypass_carbon_flux_col(c) = dom_complete_bypass_carbon_flux
          this%dom_complete_bypass_nitrogen_flux_col(c) = dom_complete_bypass_nitrogen_flux
          this%dom_complete_bypass_phosphorus_flux_col(c) = dom_complete_bypass_phosphorus_flux
       end if

       dom_relaxation_valid = .true.
       dom_profile_restoration_valid = .true.
       dom_carbon_transport_valid = .true.
       dom_nitrogen_transport_valid = .true.
       dom_phosphorus_transport_valid = .true.
       dom_carbon_residual = 0._r8
       dom_nitrogen_residual = 0._r8
       dom_phosphorus_residual = 0._r8
       dom_carbon_export = 0._r8
       dom_nitrogen_export = 0._r8
       dom_phosphorus_export = 0._r8
       mineral_nh4_export = 0._r8
       mineral_no3_export = 0._r8
       mineral_nh4_residual = 0._r8
       mineral_no3_residual = 0._r8
       mineral_nh4_transport_valid = .true.
       mineral_no3_transport_valid = .true.
       dom_transport_tendency = 0._r8
       if (use_clm_microbe_dom_relaxation) then
          call advanceMicrobeMethaneDOMRelaxation(dom_c, dom_n, dom_p, &
               layer_thickness, dom_relaxation_rate, dt, updated_dom_c, &
               updated_dom_n, updated_dom_p, dom_carbon_residual, &
               dom_nitrogen_residual, dom_phosphorus_residual, dom_relaxation_valid)
          dom_transport_tendency = (updated_dom_c - dom_c) / dt
          this%dom_internal_transport_convergence_col(c,1:nlevdecomp) = &
               dom_transport_tendency + dom_complete_bypass_tendency
          dom_c = updated_dom_c
          dom_n = updated_dom_n
          dom_p = updated_dom_p
          if (use_c14) then
             call advanceMicrobeMethaneTracerRelaxation(c14_dom_c, &
                  layer_thickness, dom_relaxation_rate, dt, updated_c14_dom_c, &
                  c14_dom_transport_residual, c14_dom_transport_valid)
             c14_dom_c = updated_c14_dom_c
             column_valid = column_valid .and. c14_dom_transport_valid
          end if
       else if (use_microbe_aqueous_transport) then
          call advanceMicrobeAqueousTracerTransport(dom_c, layer_thickness, &
               liquid_fraction, dom_diffusion_conductivity, water_flux, &
               dom_mobile_fraction, &
               MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, &
               updated_dom_c, solute_advective_flux, solute_diffusive_flux, &
               solute_tendency, dom_carbon_export, dom_carbon_residual, &
               dom_carbon_transport_valid)
          dom_transport_tendency = solute_tendency
          this%dom_advective_flux_col(c,1:nlevdecomp) = &
               solute_advective_flux(1:nlevdecomp)
          this%dom_diffusive_flux_col(c,1:nlevdecomp) = &
               solute_diffusive_flux(1:nlevdecomp)
          this%dom_bottom_carbon_export_col(c) = &
               solute_advective_flux(nlevdecomp) + solute_diffusive_flux(nlevdecomp)
          this%dom_drainage_loss_col(c,nlevdecomp) = &
               dom_carbon_export / layer_thickness(nlevdecomp)
          this%dom_internal_transport_convergence_col(c,1:nlevdecomp) = &
               dom_transport_tendency + dom_complete_bypass_tendency
          this%dom_internal_transport_convergence_col(c,nlevdecomp) = &
               this%dom_internal_transport_convergence_col(c,nlevdecomp) + &
               this%dom_drainage_loss_col(c,nlevdecomp)
          call advanceMicrobeAqueousTracerTransport(dom_n, layer_thickness, &
               liquid_fraction, dom_diffusion_conductivity, water_flux, &
               dom_mobile_fraction, &
               MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, &
               updated_dom_n, solute_advective_flux, solute_diffusive_flux, &
               solute_tendency, dom_nitrogen_export, dom_nitrogen_residual, &
               dom_nitrogen_transport_valid)
          this%dom_bottom_nitrogen_export_col(c) = &
               solute_advective_flux(nlevdecomp) + solute_diffusive_flux(nlevdecomp)
          call advanceMicrobeAqueousTracerTransport(dom_p, layer_thickness, &
               liquid_fraction, dom_diffusion_conductivity, water_flux, &
               dom_mobile_fraction, &
               MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, &
               updated_dom_p, solute_advective_flux, solute_diffusive_flux, &
               solute_tendency, dom_phosphorus_export, dom_phosphorus_residual, &
               dom_phosphorus_transport_valid)
          this%dom_bottom_phosphorus_export_col(c) = &
               solute_advective_flux(nlevdecomp) + solute_diffusive_flux(nlevdecomp)
          dom_c = updated_dom_c
          dom_n = updated_dom_n
          dom_p = updated_dom_p
          this%aqueous_carbon_export_col(c) = dom_carbon_export
          this%aqueous_nitrogen_export_col(c) = dom_nitrogen_export
          this%aqueous_phosphorus_export_col(c) = dom_phosphorus_export
          this%dom_carbon_transport_residual_col(c) = dom_carbon_residual
          this%dom_nitrogen_transport_residual_col(c) = dom_nitrogen_residual
          this%dom_phosphorus_transport_residual_col(c) = dom_phosphorus_residual
          if (use_c14) then
             call advanceMicrobeAqueousTracerTransport(c14_dom_c, layer_thickness, &
                  liquid_fraction, dom_diffusion_conductivity, water_flux, &
                  dom_mobile_fraction, &
                  MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, &
                  updated_c14_dom_c, c14_solute_advective_flux, &
                  c14_solute_diffusive_flux, c14_transport_tendency, c14_dom_export, &
                  c14_dom_transport_residual, c14_dom_transport_valid)
             c14_dom_c = updated_c14_dom_c
             column_valid = column_valid .and. c14_dom_transport_valid
          end if
       end if

       if (use_microbe_aqueous_transport) then
          call advanceMicrobeAqueousTracerTransport(mineral_n, layer_thickness, &
               liquid_fraction, nh4_diffusion_conductivity, mineral_n_water_flux, &
               mineral_nh4_mobile_fraction, &
               MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, &
               updated_mineral_n, solute_advective_flux, solute_diffusive_flux, &
               solute_tendency, mineral_nh4_export, mineral_nh4_residual, &
               mineral_nh4_transport_valid)
          this%mineral_nh4_advective_flux_col(c,1:nlevdecomp) = &
               solute_advective_flux(1:nlevdecomp)
          this%mineral_nh4_diffusive_flux_col(c,1:nlevdecomp) = &
               solute_diffusive_flux(1:nlevdecomp)
          call advanceMicrobeAqueousTracerTransport(mineral_no3, layer_thickness, &
               liquid_fraction, no3_diffusion_conductivity, mineral_n_water_flux, &
               mineral_no3_mobile_fraction, &
               MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, &
               updated_mineral_no3, solute_advective_flux, solute_diffusive_flux, &
               solute_tendency, mineral_no3_export, mineral_no3_residual, &
               mineral_no3_transport_valid)
          this%mineral_no3_advective_flux_col(c,1:nlevdecomp) = &
               solute_advective_flux(1:nlevdecomp)
          this%mineral_no3_diffusive_flux_col(c,1:nlevdecomp) = &
               solute_diffusive_flux(1:nlevdecomp)
          mineral_n = updated_mineral_n
          mineral_no3 = updated_mineral_no3
          this%mineral_nh4_export_col(c) = mineral_nh4_export
          this%mineral_no3_export_col(c) = mineral_no3_export
          this%mineral_nh4_transport_residual_col(c) = mineral_nh4_residual
          this%mineral_no3_transport_residual_col(c) = mineral_no3_residual
          this%aqueous_nitrogen_export_col(c) = &
               this%aqueous_nitrogen_export_col(c) + mineral_nh4_export + mineral_no3_export
       end if
       dom_profile_restoring_rate = 0._r8
       if (use_microbe_observed_dom_calibration) then
          do j = 1, nlevdecomp
             ! The fitted profile is a pore-volume concentration. Convert it
             ! to the authoritative bulk-soil DOM pool with porosity rather
             ! than instantaneous liquid water so freezing does not create a
             ! spurious seasonal removal and reinjection of substrate.
             target_dom_c(j) = max(0._r8, porosity(j)) * &
                  (MicrobeMethaneParamsInst%observed_dom_deep_concentration + &
                  MicrobeMethaneParamsInst%observed_dom_surface_amplitude * &
                  exp(-max(0._r8, layer_depth(j)) / &
                  MicrobeMethaneParamsInst%observed_dom_efold_depth))
          end do
          call advanceMicrobeMethaneDOMProfileRestoration(dom_c, dom_n, dom_p, &
               target_dom_c, MicrobeDecompParamsInst%cn_dom, MicrobeDecompParamsInst%cp_dom, &
               MicrobeMethaneParamsInst%observed_dom_relaxation_timescale, dt, &
               updated_dom_c, updated_dom_n, updated_dom_p, &
               dom_profile_restoring_rate, dom_profile_restoration_valid)
          dom_c = updated_dom_c
          dom_n = updated_dom_n
          dom_p = updated_dom_p
          this%dom_profile_restoring_col(c,1:nlevdecomp) = dom_profile_restoring_rate
       end if
       this%dom_net_tendency_col(c,1:nlevdecomp) = &
            this%dom_net_tendency_col(c,1:nlevdecomp) + dom_transport_tendency + &
            dom_complete_bypass_tendency + dom_profile_restoring_rate
       this%dom_budget_residual_col(c,1:nlevdecomp) = &
            this%dom_net_tendency_col(c,1:nlevdecomp) - &
            (this%dom_cascade_production_col(c,1:nlevdecomp) + &
            this%dom_guild_mortality_return_col(c,1:nlevdecomp) - &
            this%dom_standard_microbe_uptake_col(c,1:nlevdecomp) - &
            this%dom_fermentation_col(c,1:nlevdecomp) - &
            this%dom_to_som_col(c,1:nlevdecomp) - &
            this%dom_cascade_respiration_col(c,1:nlevdecomp) + &
            this%dom_internal_transport_convergence_col(c,1:nlevdecomp) - &
            this%dom_drainage_loss_col(c,1:nlevdecomp) + &
            this%dom_profile_restoring_col(c,1:nlevdecomp))
       if (use_clm_microbe_dom_relaxation .or. use_microbe_aqueous_transport .or. &
            use_microbe_observed_dom_calibration) then
          do j = 1, nlevdecomp
             ! DOM is one authoritative ELM pool; reaction partitions receive
             ! the same post-transport value but do not own duplicate storage.
             unsaturated_work(j)%dom_c = dom_c(j)
             saturated_work(j)%dom_c = dom_c(j)
          end do
       end if
       column_valid = column_valid .and. dom_relaxation_valid .and. &
            dom_profile_restoration_valid .and. &
            dom_complete_bypass_valid .and. &
            dom_carbon_transport_valid .and. dom_nitrogen_transport_valid .and. &
            dom_phosphorus_transport_valid .and. mineral_nh4_transport_valid .and. &
            mineral_no3_transport_valid

       do gas = 1, microbe_gas_count
          if (use_elm_microbe_methane_transport) then
             ! The optional ELM mapping uses a gas-equivalent mobile
             ! concentration. Henry-law capacities map that concentration
             ! back to the conserved bulk-soil inventories.
             surface_equilibrium(gas) = atmosphericGasConcentration( &
                  partial_pressure(gas), atm2lnd_vars%forc_t_downscaled_col(c))
             unsaturated_surface_conductance(gas) = surfaceConductance(c, gas, .false., &
                  ground_conductance_col(c), unsaturated_diffusivity(1,gas))
             saturated_surface_conductance(gas) = surfaceConductance(c, gas, .true., &
                  ground_conductance_col(c), saturated_diffusivity(1,gas))
          else
             ! The default CLM-Microbe mapping transports the stored molar
             ! concentration directly and couples its top layer to the
             ! atmospheric Henry-law aqueous equilibrium with a Fickian
             ! half-layer conductance. This retains conservative implicit
             ! numerics instead of the source's timestep reset.
             surface_equilibrium(gas) = henryEquilibriumConcentration( &
                  partial_pressure(gas), col_es%t_soisno(c,1), gas)
             unsaturated_surface_conductance(gas) = legacyFickianSurfaceConductance( &
                  unsaturated_diffusivity(1,gas), layer_thickness(1), &
                  col_es%t_soisno(c,1))
             saturated_surface_conductance(gas) = legacyFickianSurfaceConductance( &
                  saturated_diffusivity(1,gas), layer_thickness(1), &
                  col_es%t_soisno(c,1))
          end if
          c14_surface_equilibrium(gas) = c14ratio * surface_equilibrium(gas)
       end do
       if (use_c14) then
          ! CO2 follows ELM's time-varying atmospheric radiocarbon forcing.
          ! No atmospheric-CH4 radiocarbon forcing exists yet, so methane
          ! retains the explicit modern-carbon fallback above.
          c14_surface_equilibrium(microbe_gas_co2) = &
               max(0._r8, atmospheric_c14_ratio_col(c)) * &
               surface_equilibrium(microbe_gas_co2)
       end if

       if (use_clm_microbe_dom_relaxation) then
          ! The released CLM-SPRUCE implementation applies dom_diffus to both
          ! DOC and acetate. Relax the two acetate reaction partitions with
          ! the same conservative adjacent-layer operator used for DOM C/N/P.
          unsaturated_acetate_export = 0._r8
          saturated_acetate_export = 0._r8
          do j = 1, nlevdecomp
             acetate_concentration(j) = unsaturated_work(j)%acetate_c
          end do
          call advanceMicrobeMethaneTracerRelaxation(acetate_concentration, &
               layer_thickness, dom_relaxation_rate, dt, updated_acetate, &
               unsaturated_acetate_residual, unsaturated_acetate_valid)
          unsaturated_candidate = unsaturated_work
          do j = 1, nlevdecomp
             unsaturated_candidate(j)%acetate_c = updated_acetate(j)
          end do

          do j = 1, nlevdecomp
             acetate_concentration(j) = saturated_work(j)%acetate_c
          end do
          call advanceMicrobeMethaneTracerRelaxation(acetate_concentration, &
               layer_thickness, dom_relaxation_rate, dt, updated_acetate, &
               saturated_acetate_residual, saturated_acetate_valid)
          saturated_candidate = saturated_work
          do j = 1, nlevdecomp
             saturated_candidate(j)%acetate_c = updated_acetate(j)
          end do
          if (use_c14) then
             do j = 1, nlevdecomp
                c14_acetate_concentration(j) = c14_unsaturated_work(j)%acetate_c
             end do
             call advanceMicrobeMethaneTracerRelaxation(c14_acetate_concentration, &
                  layer_thickness, dom_relaxation_rate, dt, updated_c14_acetate, &
                  c14_unsaturated_acetate_residual, c14_unsaturated_acetate_valid)
             c14_unsaturated_candidate = c14_unsaturated_work
             do j = 1, nlevdecomp
                c14_unsaturated_candidate(j)%acetate_c = updated_c14_acetate(j)
                c14_acetate_concentration(j) = c14_saturated_work(j)%acetate_c
             end do
             call advanceMicrobeMethaneTracerRelaxation(c14_acetate_concentration, &
                  layer_thickness, dom_relaxation_rate, dt, updated_c14_acetate, &
                  c14_saturated_acetate_residual, c14_saturated_acetate_valid)
             c14_saturated_candidate = c14_saturated_work
             do j = 1, nlevdecomp
                c14_saturated_candidate(j)%acetate_c = updated_c14_acetate(j)
             end do
          end if
       else if (use_microbe_aqueous_transport) then
          do j = 1, nlevdecomp
             acetate_concentration(j) = unsaturated_work(j)%acetate_c
          end do
          call advanceMicrobeAqueousTracerTransport(acetate_concentration, &
               layer_thickness, liquid_fraction, acetate_diffusion_conductivity, &
               water_flux, acetate_mobile_fraction, &
               MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, &
               updated_acetate, solute_advective_flux, solute_diffusive_flux, &
               solute_tendency, unsaturated_acetate_export, &
               unsaturated_acetate_residual, unsaturated_acetate_valid)
          unsaturated_candidate = unsaturated_work
          do j = 1, nlevdecomp
             unsaturated_candidate(j)%acetate_c = updated_acetate(j)
          end do

          do j = 1, nlevdecomp
             acetate_concentration(j) = saturated_work(j)%acetate_c
          end do
          call advanceMicrobeAqueousTracerTransport(acetate_concentration, &
               layer_thickness, liquid_fraction, acetate_diffusion_conductivity, &
               water_flux, acetate_mobile_fraction, &
               MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, &
               updated_acetate, solute_advective_flux, solute_diffusive_flux, &
               solute_tendency, saturated_acetate_export, &
               saturated_acetate_residual, saturated_acetate_valid)
          saturated_candidate = saturated_work
          do j = 1, nlevdecomp
             saturated_candidate(j)%acetate_c = updated_acetate(j)
          end do
          this%aqueous_carbon_export_col(c) = this%aqueous_carbon_export_col(c) + &
               (1._r8 - fraction) * unsaturated_acetate_export + &
               fraction * saturated_acetate_export
          if (use_c14) then
             do j = 1, nlevdecomp
                c14_acetate_concentration(j) = c14_unsaturated_work(j)%acetate_c
             end do
             call advanceMicrobeAqueousTracerTransport(c14_acetate_concentration, &
                  layer_thickness, liquid_fraction, acetate_diffusion_conductivity, &
                  water_flux, acetate_mobile_fraction, &
                  MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, &
                  updated_c14_acetate, c14_solute_advective_flux, &
                  c14_solute_diffusive_flux, c14_transport_tendency, c14_dom_export, &
                  c14_unsaturated_acetate_residual, c14_unsaturated_acetate_valid)
             c14_unsaturated_candidate = c14_unsaturated_work
             do j = 1, nlevdecomp
                c14_unsaturated_candidate(j)%acetate_c = updated_c14_acetate(j)
                c14_acetate_concentration(j) = c14_saturated_work(j)%acetate_c
             end do
             call advanceMicrobeAqueousTracerTransport(c14_acetate_concentration, &
                  layer_thickness, liquid_fraction, acetate_diffusion_conductivity, &
                  water_flux, acetate_mobile_fraction, &
                  MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, &
                  updated_c14_acetate, c14_solute_advective_flux, &
                  c14_solute_diffusive_flux, c14_transport_tendency, c14_dom_export, &
                  c14_saturated_acetate_residual, c14_saturated_acetate_valid)
             c14_saturated_candidate = c14_saturated_work
             do j = 1, nlevdecomp
                c14_saturated_candidate(j)%acetate_c = updated_c14_acetate(j)
             end do
          end if
       else
          unsaturated_acetate_export = 0._r8
          saturated_acetate_export = 0._r8
          call advanceMicrobeMethaneAcetateTransport(unsaturated_work, layer_thickness, &
               unsaturated_acetate_diffusivity, dt, unsaturated_candidate, &
               acetate_interface_flux, acetate_tendency, unsaturated_acetate_residual, &
               unsaturated_acetate_valid)
          call advanceMicrobeMethaneAcetateTransport(saturated_work, layer_thickness, &
               saturated_acetate_diffusivity, dt, saturated_candidate, &
               acetate_interface_flux, acetate_tendency, saturated_acetate_residual, &
               saturated_acetate_valid)
          if (use_c14) then
             call advanceMicrobeMethaneAcetateTransport(c14_unsaturated_work, &
                  layer_thickness, unsaturated_acetate_diffusivity, dt, &
                  c14_unsaturated_candidate, acetate_interface_flux, &
                  acetate_tendency, c14_unsaturated_acetate_residual, &
                  c14_unsaturated_acetate_valid)
             call advanceMicrobeMethaneAcetateTransport(c14_saturated_work, &
                  layer_thickness, saturated_acetate_diffusivity, dt, &
                  c14_saturated_candidate, acetate_interface_flux, &
                  acetate_tendency, c14_saturated_acetate_residual, &
                  c14_saturated_acetate_valid)
          end if
       end if
       column_valid = column_valid .and. unsaturated_acetate_valid .and. &
            saturated_acetate_valid
       if (use_c14) column_valid = column_valid .and. &
            c14_unsaturated_acetate_valid .and. c14_saturated_acetate_valid

       call advanceMicrobeMethaneGasTransport(unsaturated_candidate, layer_thickness, &
            unsaturated_diffusivity, unsaturated_transport_capacity, surface_equilibrium, &
            unsaturated_surface_conductance, aerenchyma_equilibrium, &
            aerenchyma_exchange_rate, aerenchyma_minimum_emission, &
            aerenchyma_allows_influx, ch4_ebullition_threshold, &
            unsaturated_ebullition_activation, dt, unsaturated_work, interface_flux, &
            aerenchyma_flux, ch4_ebullition_loss, unsaturated_surface_diffusive_flux, &
            unsaturated_surface_aerenchyma_flux, unsaturated_surface_ebullition_flux, &
            unsaturated_surface_flux, unsaturated_gas_residual, unsaturated_gas_valid)
       c14_unsaturated_gas_valid = .false.
       if (use_c14 .and. unsaturated_gas_valid) then
          call advanceMicrobeMethaneCarbonTracerGasTransport( &
               unsaturated_candidate, unsaturated_work, c14_unsaturated_candidate, &
               layer_thickness, unsaturated_diffusivity, unsaturated_transport_capacity, &
               surface_equilibrium, c14_surface_equilibrium, &
               unsaturated_surface_conductance, interface_flux, aerenchyma_flux, &
               ch4_ebullition_loss, dt, c14_unsaturated_work, c14_interface_flux, &
               c14_aerenchyma_flux, c14_ch4_ebullition_loss, c14_surface_flux, &
               c14_unsaturated_gas_residual, c14_unsaturated_gas_valid)
          c14_unsaturated_surface_flux = c14_surface_flux
       end if
       call advanceMicrobeMethaneGasTransport(saturated_candidate, layer_thickness, &
            saturated_diffusivity, saturated_transport_capacity, surface_equilibrium, &
            saturated_surface_conductance, &
            aerenchyma_equilibrium, aerenchyma_exchange_rate, &
            aerenchyma_minimum_emission, aerenchyma_allows_influx, &
            ch4_ebullition_threshold, &
            saturated_ebullition_activation, dt, saturated_work, interface_flux, &
            aerenchyma_flux, ch4_ebullition_loss, saturated_surface_diffusive_flux, &
            saturated_surface_aerenchyma_flux, saturated_surface_ebullition_flux, &
            saturated_surface_flux, saturated_gas_residual, saturated_gas_valid)
       c14_saturated_gas_valid = .false.
       if (use_c14 .and. saturated_gas_valid) then
          call advanceMicrobeMethaneCarbonTracerGasTransport( &
               saturated_candidate, saturated_work, c14_saturated_candidate, &
               layer_thickness, saturated_diffusivity, saturated_transport_capacity, &
               surface_equilibrium, c14_surface_equilibrium, &
               saturated_surface_conductance, interface_flux, aerenchyma_flux, &
               ch4_ebullition_loss, dt, c14_saturated_work, c14_interface_flux, &
               c14_aerenchyma_flux, c14_ch4_ebullition_loss, c14_surface_flux, &
               c14_saturated_gas_residual, c14_saturated_gas_valid)
          c14_saturated_surface_flux = c14_surface_flux
       end if
       column_valid = column_valid .and. unsaturated_gas_valid .and. saturated_gas_valid
       if (use_c14) column_valid = column_valid .and. &
            c14_unsaturated_gas_valid .and. c14_saturated_gas_valid
       bulk_surface_flux = (1._r8 - fraction) * unsaturated_surface_flux + &
            fraction * saturated_surface_flux

       if (.not. column_valid) then
          do j = 1, nlevdecomp
             if (.not. reaction(j)%valid) then
                write(iulog,*) 'invalid revised methane reaction layer: ', j
                write(iulog,*) 'reaction C/N/P residuals: ', reaction(j)%carbon_residual, &
                     reaction(j)%nitrogen_residual, reaction(j)%phosphorus_residual
                write(iulog,*) 'reaction DOM C/N/P and mineral N/P: ', reaction(j)%dom_c, &
                     reaction(j)%dom_n, reaction(j)%dom_p, reaction(j)%mineral_n, &
                     reaction(j)%mineral_p
                call reportReactionState('unsaturated reaction state', &
                     reaction(j)%unsaturated_state)
                call reportReactionState('saturated reaction state', &
                     reaction(j)%saturated_state)
             end if
          end do
          write(iulog,*) 'revised methane atmospheric partial pressures: ', partial_pressure
          write(iulog,*) 'revised methane surface equilibrium concentrations: ', surface_equilibrium
          write(iulog,*) 'revised methane unsaturated surface conductance: ', &
               unsaturated_surface_conductance
          write(iulog,*) 'revised methane saturated surface conductance: ', &
               saturated_surface_conductance
          write(iulog,*) 'revised methane top aerenchyma equilibrium: ', &
               aerenchyma_equilibrium(1,:)
          write(iulog,*) 'revised methane top aerenchyma exchange rate: ', &
               aerenchyma_exchange_rate(1,:)
          write(iulog,*) 'revised methane bulk surface flux: ', bulk_surface_flux
          write(iulog,*) 'revised methane DOM transport validity C/N/P: ', &
               dom_carbon_transport_valid, dom_nitrogen_transport_valid, &
               dom_phosphorus_transport_valid
          write(iulog,*) 'revised methane unsaturated top state before gas transport: ', &
               unsaturated_candidate(1)%conc_ch4, unsaturated_candidate(1)%conc_o2, &
               unsaturated_candidate(1)%conc_co2, unsaturated_candidate(1)%conc_h2
          write(iulog,*) 'revised methane unsaturated top state after gas transport: ', &
               unsaturated_work(1)%conc_ch4, unsaturated_work(1)%conc_o2, &
               unsaturated_work(1)%conc_co2, unsaturated_work(1)%conc_h2
          if (use_c14) then
             write(iulog,*) 'revised methane C14 reaction validity and max residual: ', &
                  all(c14_reaction_valid), maxval(abs(c14_reaction_residual))
             do j = 1, nlevdecomp
                if (.not. c14_reaction_valid(j)) then
                   write(iulog,*) 'invalid revised methane C14 reaction layer: ', j
                   write(iulog,*) 'C14 DOM initial/final and bulk final: ', &
                        c14_col_cs%decomp_cpools_vr(c,j,i_dom), c14_dom_c(j), dom_c(j)
                   call reportReactionState('C14 unsaturated reaction state', &
                        c14_unsaturated_candidate(j))
                   call reportReactionState('bulk unsaturated reaction state', &
                        reaction(j)%unsaturated_state)
                   call reportReactionState('C14 saturated reaction state', &
                        c14_saturated_candidate(j))
                   call reportReactionState('bulk saturated reaction state', &
                        reaction(j)%saturated_state)
                end if
             end do
             write(iulog,*) 'revised methane C14 DOM min/max and bulk DOM max: ', &
                  minval(c14_dom_c), maxval(c14_dom_c), maxval(dom_c)
             write(iulog,*) 'revised methane C14 DOM transport validity/residual: ', &
                  c14_dom_transport_valid, c14_dom_transport_residual
             write(iulog,*) 'revised methane C14 acetate validity unsat/sat: ', &
                  c14_unsaturated_acetate_valid, c14_saturated_acetate_valid
             write(iulog,*) 'revised methane C14 acetate residual unsat/sat: ', &
                  c14_unsaturated_acetate_residual, c14_saturated_acetate_residual
             write(iulog,*) 'revised methane C14 gas validity unsat/sat: ', &
                  c14_unsaturated_gas_valid, c14_saturated_gas_valid
             write(iulog,*) 'revised methane C14 gas residual unsat/sat: ', &
                  c14_unsaturated_gas_residual, c14_saturated_gas_residual
             write(iulog,*) 'revised methane C14 unsaturated CH4 min/max and bulk max: ', &
                  minval([(c14_unsaturated_work(j)%conc_ch4, j=1,nlevdecomp)]), &
                  maxval([(c14_unsaturated_work(j)%conc_ch4, j=1,nlevdecomp)]), &
                  maxval([(unsaturated_work(j)%conc_ch4, j=1,nlevdecomp)])
             write(iulog,*) 'revised methane C14 unsaturated CO2 min/max and bulk max: ', &
                  minval([(c14_unsaturated_work(j)%conc_co2, j=1,nlevdecomp)]), &
                  maxval([(c14_unsaturated_work(j)%conc_co2, j=1,nlevdecomp)]), &
                  maxval([(unsaturated_work(j)%conc_co2, j=1,nlevdecomp)])
          end if
          write(message,'(a,i0,7(a,l1),7(a,es12.4))') &
               ' ERROR: revised methane column transaction failed validation for column ', c, &
               '; reaction=', all(reaction(:)%valid), &
               '; dom_relaxation=', dom_relaxation_valid, &
               '; dom_profile=', dom_profile_restoration_valid, &
               '; acetate_unsat=', unsaturated_acetate_valid, &
               '; acetate_sat=', saturated_acetate_valid, &
               '; gas_unsat=', unsaturated_gas_valid, &
               '; gas_sat=', saturated_gas_valid, &
               '; dom_C_residual=', dom_carbon_residual, &
               '; dom_N_residual=', dom_nitrogen_residual, &
               '; dom_P_residual=', dom_phosphorus_residual, &
               '; acetate_residual_unsat=', unsaturated_acetate_residual, &
               '; acetate_residual_sat=', saturated_acetate_residual, &
               '; gas_residual_unsat=', unsaturated_gas_residual, &
               '; gas_residual_sat=', saturated_gas_residual
          call endrun(msg=trim(message)//errMsg(__FILE__, __LINE__))
       end if

       call commitColumnState(c, unsaturated_work, saturated_work)
       if (use_c14) then
          c14_col_cs%decomp_cpools_vr(c,1:nlevdecomp,i_dom) = c14_dom_c
          call commitC14ColumnState(c, c14_unsaturated_work, c14_saturated_work)
       end if
       do j = 1, nlevdecomp
          this%ch4_porewater_unsat_col(c,j) = ch4PorewaterConcentration( &
               c, j, .false., unsaturated_work(j)%conc_ch4)
          this%ch4_porewater_sat_col(c,j) = ch4PorewaterConcentration( &
               c, j, .true., saturated_work(j)%conc_ch4)
          this%ch4_porewater_col(c,j) = &
               (1._r8 - fraction) * this%ch4_porewater_unsat_col(c,j) + &
               fraction * this%ch4_porewater_sat_col(c,j)
          col_cs%decomp_cpools_vr(c,j,i_dom) = dom_c(j)
          if (use_microbe_aqueous_transport .and. &
               liquid_fraction(j) >= MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction) then
             this%dom_porewater_c_col(c,j) = &
                  dom_mobile_fraction(j) * &
                  max(0._r8, dom_c(j)) / liquid_fraction(j)
          else
             this%dom_porewater_c_col(c,j) = 0._r8
          end if
          if (use_microbe_aqueous_transport .and. &
               liquid_fraction(j) >= MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction) then
             this%mineral_nh4_mobile_fraction_col(c,j) = mineral_nh4_mobile_fraction(j)
             this%mineral_nh4_porewater_col(c,j) = &
                  mineral_nh4_mobile_fraction(j) * max(0._r8, mineral_n(j)) / &
                  liquid_fraction(j)
             this%mineral_no3_porewater_col(c,j) = &
                  max(0._r8, mineral_no3(j)) / liquid_fraction(j)
          else
             this%mineral_nh4_mobile_fraction_col(c,j) = 0._r8
             this%mineral_nh4_porewater_col(c,j) = 0._r8
             this%mineral_no3_porewater_col(c,j) = 0._r8
          end if
          col_ns%decomp_npools_vr(c,j,i_dom) = dom_n(j)
          col_ps%decomp_ppools_vr(c,j,i_dom) = dom_p(j)
          col_ns%smin_nh4_vr(c,j) = mineral_n(j)
          col_ns%smin_no3_vr(c,j) = mineral_no3(j)
          col_ns%sminn_vr(c,j) = mineral_n(j) + mineral_no3(j)
          col_ps%solutionp_vr(c,j) = mineral_p(j)
       end do
       this%sat_fraction_previous_col(c) = fraction
       this%additional_carbon_col(c) = microbeMethaneColumnAdditionalCarbon( &
            fraction, unsaturated_work, saturated_work, layer_thickness)
       this%surface_carbon_flux_col(c) = microbeMethaneSurfaceCarbonFlux(bulk_surface_flux)
       this%surface_ch4_flux_col(c) = microbeMethaneCH4SurfaceFluxKgC(bulk_surface_flux)
       this%surface_co2_flux_col(c) = microbeMethaneCO2Correction(bulk_surface_flux)
       if (use_c14) then
          this%c14_surface_ch4_flux_col(c) = catomw * &
               ((1._r8 - fraction) * c14_unsaturated_surface_flux(microbe_gas_ch4) + &
               fraction * c14_saturated_surface_flux(microbe_gas_ch4))
          this%c14_surface_co2_flux_col(c) = catomw * &
               ((1._r8 - fraction) * c14_unsaturated_surface_flux(microbe_gas_co2) + &
               fraction * c14_saturated_surface_flux(microbe_gas_co2))
       end if
       this%ch4_surface_diffusion_unsat_col(c) = catomw * (1._r8 - fraction) * &
            unsaturated_surface_diffusive_flux(microbe_gas_ch4)
       this%ch4_surface_diffusion_sat_col(c) = catomw * fraction * &
            saturated_surface_diffusive_flux(microbe_gas_ch4)
       this%ch4_surface_diffusion_col(c) = this%ch4_surface_diffusion_unsat_col(c) + &
            this%ch4_surface_diffusion_sat_col(c)
       this%ch4_surface_aerenchyma_unsat_col(c) = catomw * (1._r8 - fraction) * &
            unsaturated_surface_aerenchyma_flux(microbe_gas_ch4)
       this%ch4_surface_aerenchyma_sat_col(c) = catomw * fraction * &
            saturated_surface_aerenchyma_flux(microbe_gas_ch4)
       this%ch4_surface_aerenchyma_col(c) = this%ch4_surface_aerenchyma_unsat_col(c) + &
            this%ch4_surface_aerenchyma_sat_col(c)
       this%ch4_surface_ebullition_unsat_col(c) = catomw * (1._r8 - fraction) * &
            unsaturated_surface_ebullition_flux
       this%ch4_surface_ebullition_sat_col(c) = catomw * fraction * &
            saturated_surface_ebullition_flux
       this%ch4_surface_ebullition_col(c) = this%ch4_surface_ebullition_unsat_col(c) + &
            this%ch4_surface_ebullition_sat_col(c)
       do j = 1, nlevdecomp
          this%ch4_acetoclastic_production_unsat_col(c) = &
               this%ch4_acetoclastic_production_unsat_col(c) + &
               catomw * layer_thickness(j) * (1._r8 - fraction) * &
               MicrobeMethaneParamsInst%acetoclastic_methanogenesis_ch4_yield * &
               (1._r8 - MicrobeMethaneParamsInst%acetate_methanogen_yield) * &
               reaction(j)%unsaturated_rates%acetoclastic_methanogenesis_c
          this%ch4_acetoclastic_production_sat_col(c) = &
               this%ch4_acetoclastic_production_sat_col(c) + &
               catomw * layer_thickness(j) * fraction * &
               MicrobeMethaneParamsInst%acetoclastic_methanogenesis_ch4_yield * &
               (1._r8 - MicrobeMethaneParamsInst%acetate_methanogen_yield) * &
               reaction(j)%saturated_rates%acetoclastic_methanogenesis_c
          this%ch4_hydrogenotrophic_production_unsat_col(c) = &
               this%ch4_hydrogenotrophic_production_unsat_col(c) + &
               catomw * layer_thickness(j) * (1._r8 - fraction) * &
               reaction(j)%unsaturated_rates%hydrogenotrophic_methanogenesis_c
          this%ch4_hydrogenotrophic_production_sat_col(c) = &
               this%ch4_hydrogenotrophic_production_sat_col(c) + &
               catomw * layer_thickness(j) * fraction * &
               reaction(j)%saturated_rates%hydrogenotrophic_methanogenesis_c
          this%ch4_aerobic_oxidation_unsat_col(c) = &
               this%ch4_aerobic_oxidation_unsat_col(c) + &
               catomw * layer_thickness(j) * (1._r8 - fraction) * &
               reaction(j)%unsaturated_rates%aerobic_methane_oxidation_c
          this%ch4_aerobic_oxidation_sat_col(c) = &
               this%ch4_aerobic_oxidation_sat_col(c) + &
               catomw * layer_thickness(j) * fraction * &
               reaction(j)%saturated_rates%aerobic_methane_oxidation_c
          this%ch4_aerobic_oxidation_pre_o2_unsat_col(c) = &
               this%ch4_aerobic_oxidation_pre_o2_unsat_col(c) + &
               catomw * layer_thickness(j) * (1._r8 - fraction) * &
               reaction(j)%unsaturated_rates%aerobic_methane_oxidation_pre_o2_c
          this%ch4_aerobic_oxidation_pre_o2_sat_col(c) = &
               this%ch4_aerobic_oxidation_pre_o2_sat_col(c) + &
               catomw * layer_thickness(j) * fraction * &
               reaction(j)%saturated_rates%aerobic_methane_oxidation_pre_o2_c
          this%ch4_anaerobic_oxidation_unsat_col(c) = &
               this%ch4_anaerobic_oxidation_unsat_col(c) + &
               catomw * layer_thickness(j) * (1._r8 - fraction) * &
               reaction(j)%unsaturated_rates%anaerobic_methane_oxidation_c
          this%ch4_anaerobic_oxidation_sat_col(c) = &
               this%ch4_anaerobic_oxidation_sat_col(c) + &
               catomw * layer_thickness(j) * fraction * &
               reaction(j)%saturated_rates%anaerobic_methane_oxidation_c
       end do
       this%ch4_acetoclastic_production_col(c) = &
            this%ch4_acetoclastic_production_unsat_col(c) + &
            this%ch4_acetoclastic_production_sat_col(c)
       this%ch4_hydrogenotrophic_production_col(c) = &
            this%ch4_hydrogenotrophic_production_unsat_col(c) + &
            this%ch4_hydrogenotrophic_production_sat_col(c)
       this%ch4_production_unsat_col(c) = &
            this%ch4_acetoclastic_production_unsat_col(c) + &
            this%ch4_hydrogenotrophic_production_unsat_col(c)
       this%ch4_production_sat_col(c) = &
            this%ch4_acetoclastic_production_sat_col(c) + &
            this%ch4_hydrogenotrophic_production_sat_col(c)
       this%ch4_production_col(c) = this%ch4_production_unsat_col(c) + &
            this%ch4_production_sat_col(c)
       this%ch4_aerobic_oxidation_col(c) = this%ch4_aerobic_oxidation_unsat_col(c) + &
            this%ch4_aerobic_oxidation_sat_col(c)
       this%ch4_aerobic_oxidation_pre_o2_col(c) = &
            this%ch4_aerobic_oxidation_pre_o2_unsat_col(c) + &
            this%ch4_aerobic_oxidation_pre_o2_sat_col(c)
       this%ch4_anaerobic_oxidation_col(c) = this%ch4_anaerobic_oxidation_unsat_col(c) + &
            this%ch4_anaerobic_oxidation_sat_col(c)
       this%ch4_oxidation_unsat_col(c) = this%ch4_aerobic_oxidation_unsat_col(c) + &
            this%ch4_anaerobic_oxidation_unsat_col(c)
       this%ch4_oxidation_sat_col(c) = this%ch4_aerobic_oxidation_sat_col(c) + &
            this%ch4_anaerobic_oxidation_sat_col(c)
       this%ch4_oxidation_col(c) = this%ch4_oxidation_unsat_col(c) + &
            this%ch4_oxidation_sat_col(c)
       call syncLegacyOxygenBridge(c, fraction, unsaturated_work, saturated_work, reaction)
    end do

    ! Advect dissolved substrates and nutrients with the realized lateral
    ! groundwater exchange. The first implementation deliberately restricts
    ! exchange to bog--bog edges (normally hummock--hollow); non-bog routing
    ! can be enabled later after fen and upland chemistry are evaluated.
    if (use_microbe_lateral_aqueous_transport) then
       call applyTopounitLateralAqueousAdvection()
    end if

    ! CLM-SPRUCE's Fickian backend also exchanged gas laterally between its
    ! two hard-coded hummock/hollow columns. Apply the generalized topounit
    ! graph transaction only in the parity transport mode; the optional ELM
    ! multiphase mapping intentionally remains the pre-existing alternative.
    if (use_humhol .and. .not. use_elm_microbe_methane_transport) then
       call applyTopounitLateralGasDiffusion()
    end if

  contains

    subroutine applyTopounitLateralAqueousAdvection()
      real(r8) :: concentration(num_soilc,nlevdecomp)
      real(r8) :: updated(num_soilc,nlevdecomp)
      real(r8) :: layer_thickness_lateral(num_soilc,nlevdecomp)
      real(r8) :: liquid_fraction_lateral(num_soilc,nlevdecomp)
      real(r8) :: mobile_fraction_lateral(num_soilc,nlevdecomp)
      real(r8) :: dom_mobile_fraction_lateral(num_soilc,nlevdecomp)
      real(r8) :: storage_fraction_lateral(num_soilc,nlevdecomp)
      real(r8) :: water_exchange(num_soilc,nlevdecomp)
      real(r8) :: area_weight(num_soilc)
      real(r8) :: dom_c_flux(num_soilc), dom_n_flux(num_soilc)
      real(r8) :: dom_p_flux(num_soilc), acetate_flux(num_soilc)
      real(r8) :: c14_dom_flux(num_soilc), c14_acetate_flux(num_soilc)
      real(r8) :: nh4_flux(num_soilc), no3_flux(num_soilc), solution_p_flux(num_soilc)
      real(r8) :: lateral_residual, relative_saturation
      integer :: edge_source(num_soilc), edge_target(num_soilc)
      integer :: soil_fc_by_topounit(bounds%begt:bounds%endt)
      integer :: bog_degree(num_soilc)
      integer :: edge_count, edge, source_fc, target_fc, target_t, t
      logical :: lateral_valid, duplicate_edge

      if (num_soilc <= 0) return
      soil_fc_by_topounit = 0
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         t = col_pp%topounit(c)
         if (t < bounds%begt .or. t > bounds%endt) cycle
         if (soil_fc_by_topounit(t) /= 0 .and. &
              soil_fc_by_topounit(t) /= source_fc) then
            call endrun(msg=' ERROR: lateral aqueous transport requires one soil '//&
                 'column per connected topounit'//errMsg(__FILE__, __LINE__))
         end if
         soil_fc_by_topounit(t) = source_fc
      end do

      edge_count = 0
      bog_degree = 0
      do t = bounds%begt, bounds%endt
         if (.not. top_pp%active(t) .or. .not. top_pp%is_bog(t) .or. &
              soil_fc_by_topounit(t) == 0) cycle
         target_t = top_pp%regional_target_ti(t)
         if (target_t < bounds%begt .or. target_t > bounds%endt .or. target_t == t) cycle
         if (.not. top_pp%active(target_t) .or. .not. top_pp%is_bog(target_t) .or. &
              top_pp%gridcell(target_t) /= top_pp%gridcell(t) .or. &
              soil_fc_by_topounit(target_t) == 0) cycle
         source_fc = soil_fc_by_topounit(t)
         target_fc = soil_fc_by_topounit(target_t)
         duplicate_edge = .false.
         do edge = 1, edge_count
            if ((edge_source(edge) == source_fc .and. edge_target(edge) == target_fc) .or. &
                 (edge_source(edge) == target_fc .and. edge_target(edge) == source_fc)) then
               duplicate_edge = .true.
            end if
         end do
         if (duplicate_edge) cycle
         edge_count = edge_count + 1
         edge_source(edge_count) = source_fc
         edge_target(edge_count) = target_fc
         bog_degree(source_fc) = bog_degree(source_fc) + 1
         bog_degree(target_fc) = bog_degree(target_fc) + 1
      end do
      if (edge_count == 0) return
      if (any(bog_degree > 1)) then
         call endrun(msg=' ERROR: layer-resolved lateral aqueous transport currently '//&
              'supports paired bog topounits only'//errMsg(__FILE__, __LINE__))
      end if

      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         t = col_pp%topounit(c)
         area_weight(source_fc) = max(tiny(1._r8), &
              top_pp%wtgcell(t) * max(col_pp%wttopounit(c), tiny(1._r8)))
         do j = 1, nlevdecomp
            layer_thickness_lateral(source_fc,j) = col_pp%dz(c,j)
            liquid_fraction_lateral(source_fc,j) = max(0._r8, col_ws%h2osoi_liq(c,j)) / &
                 (denh2o * max(col_pp%dz(c,j), tiny(1._r8)))
            water_exchange(source_fc,j) = 1.e-3_r8 * col_wf%qflx_lat_aqu_layer(c,j)
            relative_saturation = clampUnitInterval(liquid_fraction_lateral(source_fc,j) / &
                 max(soilstate_vars%watsat_col(c,j), tiny(1._r8)))
            if (MicrobeMethaneParamsInst%aqueous_dom_mobile_saturation_exponent > 0._r8) then
               dom_mobile_fraction_lateral(source_fc,j) = &
                    MicrobeMethaneParamsInst%aqueous_dom_mobile_fraction * &
                    relative_saturation ** &
                    MicrobeMethaneParamsInst%aqueous_dom_mobile_saturation_exponent
            else
               dom_mobile_fraction_lateral(source_fc,j) = &
                    MicrobeMethaneParamsInst%aqueous_dom_mobile_fraction
            end if
            storage_fraction_lateral(source_fc,j) = 1._r8
         end do
      end do

      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         concentration(source_fc,:) = col_cs%decomp_cpools_vr(c,1:nlevdecomp,i_dom)
      end do
      call advanceMicrobeLateralAqueousTracer(concentration, layer_thickness_lateral, &
           liquid_fraction_lateral, dom_mobile_fraction_lateral, storage_fraction_lateral, &
           water_exchange, area_weight, edge_source(1:edge_count), edge_target(1:edge_count), &
           MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, updated, &
           dom_c_flux, lateral_residual, lateral_valid)
      call requireValidLateralAqueousTransport(lateral_residual, lateral_valid)
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         this%dom_lateral_transport_tendency_col(c,1:nlevdecomp) = &
              (updated(source_fc,:) - concentration(source_fc,:)) / dt
         this%dom_net_tendency_col(c,1:nlevdecomp) = &
              this%dom_net_tendency_col(c,1:nlevdecomp) + &
              this%dom_lateral_transport_tendency_col(c,1:nlevdecomp)
         col_cs%decomp_cpools_vr(c,1:nlevdecomp,i_dom) = updated(source_fc,:)
      end do
      if (use_c14) then
         do source_fc = 1, num_soilc
            c = filter_soilc(source_fc)
            concentration(source_fc,:) = &
                 c14_col_cs%decomp_cpools_vr(c,1:nlevdecomp,i_dom)
         end do
         call advanceMicrobeLateralAqueousTracer(concentration, layer_thickness_lateral, &
              liquid_fraction_lateral, dom_mobile_fraction_lateral, storage_fraction_lateral, &
              water_exchange, area_weight, edge_source(1:edge_count), edge_target(1:edge_count), &
              MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, updated, &
              c14_dom_flux, lateral_residual, lateral_valid)
         call requireValidLateralAqueousTransport(lateral_residual, lateral_valid)
         do source_fc = 1, num_soilc
            c = filter_soilc(source_fc)
            c14_col_cs%decomp_cpools_vr(c,1:nlevdecomp,i_dom) = updated(source_fc,:)
         end do
      end if

      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         concentration(source_fc,:) = col_ns%decomp_npools_vr(c,1:nlevdecomp,i_dom)
      end do
      call advanceMicrobeLateralAqueousTracer(concentration, layer_thickness_lateral, &
           liquid_fraction_lateral, dom_mobile_fraction_lateral, storage_fraction_lateral, &
           water_exchange, area_weight, edge_source(1:edge_count), edge_target(1:edge_count), &
           MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, updated, &
           dom_n_flux, lateral_residual, lateral_valid)
      call requireValidLateralAqueousTransport(lateral_residual, lateral_valid)
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         col_ns%decomp_npools_vr(c,1:nlevdecomp,i_dom) = updated(source_fc,:)
      end do

      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         concentration(source_fc,:) = col_ps%decomp_ppools_vr(c,1:nlevdecomp,i_dom)
      end do
      call advanceMicrobeLateralAqueousTracer(concentration, layer_thickness_lateral, &
           liquid_fraction_lateral, dom_mobile_fraction_lateral, storage_fraction_lateral, &
           water_exchange, area_weight, edge_source(1:edge_count), edge_target(1:edge_count), &
           MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, updated, &
           dom_p_flux, lateral_residual, lateral_valid)
      call requireValidLateralAqueousTransport(lateral_residual, lateral_valid)
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         col_ps%decomp_ppools_vr(c,1:nlevdecomp,i_dom) = updated(source_fc,:)
      end do

      ! Acetate follows the saturated reaction partition because lateral
      ! aquifer flow samples water connected to the main water table.
      mobile_fraction_lateral = MicrobeMethaneParamsInst%aqueous_acetate_mobile_fraction
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         concentration(source_fc,:) = this%acetate_c_sat_col(c,1:nlevdecomp)
         storage_fraction_lateral(source_fc,:) = &
              clampUnitInterval(this%sat_fraction_previous_col(c))
      end do
      call advanceMicrobeLateralAqueousTracer(concentration, layer_thickness_lateral, &
           liquid_fraction_lateral, mobile_fraction_lateral, storage_fraction_lateral, &
           water_exchange, area_weight, edge_source(1:edge_count), edge_target(1:edge_count), &
           MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, updated, &
           acetate_flux, lateral_residual, lateral_valid)
      call requireValidLateralAqueousTransport(lateral_residual, lateral_valid)
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         this%acetate_c_sat_col(c,1:nlevdecomp) = updated(source_fc,:)
      end do
      if (use_c14) then
         do source_fc = 1, num_soilc
            c = filter_soilc(source_fc)
            concentration(source_fc,:) = &
                 this%c14_acetate_c_sat_col(c,1:nlevdecomp)
         end do
         call advanceMicrobeLateralAqueousTracer(concentration, layer_thickness_lateral, &
              liquid_fraction_lateral, mobile_fraction_lateral, storage_fraction_lateral, &
              water_exchange, area_weight, edge_source(1:edge_count), edge_target(1:edge_count), &
              MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, updated, &
              c14_acetate_flux, lateral_residual, lateral_valid)
         call requireValidLateralAqueousTransport(lateral_residual, lateral_valid)
         do source_fc = 1, num_soilc
            c = filter_soilc(source_fc)
            this%c14_acetate_c_sat_col(c,1:nlevdecomp) = updated(source_fc,:)
         end do
      end if

      ! NH4 transport is retarded by equilibrium sorption; NO3 and solution P
      ! are treated as fully dissolved. DOM-P remains organic and is transported
      ! separately from the inorganic solution-P counterpool.
      storage_fraction_lateral = 1._r8
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         concentration(source_fc,:) = col_ns%smin_nh4_vr(c,1:nlevdecomp)
         mobile_fraction_lateral(source_fc,:) = &
              this%mineral_nh4_mobile_fraction_col(c,1:nlevdecomp)
      end do
      call advanceMicrobeLateralAqueousTracer(concentration, layer_thickness_lateral, &
           liquid_fraction_lateral, mobile_fraction_lateral, storage_fraction_lateral, &
           water_exchange, area_weight, edge_source(1:edge_count), edge_target(1:edge_count), &
           MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, updated, &
           nh4_flux, lateral_residual, lateral_valid)
      call requireValidLateralAqueousTransport(lateral_residual, lateral_valid)
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         col_ns%smin_nh4_vr(c,1:nlevdecomp) = updated(source_fc,:)
      end do

      mobile_fraction_lateral = 1._r8
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         concentration(source_fc,:) = col_ns%smin_no3_vr(c,1:nlevdecomp)
      end do
      call advanceMicrobeLateralAqueousTracer(concentration, layer_thickness_lateral, &
           liquid_fraction_lateral, mobile_fraction_lateral, storage_fraction_lateral, &
           water_exchange, area_weight, edge_source(1:edge_count), edge_target(1:edge_count), &
           MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, updated, &
           no3_flux, lateral_residual, lateral_valid)
      call requireValidLateralAqueousTransport(lateral_residual, lateral_valid)
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         col_ns%smin_no3_vr(c,1:nlevdecomp) = updated(source_fc,:)
         col_ns%sminn_vr(c,1:nlevdecomp) = col_ns%smin_nh4_vr(c,1:nlevdecomp) + &
              col_ns%smin_no3_vr(c,1:nlevdecomp)
      end do

      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         concentration(source_fc,:) = max(0._r8, col_ps%solutionp_vr(c,1:nlevdecomp))
      end do
      call advanceMicrobeLateralAqueousTracer(concentration, layer_thickness_lateral, &
           liquid_fraction_lateral, mobile_fraction_lateral, storage_fraction_lateral, &
           water_exchange, area_weight, edge_source(1:edge_count), edge_target(1:edge_count), &
           MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction, dt, updated, &
           solution_p_flux, lateral_residual, lateral_valid)
      call requireValidLateralAqueousTransport(lateral_residual, lateral_valid)
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         ! Preserve a pre-existing negative numerical offset while transporting
         ! only the physically available, nonnegative solution-P inventory.
         col_ps%solutionp_vr(c,1:nlevdecomp) = &
              min(0._r8, col_ps%solutionp_vr(c,1:nlevdecomp)) + updated(source_fc,:)
         this%lateral_carbon_flux_col(c) = this%lateral_carbon_flux_col(c) + &
              dom_c_flux(source_fc) + acetate_flux(source_fc)
         this%lateral_nitrogen_flux_col(c) = dom_n_flux(source_fc) + &
              nh4_flux(source_fc) + no3_flux(source_fc)
         this%lateral_phosphorus_flux_col(c) = dom_p_flux(source_fc) + &
              solution_p_flux(source_fc)
         this%lateral_dom_c_flux_col(c) = dom_c_flux(source_fc)
         this%lateral_acetate_c_flux_col(c) = acetate_flux(source_fc)
         this%lateral_dom_n_flux_col(c) = dom_n_flux(source_fc)
         this%lateral_nh4_flux_col(c) = nh4_flux(source_fc)
         this%lateral_no3_flux_col(c) = no3_flux(source_fc)
         this%lateral_dom_p_flux_col(c) = dom_p_flux(source_fc)
         this%lateral_solution_p_flux_col(c) = solution_p_flux(source_fc)
         call gatherColumnState(c, unsaturated_state, saturated_state)
         layer_thickness = col_pp%dz(c,1:nlevdecomp)
         this%additional_carbon_col(c) = microbeMethaneColumnAdditionalCarbon( &
              clampUnitInterval(this%sat_fraction_previous_col(c)), &
              unsaturated_state, saturated_state, layer_thickness)
         do j = 1, nlevdecomp
            if (liquid_fraction_lateral(source_fc,j) >= &
                 MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction) then
               this%dom_porewater_c_col(c,j) = &
                    dom_mobile_fraction_lateral(source_fc,j) * &
                    max(0._r8, col_cs%decomp_cpools_vr(c,j,i_dom)) / &
                    liquid_fraction_lateral(source_fc,j)
               this%mineral_nh4_porewater_col(c,j) = &
                    this%mineral_nh4_mobile_fraction_col(c,j) * &
                    max(0._r8, col_ns%smin_nh4_vr(c,j)) / &
                    liquid_fraction_lateral(source_fc,j)
               this%mineral_no3_porewater_col(c,j) = &
                    max(0._r8, col_ns%smin_no3_vr(c,j)) / &
                    liquid_fraction_lateral(source_fc,j)
            end if
         end do
      end do

    end subroutine applyTopounitLateralAqueousAdvection

    subroutine requireValidLateralAqueousTransport(residual, valid)
      real(r8), intent(in) :: residual
      logical, intent(in) :: valid

      if (.not. valid) then
         write(message,'(a,es24.16)') &
              ' ERROR: invalid bog lateral aqueous transport; residual ', residual
         call endrun(msg=trim(message)//errMsg(__FILE__, __LINE__))
      end if
    end subroutine requireValidLateralAqueousTransport

    subroutine applyTopounitLateralGasDiffusion()
      real(r8) :: lateral_concentration(num_soilc,nlevdecomp)
      real(r8) :: lateral_updated(num_soilc,nlevdecomp)
      real(r8) :: lateral_storage_weight(num_soilc,nlevdecomp)
      real(r8) :: lateral_layer_top(num_soilc,nlevdecomp)
      real(r8) :: lateral_layer_bottom(num_soilc,nlevdecomp)
      real(r8) :: lateral_diffusivity(num_soilc,nlevdecomp)
      real(r8) :: lateral_edge_distance(num_soilc)
      real(r8) :: additional_carbon_before(num_soilc)
      real(r8) :: lateral_residual, c14_lateral_residual
      real(r8) :: partition_fraction, updated_additional_carbon
      integer :: lateral_edge_source(num_soilc), lateral_edge_target(num_soilc)
      integer :: soil_fc_by_topounit(bounds%begt:bounds%endt)
      integer :: edge_count, edge, source_fc, target_fc, target_t, t, partition
      logical :: lateral_valid, duplicate_edge
      logical :: c14_lateral_valid

      if (num_soilc <= 0) return
      soil_fc_by_topounit = 0
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         t = col_pp%topounit(c)
         if (t < bounds%begt .or. t > bounds%endt) cycle
         if (soil_fc_by_topounit(t) /= 0 .and. &
              soil_fc_by_topounit(t) /= source_fc) then
            call endrun(msg=' ERROR: revised methane lateral transport requires one '//&
                 'soil column per connected topounit'//errMsg(__FILE__, __LINE__))
         end if
         soil_fc_by_topounit(t) = source_fc
      end do

      edge_count = 0
      do t = bounds%begt, bounds%endt
         if (.not. top_pp%active(t) .or. soil_fc_by_topounit(t) == 0) cycle
         target_t = top_pp%regional_target_ti(t)
         if (target_t < bounds%begt .or. target_t > bounds%endt .or. &
              target_t == t) cycle
         if (.not. top_pp%active(target_t) .or. &
              top_pp%gridcell(target_t) /= top_pp%gridcell(t)) cycle
         ! Standalone SPRUCE includes a large non-bog boardwalk/fen topounit.
         ! Keep its legacy-compatible gas edge by default, but allow a
         ! diagnostic to retain bog hollow--hummock exchange while excluding
         ! gas transfer into or out of the non-bog unit.
         if (.not. use_microbe_nonbog_lateral_gas_transport) then
            if (.not. top_pp%is_bog(t) .or. .not. top_pp%is_bog(target_t)) cycle
         end if
         if (soil_fc_by_topounit(target_t) == 0 .or. &
              top_pp%lateral_dist(t) <= 0._r8) cycle
         source_fc = soil_fc_by_topounit(t)
         target_fc = soil_fc_by_topounit(target_t)
         duplicate_edge = .false.
         do edge = 1, edge_count
            if ((lateral_edge_source(edge) == source_fc .and. &
                 lateral_edge_target(edge) == target_fc) .or. &
                 (lateral_edge_source(edge) == target_fc .and. &
                 lateral_edge_target(edge) == source_fc)) then
               duplicate_edge = .true.
            end if
         end do
         if (duplicate_edge) cycle
         edge_count = edge_count + 1
         lateral_edge_source(edge_count) = source_fc
         lateral_edge_target(edge_count) = target_fc
         lateral_edge_distance(edge_count) = top_pp%lateral_dist(t)
      end do
      if (edge_count == 0) return

      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         t = col_pp%topounit(c)
         additional_carbon_before(source_fc) = this%additional_carbon_col(c)
         do j = 1, nlevdecomp
            lateral_layer_top(source_fc,j) = top_pp%elevation(t) - col_pp%zi(c,j-1)
            lateral_layer_bottom(source_fc,j) = top_pp%elevation(t) - col_pp%zi(c,j)
         end do
      end do

      do partition = 1, 2
         do gas = 1, microbe_gas_count
            do source_fc = 1, num_soilc
               c = filter_soilc(source_fc)
               fraction = clampUnitInterval(this%sat_fraction_previous_col(c))
               if (partition == 1) then
                  partition_fraction = 1._r8 - fraction
               else
                  partition_fraction = fraction
               end if
               do j = 1, nlevdecomp
                  lateral_storage_weight(source_fc,j) = &
                       max(0._r8, top_pp%wtgcell(col_pp%topounit(c))) * &
                       max(0._r8, col_pp%wttopounit(c)) * partition_fraction * &
                       col_pp%dz(c,j)
                  lateral_diffusivity(source_fc,j) = &
                       legacyFickianLateralGasDiffusivity(gas, col_es%t_soisno(c,j))
                  select case (gas)
                  case (microbe_gas_ch4)
                     if (partition == 1) then
                        lateral_concentration(source_fc,j) = this%conc_ch4_unsat_col(c,j)
                     else
                        lateral_concentration(source_fc,j) = this%conc_ch4_sat_col(c,j)
                     end if
                  case (microbe_gas_o2)
                     if (partition == 1) then
                        lateral_concentration(source_fc,j) = this%conc_o2_unsat_col(c,j)
                     else
                        lateral_concentration(source_fc,j) = this%conc_o2_sat_col(c,j)
                     end if
                  case (microbe_gas_co2)
                     if (partition == 1) then
                        lateral_concentration(source_fc,j) = this%conc_co2_unsat_col(c,j)
                     else
                        lateral_concentration(source_fc,j) = this%conc_co2_sat_col(c,j)
                     end if
                  case (microbe_gas_h2)
                     if (partition == 1) then
                        lateral_concentration(source_fc,j) = this%conc_h2_unsat_col(c,j)
                     else
                        lateral_concentration(source_fc,j) = this%conc_h2_sat_col(c,j)
                     end if
                  end select
               end do
            end do

            call computeMicrobeTopounitLateralDiffusion(lateral_concentration, &
                 lateral_storage_weight, lateral_layer_top, lateral_layer_bottom, &
                 lateral_diffusivity, lateral_edge_source(1:edge_count), &
                 lateral_edge_target(1:edge_count), &
                 lateral_edge_distance(1:edge_count), dt, lateral_updated, &
                 lateral_residual, lateral_valid)
            if (.not. lateral_valid) then
               write(message,'(a,i0,a,i0,a,es24.16)') &
                    ' ERROR: invalid revised methane lateral transport partition ', &
                    partition, ' gas ', gas, ' residual ', lateral_residual
               call endrun(msg=trim(message)//errMsg(__FILE__, __LINE__))
            end if

            do source_fc = 1, num_soilc
               c = filter_soilc(source_fc)
               do j = 1, nlevdecomp
                  select case (gas)
                  case (microbe_gas_ch4)
                     if (partition == 1) then
                        this%conc_ch4_unsat_col(c,j) = lateral_updated(source_fc,j)
                     else
                        this%conc_ch4_sat_col(c,j) = lateral_updated(source_fc,j)
                     end if
                  case (microbe_gas_o2)
                     if (partition == 1) then
                        this%conc_o2_unsat_col(c,j) = lateral_updated(source_fc,j)
                     else
                        this%conc_o2_sat_col(c,j) = lateral_updated(source_fc,j)
                     end if
                  case (microbe_gas_co2)
                     if (partition == 1) then
                        this%conc_co2_unsat_col(c,j) = lateral_updated(source_fc,j)
                     else
                        this%conc_co2_sat_col(c,j) = lateral_updated(source_fc,j)
                     end if
                  case (microbe_gas_h2)
                     if (partition == 1) then
                        this%conc_h2_unsat_col(c,j) = lateral_updated(source_fc,j)
                     else
                        this%conc_h2_sat_col(c,j) = lateral_updated(source_fc,j)
                     end if
                  end select
               end do
            end do

            if (use_c14 .and. (gas == microbe_gas_ch4 .or. gas == microbe_gas_co2)) then
               do source_fc = 1, num_soilc
                  c = filter_soilc(source_fc)
                  do j = 1, nlevdecomp
                     if (gas == microbe_gas_ch4) then
                        if (partition == 1) then
                           lateral_concentration(source_fc,j) = &
                                this%c14_conc_ch4_unsat_col(c,j)
                        else
                           lateral_concentration(source_fc,j) = &
                                this%c14_conc_ch4_sat_col(c,j)
                        end if
                     else
                        if (partition == 1) then
                           lateral_concentration(source_fc,j) = &
                                this%c14_conc_co2_unsat_col(c,j)
                        else
                           lateral_concentration(source_fc,j) = &
                                this%c14_conc_co2_sat_col(c,j)
                        end if
                     end if
                  end do
               end do
               call computeMicrobeTopounitLateralDiffusion(lateral_concentration, &
                    lateral_storage_weight, lateral_layer_top, lateral_layer_bottom, &
                    lateral_diffusivity, lateral_edge_source(1:edge_count), &
                    lateral_edge_target(1:edge_count), lateral_edge_distance(1:edge_count), &
                    dt, lateral_updated, c14_lateral_residual, c14_lateral_valid)
               if (.not. c14_lateral_valid) then
                  write(message,'(a,i0,a,i0,a,es24.16)') &
                       ' ERROR: invalid C14 revised methane lateral transport partition ', &
                       partition, ' gas ', gas, ' residual ', c14_lateral_residual
                  call endrun(msg=trim(message)//errMsg(__FILE__, __LINE__))
               end if
               do source_fc = 1, num_soilc
                  c = filter_soilc(source_fc)
                  if (gas == microbe_gas_ch4) then
                     if (partition == 1) then
                        this%c14_conc_ch4_unsat_col(c,1:nlevdecomp) = &
                             lateral_updated(source_fc,:)
                     else
                        this%c14_conc_ch4_sat_col(c,1:nlevdecomp) = &
                             lateral_updated(source_fc,:)
                     end if
                  else
                     if (partition == 1) then
                        this%c14_conc_co2_unsat_col(c,1:nlevdecomp) = &
                             lateral_updated(source_fc,:)
                     else
                        this%c14_conc_co2_sat_col(c,1:nlevdecomp) = &
                             lateral_updated(source_fc,:)
                     end if
                  end if
               end do
            end if
         end do
      end do

      ! Lateral exchange is internal to the gridcell. Record its signed
      ! column-level carbon transfer separately so ELM's per-column balance
      ! check can distinguish it from an atmospheric surface flux.
      do source_fc = 1, num_soilc
         c = filter_soilc(source_fc)
         fraction = clampUnitInterval(this%sat_fraction_previous_col(c))
         call gatherColumnState(c, unsaturated_state, saturated_state)
         do j = 1, nlevdecomp
            layer_thickness(j) = col_pp%dz(c,j)
            ch4_vars%conc_o2_unsat_col(c,j) = max(0._r8, unsaturated_state(j)%conc_o2)
            ch4_vars%conc_o2_sat_col(c,j) = max(0._r8, saturated_state(j)%conc_o2)
         end do
         updated_additional_carbon = microbeMethaneColumnAdditionalCarbon( &
              fraction, unsaturated_state, saturated_state, layer_thickness)
         this%lateral_carbon_flux_col(c) = this%lateral_carbon_flux_col(c) + &
              (updated_additional_carbon - additional_carbon_before(source_fc)) / dt
         this%additional_carbon_col(c) = updated_additional_carbon
      end do
    end subroutine applyTopounitLateralGasDiffusion

    subroutine reportReactionState(label, state)
      character(len=*), intent(in) :: label
      type(microbe_methane_reaction_state_type), intent(in) :: state

      write(iulog,*) trim(label)//' DOM/acetate/guild C: ', state%dom_c, &
           state%acetate_c, state%acetate_methanogen_c, state%h2_methanogen_c, &
           state%aerobic_methanotroph_c, state%anaerobic_methanotroph_c
      write(iulog,*) trim(label)//' CH4/O2/CO2/H2: ', state%conc_ch4, &
           state%conc_o2, state%conc_co2, state%conc_h2
    end subroutine reportReactionState

    real(r8) function elmAerobicOxygenDemand(column, layer, root_respiration) result(potential_demand)
      ! CH4Mod-compatible potential O2 demand [mol O2 m-3 s-1]. The CTC
      ! potential HR still contains the preceding o_scalar, so divide it off
      ! before forming the new shared stress.
      integer, intent(in) :: column, layer
      real(r8), intent(in) :: root_respiration

      potential_demand = max(0._r8, col_cf%phr_vr(column,layer)) / catomw
      if (col_cf%o_scalar(column,layer) > tiny(1._r8)) then
         potential_demand = potential_demand / col_cf%o_scalar(column,layer)
      end if
      potential_demand = potential_demand + &
           max(0._r8, root_respiration) / &
           (catomw * max(col_pp%dz(column,layer), tiny(1._r8)))
      ! Use the realized NH4-to-NO3 flux after nutrient allocation. The same
      ! flux updates the mineral-N pools; the potential can be larger.
      potential_demand = potential_demand + &
           max(0._r8, col_nf%f_nit_vr(column,layer)) * 2._r8 / 14._r8
    end function elmAerobicOxygenDemand

    subroutine syncLegacyOxygenBridge(column, saturated_fraction, unsaturated, saturated, reactions)
      ! Decomposition and nitrification still consume the CH4Mod oxygen
      ! interface.  In revised mode ch4_vars is only a compatibility carrier;
      ! the legacy CH4 solver is not executed.  Publish the revised O2 state
      ! and a lagged estimate of aerobic demand for the next ELM timestep.
      integer, intent(in) :: column
      real(r8), intent(in) :: saturated_fraction
      type(microbe_methane_reaction_state_type), intent(in) :: unsaturated(nlevdecomp)
      type(microbe_methane_reaction_state_type), intent(in) :: saturated(nlevdecomp)
      type(microbe_methane_reaction_transaction_type), intent(in) :: reactions(nlevdecomp)
      real(r8) :: potential_demand, stress_above_water_table, stress_unsaturated
      real(r8) :: stress_saturated, water_table_fraction
      integer :: layer

      ch4_vars%finundated_col(column) = saturated_fraction
      do layer = 1, nlevdecomp
         potential_demand = elmAerobicOxygenDemand(column, layer, &
              root_respiration_col_vr(column,layer))
         water_table_fraction = layerSaturatedThicknessFraction(column, layer)
         stress_above_water_table = reactions(layer)%unsaturated_rates%oxygen_stress
         stress_saturated = reactions(layer)%saturated_rates%oxygen_stress
         ! finundated describes horizontal surface inundation, whereas ZWT
         ! partitions the remaining area vertically.  CH4Mod retained both
         ! dimensions through jwt.  Preserve that distinction here so the
         ! compatibility O_SCALAR seen by decomposition and nitrification is
         ! not treated as fully aerated below the connected water table.
         stress_unsaturated = (1._r8 - water_table_fraction) * &
              stress_above_water_table + water_table_fraction * stress_saturated

         ! The conservative reaction/transport transactions permit roundoff
         ! down to -state_tolerance. NitrifDenitrifMod subsequently raises
         ! this compatibility concentration to a fractional power, for which
         ! even a tiny negative value is undefined. Publish the physical
         ! nonnegative concentration without altering the transaction state
         ! or its mass-balance accounting.
         ch4_vars%conc_o2_unsat_col(column,layer) = max(0._r8, &
              (1._r8 - water_table_fraction) * unsaturated(layer)%conc_o2 + &
              water_table_fraction * saturated(layer)%conc_o2)
         ch4_vars%conc_o2_sat_col(column,layer) = &
              max(0._r8, saturated(layer)%conc_o2)
         ch4_vars%o2stress_unsat_col(column,layer) = stress_unsaturated
         ch4_vars%o2stress_sat_col(column,layer) = stress_saturated
         ch4_vars%o2_decomp_depth_unsat_col(column,layer) = &
              potential_demand * stress_unsaturated
         ch4_vars%o2_decomp_depth_sat_col(column,layer) = &
              potential_demand * stress_saturated
         this%o2_stress_unsat_col(column,layer) = stress_unsaturated
      end do
    end subroutine syncLegacyOxygenBridge

    subroutine gatherColumnState(column, unsaturated, saturated)
      integer, intent(in) :: column
      type(microbe_methane_reaction_state_type), intent(out) :: unsaturated(nlevdecomp)
      type(microbe_methane_reaction_state_type), intent(out) :: saturated(nlevdecomp)
      integer :: layer
      do layer = 1, nlevdecomp
         unsaturated(layer)%acetate_c = this%acetate_c_unsat_col(column,layer)
         saturated(layer)%acetate_c = this%acetate_c_sat_col(column,layer)
         unsaturated(layer)%acetate_methanogen_c = &
              this%acetate_methanogen_c_unsat_col(column,layer)
         saturated(layer)%acetate_methanogen_c = &
              this%acetate_methanogen_c_sat_col(column,layer)
         unsaturated(layer)%h2_methanogen_c = this%h2_methanogen_c_unsat_col(column,layer)
         saturated(layer)%h2_methanogen_c = this%h2_methanogen_c_sat_col(column,layer)
         unsaturated(layer)%aerobic_methanotroph_c = &
              this%aerobic_methanotroph_c_unsat_col(column,layer)
         saturated(layer)%aerobic_methanotroph_c = &
              this%aerobic_methanotroph_c_sat_col(column,layer)
         unsaturated(layer)%anaerobic_methanotroph_c = &
              this%anaerobic_methanotroph_c_unsat_col(column,layer)
         saturated(layer)%anaerobic_methanotroph_c = &
              this%anaerobic_methanotroph_c_sat_col(column,layer)
         unsaturated(layer)%conc_ch4 = this%conc_ch4_unsat_col(column,layer)
         saturated(layer)%conc_ch4 = this%conc_ch4_sat_col(column,layer)
         unsaturated(layer)%conc_o2 = this%conc_o2_unsat_col(column,layer)
         saturated(layer)%conc_o2 = this%conc_o2_sat_col(column,layer)
         unsaturated(layer)%conc_co2 = this%conc_co2_unsat_col(column,layer)
         saturated(layer)%conc_co2 = this%conc_co2_sat_col(column,layer)
         unsaturated(layer)%conc_h2 = this%conc_h2_unsat_col(column,layer)
         saturated(layer)%conc_h2 = this%conc_h2_sat_col(column,layer)
      end do
    end subroutine gatherColumnState

    subroutine gatherC14ColumnState(column, unsaturated, saturated)
      integer, intent(in) :: column
      type(microbe_methane_reaction_state_type), intent(out) :: unsaturated(nlevdecomp)
      type(microbe_methane_reaction_state_type), intent(out) :: saturated(nlevdecomp)
      integer :: layer

      unsaturated = microbe_methane_reaction_state_type()
      saturated = microbe_methane_reaction_state_type()
      do layer = 1, nlevdecomp
         unsaturated(layer)%acetate_c = this%c14_acetate_c_unsat_col(column,layer)
         saturated(layer)%acetate_c = this%c14_acetate_c_sat_col(column,layer)
         unsaturated(layer)%acetate_methanogen_c = &
              this%c14_acetate_methanogen_c_unsat_col(column,layer)
         saturated(layer)%acetate_methanogen_c = &
              this%c14_acetate_methanogen_c_sat_col(column,layer)
         unsaturated(layer)%h2_methanogen_c = &
              this%c14_h2_methanogen_c_unsat_col(column,layer)
         saturated(layer)%h2_methanogen_c = &
              this%c14_h2_methanogen_c_sat_col(column,layer)
         unsaturated(layer)%aerobic_methanotroph_c = &
              this%c14_aerobic_methanotroph_c_unsat_col(column,layer)
         saturated(layer)%aerobic_methanotroph_c = &
              this%c14_aerobic_methanotroph_c_sat_col(column,layer)
         unsaturated(layer)%anaerobic_methanotroph_c = &
              this%c14_anaerobic_methanotroph_c_unsat_col(column,layer)
         saturated(layer)%anaerobic_methanotroph_c = &
              this%c14_anaerobic_methanotroph_c_sat_col(column,layer)
         unsaturated(layer)%conc_ch4 = this%c14_conc_ch4_unsat_col(column,layer)
         saturated(layer)%conc_ch4 = this%c14_conc_ch4_sat_col(column,layer)
         unsaturated(layer)%conc_co2 = this%c14_conc_co2_unsat_col(column,layer)
         saturated(layer)%conc_co2 = this%c14_conc_co2_sat_col(column,layer)
      end do
    end subroutine gatherC14ColumnState

    subroutine repartitionColumnState(old_sat, new_sat, unsaturated, saturated)
      real(r8), intent(in) :: old_sat, new_sat
      type(microbe_methane_reaction_state_type), intent(inout) :: unsaturated(nlevdecomp)
      type(microbe_methane_reaction_state_type), intent(inout) :: saturated(nlevdecomp)
      integer :: layer
      do layer = 1, nlevdecomp
         call repartitionLocalPair(old_sat, new_sat, unsaturated(layer)%acetate_c, &
              saturated(layer)%acetate_c)
         call repartitionLocalPair(old_sat, new_sat, &
              unsaturated(layer)%acetate_methanogen_c, &
              saturated(layer)%acetate_methanogen_c)
         call repartitionLocalPair(old_sat, new_sat, unsaturated(layer)%h2_methanogen_c, &
              saturated(layer)%h2_methanogen_c)
         call repartitionLocalPair(old_sat, new_sat, &
              unsaturated(layer)%aerobic_methanotroph_c, &
              saturated(layer)%aerobic_methanotroph_c)
         call repartitionLocalPair(old_sat, new_sat, &
              unsaturated(layer)%anaerobic_methanotroph_c, &
              saturated(layer)%anaerobic_methanotroph_c)
         call repartitionLocalPair(old_sat, new_sat, unsaturated(layer)%conc_ch4, &
              saturated(layer)%conc_ch4)
         call repartitionLocalPair(old_sat, new_sat, unsaturated(layer)%conc_o2, &
              saturated(layer)%conc_o2)
         call repartitionLocalPair(old_sat, new_sat, unsaturated(layer)%conc_co2, &
              saturated(layer)%conc_co2)
         call repartitionLocalPair(old_sat, new_sat, unsaturated(layer)%conc_h2, &
              saturated(layer)%conc_h2)
      end do
    end subroutine repartitionColumnState

    subroutine repartitionLocalPair(old_sat, new_sat, unsaturated_value, saturated_value)
      real(r8), intent(in) :: old_sat, new_sat
      real(r8), intent(inout) :: unsaturated_value, saturated_value
      real(r8) :: new_unsaturated, new_saturated
      call repartitionMicrobeMethaneScalar(old_sat, new_sat, unsaturated_value, &
           saturated_value, new_unsaturated, new_saturated)
      unsaturated_value = new_unsaturated
      saturated_value = new_saturated
    end subroutine repartitionLocalPair

    subroutine commitColumnState(column, unsaturated, saturated)
      integer, intent(in) :: column
      type(microbe_methane_reaction_state_type), intent(in) :: unsaturated(nlevdecomp)
      type(microbe_methane_reaction_state_type), intent(in) :: saturated(nlevdecomp)
      integer :: layer
      do layer = 1, nlevdecomp
         this%acetate_c_unsat_col(column,layer) = unsaturated(layer)%acetate_c
         this%acetate_c_sat_col(column,layer) = saturated(layer)%acetate_c
         this%acetate_methanogen_c_unsat_col(column,layer) = &
              unsaturated(layer)%acetate_methanogen_c
         this%acetate_methanogen_c_sat_col(column,layer) = &
              saturated(layer)%acetate_methanogen_c
         this%h2_methanogen_c_unsat_col(column,layer) = unsaturated(layer)%h2_methanogen_c
         this%h2_methanogen_c_sat_col(column,layer) = saturated(layer)%h2_methanogen_c
         this%aerobic_methanotroph_c_unsat_col(column,layer) = &
              unsaturated(layer)%aerobic_methanotroph_c
         this%aerobic_methanotroph_c_sat_col(column,layer) = &
              saturated(layer)%aerobic_methanotroph_c
         this%anaerobic_methanotroph_c_unsat_col(column,layer) = &
              unsaturated(layer)%anaerobic_methanotroph_c
         this%anaerobic_methanotroph_c_sat_col(column,layer) = &
              saturated(layer)%anaerobic_methanotroph_c
         this%conc_ch4_unsat_col(column,layer) = unsaturated(layer)%conc_ch4
         this%conc_ch4_sat_col(column,layer) = saturated(layer)%conc_ch4
         this%conc_o2_unsat_col(column,layer) = unsaturated(layer)%conc_o2
         this%conc_o2_sat_col(column,layer) = saturated(layer)%conc_o2
         this%conc_co2_unsat_col(column,layer) = unsaturated(layer)%conc_co2
         this%conc_co2_sat_col(column,layer) = saturated(layer)%conc_co2
         this%conc_h2_unsat_col(column,layer) = unsaturated(layer)%conc_h2
         this%conc_h2_sat_col(column,layer) = saturated(layer)%conc_h2
      end do
    end subroutine commitColumnState

    subroutine commitC14ColumnState(column, unsaturated, saturated)
      integer, intent(in) :: column
      type(microbe_methane_reaction_state_type), intent(in) :: unsaturated(nlevdecomp)
      type(microbe_methane_reaction_state_type), intent(in) :: saturated(nlevdecomp)
      integer :: layer
      do layer = 1, nlevdecomp
         this%c14_acetate_c_unsat_col(column,layer) = unsaturated(layer)%acetate_c
         this%c14_acetate_c_sat_col(column,layer) = saturated(layer)%acetate_c
         this%c14_acetate_methanogen_c_unsat_col(column,layer) = &
              unsaturated(layer)%acetate_methanogen_c
         this%c14_acetate_methanogen_c_sat_col(column,layer) = &
              saturated(layer)%acetate_methanogen_c
         this%c14_h2_methanogen_c_unsat_col(column,layer) = &
              unsaturated(layer)%h2_methanogen_c
         this%c14_h2_methanogen_c_sat_col(column,layer) = &
              saturated(layer)%h2_methanogen_c
         this%c14_aerobic_methanotroph_c_unsat_col(column,layer) = &
              unsaturated(layer)%aerobic_methanotroph_c
         this%c14_aerobic_methanotroph_c_sat_col(column,layer) = &
              saturated(layer)%aerobic_methanotroph_c
         this%c14_anaerobic_methanotroph_c_unsat_col(column,layer) = &
              unsaturated(layer)%anaerobic_methanotroph_c
         this%c14_anaerobic_methanotroph_c_sat_col(column,layer) = &
              saturated(layer)%anaerobic_methanotroph_c
         this%c14_conc_ch4_unsat_col(column,layer) = unsaturated(layer)%conc_ch4
         this%c14_conc_ch4_sat_col(column,layer) = saturated(layer)%conc_ch4
         this%c14_conc_co2_unsat_col(column,layer) = unsaturated(layer)%conc_co2
         this%c14_conc_co2_sat_col(column,layer) = saturated(layer)%conc_co2
      end do
    end subroutine commitC14ColumnState

    subroutine scaleC14ColumnState(state, factor)
      type(microbe_methane_reaction_state_type), intent(inout) :: state(nlevdecomp)
      real(r8), intent(in) :: factor
      integer :: layer
      do layer = 1, nlevdecomp
         state(layer)%acetate_c = state(layer)%acetate_c * factor
         state(layer)%acetate_methanogen_c = &
              state(layer)%acetate_methanogen_c * factor
         state(layer)%h2_methanogen_c = state(layer)%h2_methanogen_c * factor
         state(layer)%aerobic_methanotroph_c = &
              state(layer)%aerobic_methanotroph_c * factor
         state(layer)%anaerobic_methanotroph_c = &
              state(layer)%anaerobic_methanotroph_c * factor
         state(layer)%conc_ch4 = state(layer)%conc_ch4 * factor
         state(layer)%conc_co2 = state(layer)%conc_co2 * factor
      end do
    end subroutine scaleC14ColumnState

    real(r8) function layerLiquidSaturation(column, layer) result(value)
      integer, intent(in) :: column, layer
      real(r8) :: porosity, liquid_volume
      porosity = max(soilstate_vars%watsat_col(column,layer), tiny(1._r8))
      liquid_volume = max(0._r8, col_ws%h2osoi_liq(column,layer)) / &
           (denh2o * max(col_pp%dz(column,layer), tiny(1._r8)))
      value = clampUnitInterval(liquid_volume / porosity)
    end function layerLiquidSaturation

    real(r8) function layerThawedFraction(column, layer) result(value)
      integer, intent(in) :: column, layer
      real(r8) :: liquid_volume, ice_volume
      liquid_volume = max(0._r8, col_ws%h2osoi_liq(column,layer)) / denh2o
      ice_volume = max(0._r8, col_ws%h2osoi_ice(column,layer)) / denice
      if (liquid_volume + ice_volume > tiny(1._r8)) then
         value = clampUnitInterval(liquid_volume / (liquid_volume + ice_volume))
      else
         value = 0._r8
      end if
    end function layerThawedFraction

    real(r8) function layerSaturatedThicknessFraction(column, layer) result(value)
      integer, intent(in) :: column, layer
      real(r8) :: layer_top, layer_bottom, water_table_depth
      layer_top = col_pp%zi(column,layer-1)
      layer_bottom = col_pp%zi(column,layer)
      water_table_depth = max(0._r8, soilhydrology_vars%zwt_col(column))
      value = clampUnitInterval((layer_bottom - max(layer_top, water_table_depth)) / &
           max(layer_bottom - layer_top, tiny(1._r8)))
    end function layerSaturatedThicknessFraction

    pure real(r8) function soilMoistureResponse(soil_water_potential, saturated_suction, &
         minimum_potential) result(value)
      real(r8), intent(in) :: soil_water_potential, saturated_suction, minimum_potential
      real(r8) :: wet_potential, bounded_potential, denominator
      wet_potential = -abs(saturated_suction) * 9.8e-6_r8
      if (minimum_potential >= 0._r8 .or. wet_potential >= 0._r8 .or. &
           minimum_potential >= wet_potential) then
         value = 0._r8
         return
      end if
      bounded_potential = min(wet_potential, max(minimum_potential, soil_water_potential))
      denominator = log(minimum_potential / wet_potential)
      value = clampUnitInterval(log(minimum_potential / bounded_potential) / denominator)
    end function soilMoistureResponse

    pure real(r8) function atmosphericPartialPressure(forcing, pressure, fallback_mixing_ratio) &
         result(value)
      real(r8), intent(in) :: forcing, pressure, fallback_mixing_ratio
      if (ieee_is_finite(forcing) .and. forcing > 0._r8) then
         value = forcing
      else if (ieee_is_finite(pressure) .and. pressure > 0._r8) then
         value = pressure * fallback_mixing_ratio
      else
         value = -1._r8
      end if
    end function atmosphericPartialPressure

    pure real(r8) function validRootFraction(value_in) result(value)
      real(r8), intent(in) :: value_in
      if (ieee_is_finite(value_in) .and. value_in >= 0._r8 .and. value_in <= 1._r8) then
         value = value_in
      else
         ! Missing patch roots denote a genuinely unvegetated column for this
         ! pathway, not an arbitrarily large aerenchyma conductance.
         value = 0._r8
      end if
    end function validRootFraction

    subroutine gasTransportProperties(column, layer, gas_index, saturated_partition, &
         capacity, transport_diffusivity)
      ! Recast ELM's CH4Mod gas/aqueous diffusion formulation onto the
      ! revised backend's conserved bulk-soil gas inventories. capacity maps
      ! gas-equivalent mobile concentration to bulk inventory. Aqueous
      ! diffusivity is multiplied by Henry solubility so every layer's flux
      ! is driven by the same gas-equivalent concentration.
      integer, intent(in) :: column, layer, gas_index
      logical, intent(in) :: saturated_partition
      real(r8), intent(out) :: capacity, transport_diffusivity
      real(r8) :: porosity, water_filled_fraction, liquid_fraction
      real(r8) :: air_fraction, relative_air_fraction, thawed_fraction
      real(r8) :: henry_solubility, organic_fraction, soil_structure_factor
      real(r8) :: aqueous_diffusivity, water_table_fraction
      real(r8) :: dry_capacity, dry_diffusivity
      real(r8) :: wet_capacity, wet_diffusivity, wet_fraction

      if (.not. use_elm_microbe_methane_transport) then
         ! Reproduce the active CLM-Microbe Fickian coefficient and its
         ! direct concentration-gradient basis in both area partitions.
         ! The source labels Fick_D_w as cm2 s-1 but multiplies it by 1e-3
         ! in the vertical equation; preserve that executed arithmetic here.
         capacity = 1._r8
         transport_diffusivity = legacyFickianGasDiffusivity(gas_index, &
              col_es%t_soisno(column,layer))
         return
      end if

      porosity = max(soilstate_vars%watsat_col(column,layer), tiny(1._r8))
      water_filled_fraction = min(porosity, max(0._r8, &
           col_ws%h2osoi_vol(column,layer)))
      thawed_fraction = layerThawedFraction(column, layer)
      liquid_fraction = water_filled_fraction * thawed_fraction
      air_fraction = max(0._r8, porosity - water_filled_fraction)
      henry_solubility = henryDimensionlessSolubility( &
           col_es%t_soisno(column,layer), gas_index)
      water_table_fraction = layerSaturatedThicknessFraction(column, layer)

      ! First form the two physical endpoint properties. The dry endpoint
      ! retains the diagnosed air- and water-filled pore volumes; the wet
      ! endpoint fills the thawed pore volume with water. A layer intersected
      ! by ZWT carries these pathways in parallel, so both storage capacity
      ! and vertical conductance are area weighted by the submerged thickness
      ! fraction. Do not switch the entire layer to aqueous transport merely
      ! because its bottom edge touches the water table.
      if (air_fraction > 0._r8) then
         relative_air_fraction = clampUnitInterval(air_fraction / porosity)
         if (ParamsShareInst%organic_max > 0._r8) then
            organic_fraction = clampUnitInterval( &
                 soilstate_vars%cellorg_col(column,layer) / ParamsShareInst%organic_max)
         else
            organic_fraction = 1._r8
         end if
         soil_structure_factor = organic_fraction * &
              relative_air_fraction**(10._r8/3._r8) / porosity**2 + &
              (1._r8 - organic_fraction) * air_fraction**2 * &
              relative_air_fraction**(3._r8 / &
              max(soilstate_vars%bsw_col(column,layer), tiny(1._r8)))
         dry_capacity = air_fraction + liquid_fraction * henry_solubility
         dry_diffusivity = referenceGasDiffusivity(gas_index, &
              col_es%t_soisno(column,layer)) * soil_structure_factor * &
              CH4ParamsInst%scale_factor_gasdiff
      else
         dry_capacity = liquid_fraction * henry_solubility
         aqueous_diffusivity = microbeMethaneEffectiveAqueousDiffusivity( &
              referenceAqueousDiffusivity(gas_index), col_es%t_soisno(column,layer), &
              porosity**CH4ParamsInst%satpow * thawed_fraction, &
              MicrobeMethaneParamsInst) * CH4ParamsInst%scale_factor_liqdiff
         dry_diffusivity = aqueous_diffusivity * henry_solubility
      end if

      liquid_fraction = porosity * thawed_fraction
      wet_capacity = liquid_fraction * henry_solubility
      aqueous_diffusivity = microbeMethaneEffectiveAqueousDiffusivity( &
           referenceAqueousDiffusivity(gas_index), col_es%t_soisno(column,layer), &
           porosity**CH4ParamsInst%satpow * thawed_fraction, &
           MicrobeMethaneParamsInst) * CH4ParamsInst%scale_factor_liqdiff
      wet_diffusivity = aqueous_diffusivity * henry_solubility

      if (saturated_partition) then
         wet_fraction = 1._r8
      else
         wet_fraction = clampUnitInterval(water_table_fraction)
      end if
      capacity = (1._r8 - wet_fraction) * dry_capacity + wet_fraction * wet_capacity
      transport_diffusivity = (1._r8 - wet_fraction) * dry_diffusivity + &
           wet_fraction * wet_diffusivity

      ! Preserve the physical zero for a fully frozen mobile phase. The
      ! transport kernel treats zero-capacity layers as closed control volumes
      ! and retains their bulk inventory until a mobile phase reappears.
      capacity = max(capacity, 0._r8)
      transport_diffusivity = max(0._r8, transport_diffusivity)
    end subroutine gasTransportProperties

    real(r8) function ch4PorewaterConcentration(column, layer, saturated_partition, &
         bulk_inventory) result(value)
      ! Diagnose dissolved CH4 per liquid-water volume without changing the
      ! prognostic inventory or the selected transport formulation. The gas-
      ! equivalent concentration is bulk_inventory / capacity and dissolved
      ! concentration is Henry_solubility times that value.
      integer, intent(in) :: column, layer
      logical, intent(in) :: saturated_partition
      real(r8), intent(in) :: bulk_inventory
      real(r8) :: porosity, water_filled_fraction, liquid_fraction
      real(r8) :: air_fraction, thawed_fraction, henry_solubility, capacity
      real(r8) :: water_table_fraction

      value = 0._r8
      if (bulk_inventory <= 0._r8) return
      porosity = max(soilstate_vars%watsat_col(column,layer), tiny(1._r8))
      thawed_fraction = layerThawedFraction(column, layer)
      if (saturated_partition) then
         liquid_fraction = porosity * thawed_fraction
         air_fraction = 0._r8
      else
         water_table_fraction = layerSaturatedThicknessFraction(column, layer)
         water_filled_fraction = min(porosity, max(0._r8, &
              col_ws%h2osoi_vol(column,layer)))
         liquid_fraction = ((1._r8 - water_table_fraction) * water_filled_fraction + &
              water_table_fraction * porosity) * thawed_fraction
         air_fraction = (1._r8 - water_table_fraction) * &
              max(0._r8, porosity - water_filled_fraction)
      end if
      if (liquid_fraction < &
           MicrobeMethaneParamsInst%aqueous_solute_min_liquid_fraction) return
      henry_solubility = henryDimensionlessSolubility( &
           col_es%t_soisno(column,layer), microbe_gas_ch4)
      capacity = air_fraction + liquid_fraction * henry_solubility
      if (capacity <= tiny(1._r8)) return
      value = henry_solubility * bulk_inventory / capacity
    end function ch4PorewaterConcentration

    pure real(r8) function legacyFickianGasDiffusivity(gas_index, temperature) result(value)
      integer, intent(in) :: gas_index
      real(r8), intent(in) :: temperature
      real(r8) :: source_fick_d_w

      select case (gas_index)
      case (microbe_gas_ch4)
         source_fick_d_w = 1.49e-5_r8
      case (microbe_gas_o2)
         source_fick_d_w = 2.10e-5_r8
      case (microbe_gas_co2)
         source_fick_d_w = 1.92e-5_r8
      case (microbe_gas_h2)
         source_fick_d_w = 4.50e-5_r8
      case default
         source_fick_d_w = 0._r8
      end select
      value = source_fick_d_w * 1.e-3_r8 * &
           MicrobeMethaneParamsInst%aqueous_gas_diffusion_multiplier * &
           (max(0._r8, temperature) / &
           MicrobeMethaneParamsInst%aqueous_diffusion_t_ref) ** &
           MicrobeMethaneParamsInst%aqueous_diffusion_temperature_exponent
    end function legacyFickianGasDiffusivity

    pure real(r8) function legacyFickianLateralGasDiffusivity(gas_index, temperature) &
         result(value)
      integer, intent(in) :: gas_index
      real(r8), intent(in) :: temperature
      ! The source's lateral HUM_HOL equation uses 1e-4 where its vertical
      ! equation uses 1e-3. Preserve that factor-of-ten distinction.
      value = 0.1_r8 * legacyFickianGasDiffusivity(gas_index, temperature)
    end function legacyFickianLateralGasDiffusivity

    pure real(r8) function legacyFickianAcetateDiffusivity(temperature) result(value)
      real(r8), intent(in) :: temperature
      value = MicrobeMethaneParamsInst%dom_diffusivity * &
           (max(0._r8, temperature) / &
           MicrobeMethaneParamsInst%aqueous_diffusion_t_ref) ** &
           MicrobeMethaneParamsInst%aqueous_diffusion_temperature_exponent
    end function legacyFickianAcetateDiffusivity

    pure real(r8) function legacyFickianSurfaceConductance(top_diffusivity, &
         top_layer_thickness, top_temperature) result(value)
      real(r8), intent(in) :: top_diffusivity, top_layer_thickness, top_temperature
      value = 0._r8
      if (top_temperature < MicrobeMethaneParamsInst%transport_thaw_threshold) return
      if (top_diffusivity <= 0._r8 .or. top_layer_thickness <= 0._r8) return
      value = top_diffusivity / max(0.5_r8 * top_layer_thickness, tiny(1._r8))
    end function legacyFickianSurfaceConductance

    pure real(r8) function referenceAqueousDiffusivity(gas_index) result(value)
      integer, intent(in) :: gas_index
      real(r8) :: temperature_c
      temperature_c = MicrobeMethaneParamsInst%aqueous_diffusion_t_ref - 273.15_r8
      if (gas_index <= microbe_gas_co2) then
         value = max(0._r8, d_con_w(gas_index,1) + &
              d_con_w(gas_index,2) * temperature_c + &
              d_con_w(gas_index,3) * temperature_c**2) * 1.e-9_r8
      else
         ! ELM's shared table currently stops at CO2. This non-tunable H2
         ! physical constant is the CLM-SPRUCE Fick_D_w(4) value in SI.
         value = 4.5e-9_r8
      end if
    end function referenceAqueousDiffusivity

    pure real(r8) function henryEquilibriumConcentration(pressure_pa, temperature, &
         gas_index) result(value)
      real(r8), intent(in) :: pressure_pa, temperature
      integer, intent(in) :: gas_index
      real(r8) :: coefficient, reference_henry
      if (temperature <= 0._r8) then
         value = 0._r8
         return
      end if
      if (gas_index <= microbe_gas_co2) then
         coefficient = c_h_inv(gas_index)
         reference_henry = kh_theta(gas_index)
      else
         ! H2 counterparts of ELM's shared CH4/O2/CO2 constants.
         coefficient = 500._r8
         reference_henry = 1282.1_r8
      end if
      value = max(0._r8, pressure_pa) / 101325._r8 * 1000._r8 / &
           (reference_henry * exp(-coefficient * &
           (1._r8 / temperature - 1._r8 / kh_tbase)))
    end function henryEquilibriumConcentration

    pure real(r8) function henryDimensionlessSolubility(temperature, gas_index) result(value)
      real(r8), intent(in) :: temperature
      integer, intent(in) :: gas_index
      real(r8), parameter :: rgas_liter_atm = 0.0821_r8
      real(r8) :: coefficient, inverse_henry
      if (temperature <= 0._r8) then
         value = 0._r8
         return
      end if
      if (gas_index <= microbe_gas_co2) then
         coefficient = c_h_inv(gas_index)
         inverse_henry = kh_theta(gas_index) * exp(-coefficient * &
              (1._r8 / temperature - 1._r8 / kh_tbase))
      else
         coefficient = 500._r8
         inverse_henry = 1282.1_r8 * exp(-coefficient * &
              (1._r8 / temperature - 1._r8 / kh_tbase))
      end if
      value = max(0._r8, temperature * rgas_liter_atm / inverse_henry)
    end function henryDimensionlessSolubility

    pure real(r8) function atmosphericGasConcentration(pressure_pa, temperature) result(value)
      real(r8), intent(in) :: pressure_pa, temperature
      if (pressure_pa <= 0._r8 .or. temperature <= 0._r8) then
         value = 0._r8
      else
         ! rgas is J K-1 kmol-1; convert the result from kmol to mol.
         value = 1000._r8 * pressure_pa / (rgas * temperature)
      end if
    end function atmosphericGasConcentration

    real(r8) function surfaceConductance(column, gas_index, saturated_partition, &
         atmospheric_conductance, top_diffusivity) result(value)
      integer, intent(in) :: column, gas_index
      logical, intent(in) :: saturated_partition
      real(r8), intent(in) :: atmospheric_conductance, top_diffusivity
      real(r8) :: resistance, snow_diffusivity, pond_diffusivity
      real(r8) :: air_fraction, water_fraction, ice_fraction, fluid_fraction
      real(r8) :: pond_depth, henry_solubility
      integer :: snow_layer
      value = 0._r8
      if (atmospheric_conductance <= 0._r8 .or. top_diffusivity <= 0._r8) return
      resistance = 1._r8 / atmospheric_conductance + &
           0.5_r8 * col_pp%dz(column,1) / top_diffusivity

      do snow_layer = col_pp%snl(column) + 1, 0
         if (col_pp%dz(column,snow_layer) <= 0._r8) cycle
         ice_fraction = max(0._r8, col_ws%h2osoi_ice(column,snow_layer)) / &
              (denice * col_pp%dz(column,snow_layer))
         water_fraction = max(0._r8, col_ws%h2osoi_liq(column,snow_layer)) / &
              (denh2o * col_pp%dz(column,snow_layer))
         air_fraction = max(0._r8, 1._r8 - ice_fraction - water_fraction)
         fluid_fraction = air_fraction + water_fraction
         if (air_fraction > 0.05_r8 .and. fluid_fraction > tiny(1._r8)) then
            snow_diffusivity = referenceGasDiffusivity(gas_index, &
                 col_es%t_soisno(column,snow_layer)) * &
                 (air_fraction / fluid_fraction)**(10._r8/3._r8) / fluid_fraction**2 * &
                 CH4ParamsInst%scale_factor_gasdiff
         else
            henry_solubility = henryDimensionlessSolubility( &
                 col_es%t_soisno(column,snow_layer), gas_index)
            snow_diffusivity = microbeMethaneEffectiveAqueousDiffusivity( &
                 referenceAqueousDiffusivity(gas_index), &
                 col_es%t_soisno(column,snow_layer), &
                 water_fraction**CH4ParamsInst%satpow, MicrobeMethaneParamsInst) * &
                 CH4ParamsInst%scale_factor_liqdiff * henry_solubility
         end if
         if (snow_diffusivity <= 0._r8) return
         resistance = resistance + col_pp%dz(column,snow_layer) / snow_diffusivity
      end do

      if (saturated_partition .and. col_ws%frac_h2osfc(column) > 0._r8 .and. &
           col_ws%h2osfc(column) > 0._r8) then
         if (col_es%t_h2osfc(column) < MicrobeMethaneParamsInst%transport_thaw_threshold) return
         pond_depth = col_ws%h2osfc(column) / denh2o / col_ws%frac_h2osfc(column)
         henry_solubility = henryDimensionlessSolubility( &
              col_es%t_h2osfc(column), gas_index)
         pond_diffusivity = microbeMethaneEffectiveAqueousDiffusivity( &
              referenceAqueousDiffusivity(gas_index), col_es%t_h2osfc(column), &
              1._r8, MicrobeMethaneParamsInst) * &
              CH4ParamsInst%scale_factor_liqdiff * henry_solubility
         if (pond_diffusivity <= 0._r8) return
         resistance = resistance + pond_depth / pond_diffusivity
      end if
      if (resistance > 0._r8) value = 1._r8 / resistance
    end function surfaceConductance

    pure real(r8) function referenceGasDiffusivity(gas_index, temperature) result(value)
      integer, intent(in) :: gas_index
      real(r8), intent(in) :: temperature
      real(r8) :: temperature_c
      temperature_c = temperature - tfrz
      if (gas_index <= microbe_gas_co2) then
         value = max(0._r8, d_con_g(gas_index,1) + &
              d_con_g(gas_index,2) * temperature_c) * 1.e-4_r8
      else
         ! H2 molecular diffusivity in air near standard temperature (m2 s-1).
         value = 6.11e-5_r8 * (max(temperature, 1._r8) / 298._r8)**1.75_r8
      end if
    end function referenceGasDiffusivity

    pure real(r8) function clampUnitInterval(value) result(clamped)
      real(r8), intent(in) :: value
      clamped = min(1._r8, max(0._r8, value))
    end function clampUnitInterval

  end subroutine Advance

  subroutine UpdateAdditionalCarbon(this, bounds)
    ! Keep the derived storage term valid before the first balance check and
    ! immediately after restart. DOM is not included because ELM already
    ! carries it in the authoritative decomposition pools.
    use elm_varpar, only : nlevdecomp
    use ColumnType, only : col_pp
    use MicrobeMethaneReactionMod, only : microbe_methane_reaction_state_type
    use MicrobeMethaneStateUpdateMod, only : microbeMethaneColumnAdditionalCarbon

    class(microbe_methane_type) :: this
    type(bounds_type), intent(in) :: bounds
    type(microbe_methane_reaction_state_type) :: unsaturated_state(nlevdecomp)
    type(microbe_methane_reaction_state_type) :: saturated_state(nlevdecomp)
    real(r8) :: layer_thickness(nlevdecomp)
    integer :: c, j

    this%additional_carbon_col(bounds%begc:bounds%endc) = 0._r8
    do c = bounds%begc, bounds%endc
       if (.not. (col_pp%is_soil(c) .or. col_pp%is_crop(c))) cycle
       do j = 1, nlevdecomp
          unsaturated_state(j)%acetate_c = this%acetate_c_unsat_col(c,j)
          saturated_state(j)%acetate_c = this%acetate_c_sat_col(c,j)
          unsaturated_state(j)%acetate_methanogen_c = &
               this%acetate_methanogen_c_unsat_col(c,j)
          saturated_state(j)%acetate_methanogen_c = &
               this%acetate_methanogen_c_sat_col(c,j)
          unsaturated_state(j)%h2_methanogen_c = this%h2_methanogen_c_unsat_col(c,j)
          saturated_state(j)%h2_methanogen_c = this%h2_methanogen_c_sat_col(c,j)
          unsaturated_state(j)%aerobic_methanotroph_c = &
               this%aerobic_methanotroph_c_unsat_col(c,j)
          saturated_state(j)%aerobic_methanotroph_c = &
               this%aerobic_methanotroph_c_sat_col(c,j)
          unsaturated_state(j)%anaerobic_methanotroph_c = &
               this%anaerobic_methanotroph_c_unsat_col(c,j)
          saturated_state(j)%anaerobic_methanotroph_c = &
               this%anaerobic_methanotroph_c_sat_col(c,j)
          unsaturated_state(j)%conc_ch4 = this%conc_ch4_unsat_col(c,j)
          saturated_state(j)%conc_ch4 = this%conc_ch4_sat_col(c,j)
          unsaturated_state(j)%conc_o2 = this%conc_o2_unsat_col(c,j)
          saturated_state(j)%conc_o2 = this%conc_o2_sat_col(c,j)
          unsaturated_state(j)%conc_co2 = this%conc_co2_unsat_col(c,j)
          saturated_state(j)%conc_co2 = this%conc_co2_sat_col(c,j)
          unsaturated_state(j)%conc_h2 = this%conc_h2_unsat_col(c,j)
          saturated_state(j)%conc_h2 = this%conc_h2_sat_col(c,j)
          layer_thickness(j) = col_pp%dz(c,j)
       end do
       this%additional_carbon_col(c) = microbeMethaneColumnAdditionalCarbon( &
            this%sat_fraction_previous_col(c), unsaturated_state, saturated_state, &
            layer_thickness)
    end do
  end subroutine UpdateAdditionalCarbon

  subroutine Restart(this, bounds, ncid, flag)
    use ncdio_pio, only : ncd_double
    use restUtilMod, only : restartvar
    use elm_varctl, only : nsrest, nsrStartup
    use elm_varcon, only : c14ratio
    use abortutils, only : endrun
    use shr_log_mod, only : errMsg => shr_log_errMsg

    class(microbe_methane_type) :: this
    type(bounds_type), intent(in) :: bounds
    type(file_desc_t), intent(inout) :: ncid
    character(len=*), intent(in) :: flag
    logical :: readvar

    if (.not. use_microbe_methane .or. use_legacy_ch4_with_microbe) return
    call restart_state('MM_ACETATE_C_UNSAT', 'gC/m^3', this%acetate_c_unsat_col)
    call restart_state('MM_ACETATE_C_SAT', 'gC/m^3', this%acetate_c_sat_col)
    call restart_state('MM_ACET_METH_C_UNSAT', 'gC/m^3', this%acetate_methanogen_c_unsat_col)
    call restart_state('MM_ACET_METH_C_SAT', 'gC/m^3', this%acetate_methanogen_c_sat_col)
    call restart_state('MM_H2_METH_C_UNSAT', 'gC/m^3', this%h2_methanogen_c_unsat_col)
    call restart_state('MM_H2_METH_C_SAT', 'gC/m^3', this%h2_methanogen_c_sat_col)
    call restart_state('MM_AER_METHANOTROPH_C_UNSAT', 'gC/m^3', this%aerobic_methanotroph_c_unsat_col)
    call restart_state('MM_AER_METHANOTROPH_C_SAT', 'gC/m^3', this%aerobic_methanotroph_c_sat_col)
    call restart_state('MM_ANAER_METHANOTROPH_C_UNSAT', 'gC/m^3', this%anaerobic_methanotroph_c_unsat_col)
    call restart_state('MM_ANAER_METHANOTROPH_C_SAT', 'gC/m^3', this%anaerobic_methanotroph_c_sat_col)
    call restart_state('MM_CONC_CH4_UNSAT', 'mol/m^3', this%conc_ch4_unsat_col)
    call restart_state('MM_CONC_CH4_SAT', 'mol/m^3', this%conc_ch4_sat_col)
    call restart_state('MM_CONC_O2_UNSAT', 'mol/m^3', this%conc_o2_unsat_col)
    call restart_state('MM_CONC_O2_SAT', 'mol/m^3', this%conc_o2_sat_col)
    call restart_state('MM_CONC_CO2_UNSAT', 'mol/m^3', this%conc_co2_unsat_col)
    call restart_state('MM_CONC_CO2_SAT', 'mol/m^3', this%conc_co2_sat_col)
    call restart_state('MM_CONC_H2_UNSAT', 'mol/m^3', this%conc_h2_unsat_col)
    call restart_state('MM_CONC_H2_SAT', 'mol/m^3', this%conc_h2_sat_col)
    if (use_c14) then
       call restart_c14_state('C14_MM_ACETATE_C_UNSAT', 'gC14/m^3', &
            this%c14_acetate_c_unsat_col, this%acetate_c_unsat_col)
       call restart_c14_state('C14_MM_ACETATE_C_SAT', 'gC14/m^3', &
            this%c14_acetate_c_sat_col, this%acetate_c_sat_col)
       call restart_c14_state('C14_MM_ACET_METH_C_UNSAT', 'gC14/m^3', &
            this%c14_acetate_methanogen_c_unsat_col, this%acetate_methanogen_c_unsat_col)
       call restart_c14_state('C14_MM_ACET_METH_C_SAT', 'gC14/m^3', &
            this%c14_acetate_methanogen_c_sat_col, this%acetate_methanogen_c_sat_col)
       call restart_c14_state('C14_MM_H2_METH_C_UNSAT', 'gC14/m^3', &
            this%c14_h2_methanogen_c_unsat_col, this%h2_methanogen_c_unsat_col)
       call restart_c14_state('C14_MM_H2_METH_C_SAT', 'gC14/m^3', &
            this%c14_h2_methanogen_c_sat_col, this%h2_methanogen_c_sat_col)
       call restart_c14_state('C14_MM_AER_METHANOTROPH_C_UNSAT', 'gC14/m^3', &
            this%c14_aerobic_methanotroph_c_unsat_col, this%aerobic_methanotroph_c_unsat_col)
       call restart_c14_state('C14_MM_AER_METHANOTROPH_C_SAT', 'gC14/m^3', &
            this%c14_aerobic_methanotroph_c_sat_col, this%aerobic_methanotroph_c_sat_col)
       call restart_c14_state('C14_MM_ANAER_METHANOTROPH_C_UNSAT', 'gC14/m^3', &
            this%c14_anaerobic_methanotroph_c_unsat_col, this%anaerobic_methanotroph_c_unsat_col)
       call restart_c14_state('C14_MM_ANAER_METHANOTROPH_C_SAT', 'gC14/m^3', &
            this%c14_anaerobic_methanotroph_c_sat_col, this%anaerobic_methanotroph_c_sat_col)
       call restart_c14_state('C14_MM_CONC_CH4_UNSAT', 'molC14/m^3', &
            this%c14_conc_ch4_unsat_col, this%conc_ch4_unsat_col)
       call restart_c14_state('C14_MM_CONC_CH4_SAT', 'molC14/m^3', &
            this%c14_conc_ch4_sat_col, this%conc_ch4_sat_col)
       call restart_c14_state('C14_MM_CONC_CO2_UNSAT', 'molC14/m^3', &
            this%c14_conc_co2_unsat_col, this%conc_co2_unsat_col)
       call restart_c14_state('C14_MM_CONC_CO2_SAT', 'molC14/m^3', &
            this%c14_conc_co2_sat_col, this%conc_co2_sat_col)
    end if
    call restartvar(ncid=ncid, flag=flag, varname='MM_SAT_FRACTION_PREVIOUS', xtype=ncd_double, &
         dim1name='column', long_name='previous revised-methane saturated-area fraction', units='1', &
         readvar=readvar, interpinic_flag='interp', data=this%sat_fraction_previous_col)
    call require_state_on_restart('MM_SAT_FRACTION_PREVIOUS', readvar)
    if (flag == 'read') call this%UpdateAdditionalCarbon(bounds)

  contains
    subroutine restart_state(name, units, field)
      character(len=*), intent(in) :: name, units
      real(r8), pointer, intent(inout) :: field(:,:)
      call restartvar(ncid=ncid, flag=flag, varname=name, xtype=ncd_double, &
           dim1name='column', dim2name='levgrnd', switchdim=.true., &
           long_name='revised microbial methane prognostic state', units=units, &
           readvar=readvar, interpinic_flag='interp', data=field)
      call require_state_on_restart(name, readvar)
    end subroutine restart_state

    subroutine restart_c14_state(name, units, field, bulk_field)
      character(len=*), intent(in) :: name, units
      real(r8), pointer, intent(inout) :: field(:,:)
      real(r8), pointer, intent(in) :: bulk_field(:,:)
      call restartvar(ncid=ncid, flag=flag, varname=name, xtype=ncd_double, &
           dim1name='column', dim2name='levgrnd', switchdim=.true., &
           long_name='revised microbial methane C14 prognostic state', units=units, &
           readvar=readvar, interpinic_flag='interp', data=field)
      if (flag == 'read' .and. .not. readvar) then
         call endrun(msg=' ERROR: C14 runs require a C14 restart; revised methane state is missing: '// &
              trim(name)//'. Begin the C14 experiment from a cold start.'// &
              errMsg(__FILE__, __LINE__))
      end if
    end subroutine restart_c14_state

    subroutine require_state_on_restart(name, was_read)
      character(len=*), intent(in) :: name
      logical, intent(in) :: was_read

      if (flag == 'read' .and. nsrest /= nsrStartup .and. .not. was_read) then
         call endrun(msg=' ERROR: revised methane restart is missing required state: '//trim(name)//&
              '. A legacy restart cannot be continued or branched as revised methane.'//&
              errMsg(__FILE__, __LINE__))
      end if
    end subroutine require_state_on_restart
  end subroutine Restart

end module MicrobeMethaneMod
