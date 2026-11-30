module PeatlandCanopyFluxesMod

  ! Numerical building blocks for the peatland multi-canopy flux solve.
  !
  ! The coupled driver will evaluate nonlinear leaf and lower-surface fluxes,
  ! then use the routines here to (1) close the shared canopy-air heat and
  ! moisture balances and (2) take a bounded, damped Newton step in the layer
  ! temperatures. Keeping these algebraic operations separate makes it
  ! possible to test them before replacing the legacy patch-local solve.

  use shr_kind_mod, only : r8 => shr_kind_r8
  use abortutils, only : endrun

  implicit none
  private

  public :: solve_shared_canopy_air
  public :: update_multicanopy_temperatures
  public :: multicanopy_iteration_converged
  public :: find_paired_bog_topounits

contains

  subroutine find_paired_bog_topounits(num_topounits, active, is_bog, &
       has_peat, area_weight, elevation, pair_found, hollow_position, &
       hummock_position)

    ! Identify an unambiguous hummock/hollow pair within one gridcell.
    ! Fen and upland topounits are deliberately ignored. The multi-canopy
    ! pathway is disabled when fewer or more than two active peat-bearing bog
    ! units are present, or when their elevations do not distinguish them.
    ! Returned positions refer to the caller's local gridcell slice.

    integer , intent(in)  :: num_topounits
    logical , intent(in)  :: active(:)
    logical , intent(in)  :: is_bog(:)
    logical , intent(in)  :: has_peat(:)
    real(r8), intent(in)  :: area_weight(:)
    real(r8), intent(in)  :: elevation(:)
    logical , intent(out) :: pair_found
    integer , intent(out) :: hollow_position
    integer , intent(out) :: hummock_position

    integer :: candidate_count
    integer :: first_candidate
    integer :: position
    integer :: second_candidate

    if (num_topounits < 0 .or. size(active) < num_topounits .or. &
         size(is_bog) < num_topounits .or. size(has_peat) < num_topounits .or. &
         size(area_weight) < num_topounits .or. &
         size(elevation) < num_topounits) then
       call endrun('find_paired_bog_topounits: inconsistent topounit dimensions')
    end if

    pair_found = .false.
    hollow_position = 0
    hummock_position = 0
    candidate_count = 0
    first_candidate = 0
    second_candidate = 0

    do position = 1, num_topounits
       if (.not. active(position) .or. .not. is_bog(position) .or. &
            .not. has_peat(position) .or. area_weight(position) <= 0._r8) cycle
       candidate_count = candidate_count + 1
       if (candidate_count == 1) then
          first_candidate = position
       else if (candidate_count == 2) then
          second_candidate = position
       end if
    end do

    if (candidate_count /= 2) return
    if (abs(elevation(first_candidate) - elevation(second_candidate)) <= &
         1.e-8_r8) return

    if (elevation(first_candidate) < elevation(second_candidate)) then
       hollow_position = first_candidate
       hummock_position = second_candidate
    else
       hollow_position = second_candidate
       hummock_position = first_candidate
    end if
    pair_found = .true.

  end subroutine find_paired_bog_topounits

  subroutine solve_shared_canopy_air(num_layers, layer_heat_conductance, &
       layer_vapor_conductance, layer_temperature, layer_specific_humidity, &
       lower_heat_conductance, lower_vapor_conductance, lower_temperature, &
       lower_specific_humidity, atmospheric_heat_conductance, &
       atmospheric_vapor_conductance, atmospheric_temperature, &
       atmospheric_specific_humidity, canopy_temperature, &
       canopy_specific_humidity, heat_residual, vapor_residual)

    ! Solve one well-mixed canopy-air node. Conductances supplied by the
    ! caller must already include layer area and thermodynamic conversion
    ! factors, so their corresponding flux is g * (x_boundary - x_canopy).
    ! This routine does not assume that vegetation layers partition ground
    ! area; overlapping tree and shrub leaf areas are additive conductances.

    integer , intent(in)  :: num_layers
    real(r8), intent(in)  :: layer_heat_conductance(:)
    real(r8), intent(in)  :: layer_vapor_conductance(:)
    real(r8), intent(in)  :: layer_temperature(:)
    real(r8), intent(in)  :: layer_specific_humidity(:)
    real(r8), intent(in)  :: lower_heat_conductance
    real(r8), intent(in)  :: lower_vapor_conductance
    real(r8), intent(in)  :: lower_temperature
    real(r8), intent(in)  :: lower_specific_humidity
    real(r8), intent(in)  :: atmospheric_heat_conductance
    real(r8), intent(in)  :: atmospheric_vapor_conductance
    real(r8), intent(in)  :: atmospheric_temperature
    real(r8), intent(in)  :: atmospheric_specific_humidity
    real(r8), intent(out) :: canopy_temperature
    real(r8), intent(out) :: canopy_specific_humidity
    real(r8), intent(out) :: heat_residual
    real(r8), intent(out) :: vapor_residual

    integer  :: layer
    real(r8) :: heat_denominator
    real(r8) :: heat_numerator
    real(r8) :: vapor_denominator
    real(r8) :: vapor_numerator

    if (num_layers < 0 .or. &
         size(layer_heat_conductance) < num_layers .or. &
         size(layer_vapor_conductance) < num_layers .or. &
         size(layer_temperature) < num_layers .or. &
         size(layer_specific_humidity) < num_layers) then
       call endrun('solve_shared_canopy_air: inconsistent layer dimensions')
    end if

    heat_denominator = max(0._r8, atmospheric_heat_conductance) + &
         max(0._r8, lower_heat_conductance)
    heat_numerator = max(0._r8, atmospheric_heat_conductance) * &
         atmospheric_temperature + max(0._r8, lower_heat_conductance) * &
         lower_temperature

    vapor_denominator = max(0._r8, atmospheric_vapor_conductance) + &
         max(0._r8, lower_vapor_conductance)
    vapor_numerator = max(0._r8, atmospheric_vapor_conductance) * &
         atmospheric_specific_humidity + &
         max(0._r8, lower_vapor_conductance) * lower_specific_humidity

    do layer = 1, num_layers
       heat_denominator = heat_denominator + &
            max(0._r8, layer_heat_conductance(layer))
       heat_numerator = heat_numerator + &
            max(0._r8, layer_heat_conductance(layer)) * &
            layer_temperature(layer)
       vapor_denominator = vapor_denominator + &
            max(0._r8, layer_vapor_conductance(layer))
       vapor_numerator = vapor_numerator + &
            max(0._r8, layer_vapor_conductance(layer)) * &
            layer_specific_humidity(layer)
    end do

    if (heat_denominator > 0._r8) then
       canopy_temperature = heat_numerator / heat_denominator
    else
       canopy_temperature = atmospheric_temperature
    end if

    if (vapor_denominator > 0._r8) then
       canopy_specific_humidity = vapor_numerator / vapor_denominator
    else
       canopy_specific_humidity = atmospheric_specific_humidity
    end if

    heat_residual = max(0._r8, atmospheric_heat_conductance) * &
         (atmospheric_temperature - canopy_temperature) + &
         max(0._r8, lower_heat_conductance) * &
         (lower_temperature - canopy_temperature)
    vapor_residual = max(0._r8, atmospheric_vapor_conductance) * &
         (atmospheric_specific_humidity - canopy_specific_humidity) + &
         max(0._r8, lower_vapor_conductance) * &
         (lower_specific_humidity - canopy_specific_humidity)

    do layer = 1, num_layers
       heat_residual = heat_residual + &
            max(0._r8, layer_heat_conductance(layer)) * &
            (layer_temperature(layer) - canopy_temperature)
       vapor_residual = vapor_residual + &
            max(0._r8, layer_vapor_conductance(layer)) * &
            (layer_specific_humidity(layer) - canopy_specific_humidity)
    end do

  end subroutine solve_shared_canopy_air

  subroutine update_multicanopy_temperatures(num_layers, energy_residual, &
       energy_derivative, damping, maximum_temperature_step, &
       layer_temperature, maximum_applied_step)

    ! Take a diagonal Newton step after the caller has recomputed radiation,
    ! photosynthesis, stomatal conductance, and latent/sensible heat fluxes.
    ! A future fully coupled Jacobian can replace this update without changing
    ! the shared canopy-air closure or its conservation contract.

    integer , intent(in)    :: num_layers
    real(r8), intent(in)    :: energy_residual(:)
    real(r8), intent(in)    :: energy_derivative(:)
    real(r8), intent(in)    :: damping
    real(r8), intent(in)    :: maximum_temperature_step
    real(r8), intent(inout) :: layer_temperature(:)
    real(r8), intent(out)   :: maximum_applied_step

    integer  :: layer
    real(r8) :: step
    real(r8) :: usable_damping
    real(r8) :: usable_maximum_step

    if (num_layers < 0 .or. size(energy_residual) < num_layers .or. &
         size(energy_derivative) < num_layers .or. &
         size(layer_temperature) < num_layers) then
       call endrun('update_multicanopy_temperatures: inconsistent layer dimensions')
    end if

    usable_damping = max(0._r8, min(1._r8, damping))
    usable_maximum_step = max(0._r8, maximum_temperature_step)
    maximum_applied_step = 0._r8

    do layer = 1, num_layers
       if (abs(energy_derivative(layer)) > tiny(1._r8)) then
          step = -energy_residual(layer) / energy_derivative(layer)
          step = max(-usable_maximum_step, min(usable_maximum_step, step))
          step = usable_damping * step
          layer_temperature(layer) = layer_temperature(layer) + step
          maximum_applied_step = max(maximum_applied_step, abs(step))
       end if
    end do

  end subroutine update_multicanopy_temperatures

  logical function multicanopy_iteration_converged(maximum_temperature_change, &
       maximum_humidity_change, maximum_energy_residual, &
       temperature_tolerance, humidity_tolerance, energy_tolerance)

    real(r8), intent(in) :: maximum_temperature_change
    real(r8), intent(in) :: maximum_humidity_change
    real(r8), intent(in) :: maximum_energy_residual
    real(r8), intent(in) :: temperature_tolerance
    real(r8), intent(in) :: humidity_tolerance
    real(r8), intent(in) :: energy_tolerance

    multicanopy_iteration_converged = &
         maximum_temperature_change <= temperature_tolerance .and. &
         maximum_humidity_change <= humidity_tolerance .and. &
         maximum_energy_residual <= energy_tolerance

  end function multicanopy_iteration_converged

end module PeatlandCanopyFluxesMod
