#!/usr/bin/env python3
"""Conservation and boundary tests for Phase 3 Step 3 transport."""

from __future__ import annotations

import unittest
from pathlib import Path

import phase3
from transport_oracle import (
    aerenchyma_transport,
    aqueous_tracer_transport,
    bulk_concentration,
    dom_cnp_relaxation,
    effective_aqueous_diffusivity,
    gas_transport,
    implicit_vertical_diffusion,
    legacy_fickian_gas_diffusivity,
    methane_ebullition,
    nh4_dissolved_fraction,
    observed_dom_profile_restoration,
    peat_burial_flux_profile,
    peat_hydrologic_target_density,
    repartition,
    saturated_dom_macrodispersion_conductivity,
    topounit_lateral_advection,
    topounit_lateral_diffusion,
    transport_residual,
    update_peat_low_water_state,
    vertical_diffusion,
    zwt_saturated_layer_fraction,
)


PHASE3_DIR = Path(__file__).resolve().parent
ELM_DIR = PHASE3_DIR.parents[2]
MANIFEST = PHASE3_DIR / "phase3_reference_parameters.json"
TRANSPORT = ELM_DIR / "src" / "biogeochem" / "MicrobeGasTransportMod.F90"
STATE = ELM_DIR / "src" / "biogeochem" / "MicrobeMethaneMod.F90"
STATE_UPDATE = ELM_DIR / "src" / "biogeochem" / "MicrobeMethaneStateUpdateMod.F90"
DRIVER = ELM_DIR / "src" / "main" / "elm_driver.F90"
VARCTL = ELM_DIR / "src" / "main" / "elm_varctl.F90"
CONTROL = ELM_DIR / "src" / "main" / "controlMod.F90"
NAMELIST_DEFINITION = ELM_DIR / "bld" / "namelist_files" / "namelist_definition.xml"
BUILD_NAMELIST = ELM_DIR / "bld" / "ELMBuildNamelist.pm"
ALLOCATION = ELM_DIR / "src" / "biogeochem" / "AllocationMod.F90"
DESIGN = ELM_DIR / "docs" / "dev-guide" / "spruce-microbe-methane-design.md"
SOIL_VERT_TRANSPORT = ELM_DIR / "src" / "biogeochem" / "SoilLittVertTranspMod.F90"


class Phase3TransportTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        document = phase3.load_manifest(MANIFEST)
        cls.parameters = {
            name: float(details[1])
            for name, details in phase3.parameter_map(document).items()
        }
        cls.transport_source = TRANSPORT.read_text(encoding="utf-8")
        cls.state_source = STATE.read_text(encoding="utf-8")
        cls.state_update_source = STATE_UPDATE.read_text(encoding="utf-8")
        cls.varctl_source = VARCTL.read_text(encoding="utf-8")
        cls.control_source = CONTROL.read_text(encoding="utf-8")
        cls.namelist_definition = NAMELIST_DEFINITION.read_text(encoding="utf-8")
        cls.build_namelist = BUILD_NAMELIST.read_text(encoding="utf-8")
        cls.allocation_source = ALLOCATION.read_text(encoding="utf-8")
        cls.soil_vert_transport_source = SOIL_VERT_TRANSPORT.read_text(encoding="utf-8")

    def test_target_density_peat_layers_transmit_local_carbon_continuously(self) -> None:
        dt = 1800.0
        local_source = 2.0e-7
        fluxes = peat_burial_flux_profile(
            physical_density=[50.0, 75.0, 100.0],
            target_density=[50.0, 75.0, 100.0],
            layer_thickness=[0.1, 0.2, 0.4],
            solid_source_increment=[
                local_source * dt / 0.1,
                local_source * dt / 0.2,
                0.0,
            ],
            compaction_timescale=365.0 * 86400.0,
            dt=dt,
        )
        self.assertAlmostEqual(fluxes[0], local_source)
        self.assertAlmostEqual(fluxes[1], local_source)

    def test_peat_burial_does_not_skip_the_receiving_layer(self) -> None:
        dt = 1800.0
        source = 2.0e-7
        fluxes = peat_burial_flux_profile(
            physical_density=[50.0, 75.0, 100.0],
            target_density=[50.0, 75.0, 100.0],
            layer_thickness=[0.1, 0.2, 0.4],
            solid_source_increment=[source * dt / 0.1, 0.0, 0.0],
            compaction_timescale=365.0 * 86400.0,
            dt=dt,
        )
        self.assertAlmostEqual(fluxes[0], source)
        self.assertEqual(fluxes[1], 0.0)

    def test_peat_burial_retains_below_target_and_releases_above_target(self) -> None:
        year = 365.0 * 86400.0
        dt = 1800.0
        supply = 1.0e-7
        retained = peat_burial_flux_profile(
            physical_density=[40.0, 75.0],
            target_density=[50.0, 75.0],
            layer_thickness=[0.1, 0.2],
            solid_source_increment=[supply * dt / 0.1, 0.0],
            compaction_timescale=year,
            dt=dt,
        )[0]
        self.assertAlmostEqual(retained, max(0.0, supply - 1.0 / year))

        released = peat_burial_flux_profile(
            physical_density=[60.0, 75.0],
            target_density=[50.0, 75.0],
            layer_thickness=[0.1, 0.2],
            solid_source_increment=[supply * dt / 0.1, 0.0],
            compaction_timescale=year,
            dt=dt,
        )[0]
        self.assertAlmostEqual(released, supply + 1.0 / year)

    def test_peat_burial_uses_one_conserved_solid_budget(self) -> None:
        source = self.soil_vert_transport_source
        self.assertIn("peat_solid_source_flux - peat_storage_demand", source)
        self.assertNotIn("peat_incoming_flux", source)
        self.assertIn("if (.not. is_dissolved(s)) then", source)
        self.assertIn("decomp_csources(c,l,s) * dzsoi_decomp(l)", source)
        self.assertNotIn(
            "max(decomp_cpools_vr(c,j,s) + decomp_csources(c,j,s), 0._r8)",
            source,
        )

    def test_hydrologic_peat_target_respects_acrotelm_and_catotelm(self) -> None:
        target = peat_hydrologic_target_density(
            layer_center=[0.05, 0.15, 0.30, 0.45],
            layer_thickness=[0.10, 0.10, 0.10, 0.10],
            acrotelm_depth=0.25,
            transition_width=0.10,
            acrotelm_density=20.0,
            catotelm_density=90.0,
        )
        self.assertAlmostEqual(target[0], 20.0)
        self.assertAlmostEqual(target[1], 20.0)
        self.assertAlmostEqual(target[2], 55.0)
        self.assertAlmostEqual(target[3], 90.0)

    def test_low_water_statistic_ignores_winter_and_smooths_annual_extreme(self) -> None:
        state = (0.0, 0.0, 0.25, 0.0)
        state = update_peat_low_water_state(
            *state,
            zwt=1.5,
            dt=86400.0,
            running_mean_days=30.0,
            smoothing_years=10.0,
            in_growing_season=False,
            thawed=False,
            new_year=False,
            initial_acrotelm_depth=0.25,
            maximum_depth=3.0,
        )
        self.assertEqual(state, (0.0, 0.0, 0.25, 0.0))

        state = update_peat_low_water_state(
            *state,
            zwt=4.0,
            dt=86400.0,
            running_mean_days=30.0,
            smoothing_years=10.0,
            in_growing_season=True,
            thawed=True,
            new_year=False,
            initial_acrotelm_depth=0.25,
            maximum_depth=3.0,
        )
        self.assertEqual(state, (0.0, 0.0, 0.25, 0.0))

        state = update_peat_low_water_state(
            *state,
            zwt=0.20,
            dt=86400.0,
            running_mean_days=30.0,
            smoothing_years=10.0,
            in_growing_season=True,
            thawed=True,
            new_year=False,
            initial_acrotelm_depth=0.25,
            maximum_depth=3.0,
        )
        self.assertAlmostEqual(state[0], 0.20)
        self.assertAlmostEqual(state[1], 0.20)
        self.assertAlmostEqual(state[3], 86400.0)

        state = update_peat_low_water_state(
            *state,
            zwt=0.50,
            dt=86400.0,
            running_mean_days=30.0,
            smoothing_years=10.0,
            in_growing_season=True,
            thawed=True,
            new_year=False,
            initial_acrotelm_depth=0.25,
            maximum_depth=3.0,
        )
        self.assertGreater(state[0], 0.20)
        self.assertLess(state[0], 0.50)
        self.assertLess(state[1], 0.50)

        previous_deepest = state[1]
        state = update_peat_low_water_state(
            *state,
            zwt=0.0,
            dt=86400.0,
            running_mean_days=30.0,
            smoothing_years=10.0,
            in_growing_season=False,
            thawed=False,
            new_year=True,
            initial_acrotelm_depth=0.25,
            maximum_depth=3.0,
        )
        self.assertAlmostEqual(state[0], 0.0)
        self.assertAlmostEqual(state[1], 0.0)
        self.assertAlmostEqual(state[3], 0.0)
        self.assertGreater(state[2], min(0.25, previous_deepest))
        self.assertLess(state[2], max(0.25, previous_deepest))

    def test_fortran_peat_target_uses_sustained_growing_season_zwt(self) -> None:
        source = self.soil_vert_transport_source
        for contract in (
            "peat_zwt_running_mean",
            "peat_zwt_gs_deepest",
            "peat_zwt_stat_year",
            "peat_acrotelm_depth",
            "peat_zwt_running_alpha",
            "peat_zwt_annual_alpha",
            "peat_compaction_growing_season_start_doy",
            "icefrac(c,1) < 0.5_r8",
            "peat_compaction_transition_width",
        ):
            self.assertIn(contract, source)
        self.assertNotIn("peat_compaction_efolding_depth)))", source)

    def test_repartition_conserves_bulk_at_limits_and_intermediate_fractions(self) -> None:
        for old_fraction, new_fraction in (
            (0.0, 0.0),
            (0.0, 1.0),
            (1.0, 0.0),
            (1.0, 1.0),
            (0.2, 0.7),
            (0.8, 0.3),
        ):
            with self.subTest(old=old_fraction, new=new_fraction):
                unsaturated, saturated = repartition(
                    old_fraction, new_fraction, 2.5, 9.5
                )
                before = bulk_concentration(old_fraction, 2.5, 9.5)
                after = bulk_concentration(new_fraction, unsaturated, saturated)
                self.assertAlmostEqual(after, before, places=14)
                self.assertGreaterEqual(unsaturated, 0.0)
                self.assertGreaterEqual(saturated, 0.0)

    def test_state_repartition_covers_every_partitioned_pool(self) -> None:
        self.assertIn("procedure, public  :: Repartition", self.state_source)
        for field in (
            "acetate_c",
            "acetate_methanogen_c",
            "h2_methanogen_c",
            "aerobic_methanotroph_c",
            "anaerobic_methanotroph_c",
            "conc_ch4",
            "conc_o2",
            "conc_co2",
            "conc_h2",
        ):
            self.assertIn(f"this%{field}_unsat_col(c,j)", self.state_source)
            self.assertIn(f"this%{field}_sat_col(c,j)", self.state_source)
        self.assertIn("this%sat_fraction_previous_col(c) = new_fraction", self.state_source)

    def test_zero_gradient_diffusion_is_zero(self) -> None:
        interfaces, tendency, surface_flux = vertical_diffusion(
            [3.0, 3.0, 3.0], [0.1, 0.2, 0.3], [1.0e-9] * 3, 3.0, 2.0e-5, 1800.0
        )
        self.assertEqual(interfaces, [0.0, 0.0, 0.0, 0.0])
        self.assertEqual(tendency, [0.0, 0.0, 0.0])
        self.assertEqual(surface_flux, 0.0)

    def test_two_layer_diffusion_matches_finite_volume_solution(self) -> None:
        interfaces, tendency, surface_flux = vertical_diffusion(
            [2.0, 0.0], [1.0, 1.0], [1.0e-6, 1.0e-6], 2.0, 0.0, 10.0
        )
        self.assertAlmostEqual(interfaces[1], 2.0e-6)
        self.assertAlmostEqual(tendency[0], -2.0e-6)
        self.assertAlmostEqual(tendency[1], 2.0e-6)
        self.assertEqual(surface_flux, 0.0)
        self.assertAlmostEqual(transport_residual(tendency, [1.0, 1.0], surface_flux), 0.0)

    def test_dom_cnp_relaxation_matches_equal_layer_timescale(self) -> None:
        rate = 1.8e-7
        dt = 1800.0
        updated_c, updated_n, updated_p, residuals = dom_cnp_relaxation(
            [10.0, 2.0], [1.0, 0.2], [0.5, 0.1], [0.1, 0.1], [rate, rate], dt
        )
        expected_difference = 8.0 / (1.0 + 2.0 * rate * dt)
        self.assertAlmostEqual(updated_c[0] + updated_c[1], 12.0)
        self.assertAlmostEqual(updated_c[0] - updated_c[1], expected_difference)
        for carbon, nitrogen, phosphorus in zip(updated_c, updated_n, updated_p):
            self.assertAlmostEqual(carbon / nitrogen, 10.0)
            self.assertAlmostEqual(carbon / phosphorus, 20.0)
        for residual in residuals:
            self.assertAlmostEqual(residual, 0.0, places=14)

    def test_dom_cnp_relaxation_conserves_unequal_layer_inventories(self) -> None:
        thickness = [0.05, 0.15, 0.4]
        initial = ([30.0, 3.0, 0.1], [2.0, 0.4, 0.02], [0.5, 0.1, 0.005])
        updated_c, updated_n, updated_p, residuals = dom_cnp_relaxation(
            *initial, thickness, [1.8e-7, 1.7e-7, 1.6e-7], 86400.0
        )
        self.assertTrue(all(value >= 0.0 for value in updated_c + updated_n + updated_p))
        for residual in residuals:
            self.assertAlmostEqual(residual, 0.0, places=14)

    def test_dom_relaxation_is_explicit_default_off_parity_option(self) -> None:
        self.assertIn('id="use_clm_microbe_dom_relaxation"', self.namelist_definition)
        self.assertIn('value=".false."', self.namelist_definition.split(
            'id="use_clm_microbe_dom_relaxation"', 1
        )[1].split("</entry>", 1)[0])
        self.assertIn("advanceMicrobeMethaneDOMRelaxation", self.state_update_source)
        self.assertIn("advanceMicrobeMethaneTracerRelaxation", self.state_update_source)
        self.assertIn("if (use_clm_microbe_dom_relaxation) then", self.state_source)
        self.assertIn(
            "call advanceMicrobeMethaneTracerRelaxation(acetate_concentration",
            self.state_source,
        )
        self.assertGreaterEqual(
            self.state_source.count("advanceMicrobeMethaneTracerRelaxation"), 3
        )
        self.assertIn("use_clm_microbe_dom_relaxation=.true. requires", self.control_source)
        self.assertIn("use_clm_microbe_dom_relaxation=.true. requires", self.build_namelist)

    def test_observed_dom_restoration_is_default_off_and_stoichiometric(self) -> None:
        entry = self.namelist_definition.split(
            'id="use_microbe_observed_dom_calibration"', 1
        )[1].split("</entry>", 1)[0]
        self.assertIn('value=".false."', entry)
        updated_c, updated_n, updated_p, source = observed_dom_profile_restoration(
            [10.0, 30.0], [1.0, 3.0], [0.1, 0.3], [30.0, 10.0],
            10.0, 100.0, 14.0, 86400.0,
        )
        self.assertGreater(updated_c[0], 10.0)
        self.assertLess(updated_c[1], 30.0)
        self.assertGreater(source[0], 0.0)
        self.assertLess(source[1], 0.0)
        self.assertAlmostEqual(updated_n[0], updated_c[0] / 10.0)
        self.assertAlmostEqual(updated_p[0], updated_c[0] / 100.0)
        self.assertIn("advanceMicrobeMethaneDOMProfileRestoration", self.state_update_source)
        self.assertIn("MM_DOM_PROFILE_RESTORE", self.state_source)
        self.assertIn(
            "use_microbe_observed_dom_calibration=.true. requires",
            self.control_source,
        )
        self.assertIn(
            "use_microbe_observed_dom_calibration=.true. requires",
            self.build_namelist,
        )

    def test_aqueous_diffusion_is_grid_aware_and_conservative(self) -> None:
        updated, advective, diffusive, _tendency, export, residual = (
            aqueous_tracer_transport(
                [10.0, 0.0], [0.1, 0.3], [0.5, 0.5],
                [5.0e-11, 5.0e-11], [0.0, 0.0, 0.0], 1.0, 1.0e-4, 86400.0
            )
        )
        self.assertLess(updated[0], 10.0)
        self.assertGreater(updated[1], 0.0)
        self.assertEqual(advective, [0.0, 0.0, 0.0])
        self.assertGreater(diffusive[1], 0.0)
        self.assertEqual(export, 0.0)
        self.assertAlmostEqual(residual, 0.0, places=14)

    def test_aqueous_advection_upwinds_and_exports_at_bottom(self) -> None:
        dt = 86400.0
        updated, advective, _diffusive, _tendency, export, residual = (
            aqueous_tracer_transport(
                [5.0, 0.0], [0.1, 0.1], [0.5, 0.5], [0.0, 0.0],
                [0.0, 1.0e-7, 1.0e-7], 1.0, 1.0e-4, dt
            )
        )
        self.assertGreater(advective[1], 0.0)
        self.assertGreater(advective[2], 0.0)
        self.assertGreater(export, 0.0)
        self.assertTrue(all(value >= 0.0 for value in updated))
        self.assertAlmostEqual(residual, 0.0, places=14)

    def test_aqueous_operator_preserves_uniform_dom_stoichiometry(self) -> None:
        inputs = [12.0, 3.0, 0.5]
        common = ([0.08, 0.2, 0.4], [0.35, 0.45, 0.5],
                  [4.0e-11, 7.0e-11, 9.0e-11],
                  [0.0, 2.0e-8, -1.0e-8, 3.0e-8], 1.0, 1.0e-4, 1800.0)
        carbon, *_ = aqueous_tracer_transport(inputs, *common)
        nitrogen, *_ = aqueous_tracer_transport([value / 10.0 for value in inputs], *common)
        phosphorus, *_ = aqueous_tracer_transport([value / 300.0 for value in inputs], *common)
        for c_value, n_value, p_value in zip(carbon, nitrogen, phosphorus):
            self.assertAlmostEqual(c_value / n_value, 10.0)
            self.assertAlmostEqual(c_value / p_value, 300.0)

    def test_aqueous_transport_immobilizes_dry_layers(self) -> None:
        updated, advective, diffusive, _tendency, export, residual = (
            aqueous_tracer_transport(
                [5.0, 0.0], [0.1, 0.1], [1.0e-8, 0.5], [1.0e-9, 1.0e-9],
                [0.0, 1.0e-6, 0.0], 1.0, 1.0e-4, 1800.0
            )
        )
        self.assertEqual(updated, [5.0, 0.0])
        self.assertEqual(advective, [0.0, 0.0, 0.0])
        self.assertEqual(diffusive, [0.0, 0.0, 0.0])
        self.assertEqual(export, 0.0)
        self.assertEqual(residual, 0.0)

    def test_saturation_dependent_dom_mobility_is_conservative(self) -> None:
        constant = aqueous_tracer_transport(
            [10.0, 0.0], [0.1, 0.1], [0.1, 0.5], [1.0e-10, 1.0e-10],
            [0.0, 0.0, 0.0], 1.0, 1.0e-4, 86400.0
        )
        saturation_dependent = aqueous_tracer_transport(
            [10.0, 0.0], [0.1, 0.1], [0.1, 0.5], [1.0e-10, 1.0e-10],
            [0.0, 0.0, 0.0], [0.2, 1.0], 1.0e-4, 86400.0
        )
        self.assertLess(saturation_dependent[2][1], constant[2][1])
        self.assertAlmostEqual(saturation_dependent[-1], 0.0, places=14)
        self.assertIn("aqueous_dom_mobile_saturation_exponent", self.state_source)
        self.assertIn("dom_mobile_fraction", self.state_source)

    def test_saturated_dom_macrodispersion_is_gated_conservative_and_default_zero(self) -> None:
        parameter = "microbe_methane_aqueous_dom_saturated_macrodispersion"
        self.assertEqual(self.parameters[parameter], 0.0)
        self.assertEqual(
            saturated_dom_macrodispersion_conductivity(0.8, 0.98, 1.0, 1.0e-8, 0.99),
            0.0,
        )
        self.assertAlmostEqual(
            saturated_dom_macrodispersion_conductivity(0.8, 0.995, 0.5, 1.0e-8, 0.99),
            2.0e-9,
        )
        self.assertAlmostEqual(
            saturated_dom_macrodispersion_conductivity(0.8, 1.0, 1.0, 1.0e-8, 0.99),
            8.0e-9,
        )
        base = aqueous_tracer_transport(
            [10.0, 0.0], [0.1, 0.1], [0.8, 0.8], [8.0e-11, 8.0e-11],
            [0.0, 0.0, 0.0], 1.0, 1.0e-4, 86400.0
        )
        enhanced = aqueous_tracer_transport(
            [10.0, 0.0], [0.1, 0.1], [0.8, 0.8], [8.08e-9, 8.08e-9],
            [0.0, 0.0, 0.0], 1.0, 1.0e-4, 86400.0
        )
        self.assertGreater(enhanced[2][1], base[2][1])
        self.assertAlmostEqual(enhanced[-1], 0.0, places=14)
        self.assertIn("aqueous_dom_saturated_macrodispersion", self.state_source)
        self.assertIn("saturated_macrodispersion_scalar", self.state_source)
        self.assertIn(
            "aqueous_dom_saturated_macrodispersion > 0._r8", self.state_source
        )
        acetate_conductivity = self.state_source.split(
            "acetate_diffusion_conductivity(j) = thawed_fraction", 1
        )[1].split("nh4_diffusion_conductivity(j)", 1)[0]
        self.assertIn("aqueous_dom_saturated_macrodispersion", acetate_conductivity)
        self.assertIn("saturated_macrodispersion_scalar", acetate_conductivity)

    def test_zwt_macrodispersion_maps_vertical_saturated_overlap(self) -> None:
        self.assertEqual(zwt_saturated_layer_fraction(0.1, 0.2, 0.25), 0.0)
        self.assertAlmostEqual(zwt_saturated_layer_fraction(0.1, 0.2, 0.15), 0.5)
        self.assertEqual(zwt_saturated_layer_fraction(0.1, 0.2, 0.05), 1.0)
        self.assertEqual(zwt_saturated_layer_fraction(0.0, 0.1, -0.02), 1.0)
        self.assertIn("use_microbe_zwt_macrodispersion", self.state_source)
        self.assertIn("layerSaturatedThicknessFraction", self.state_source)
        self.assertIn("MM_DOM_MACRODISP_SCALAR", self.state_source)
        self.assertIn("MM_DOM_DIFF_CONDUCTIVITY", self.state_source)

    def test_aqueous_budget_check_has_transport_specific_roundoff_tolerance(self) -> None:
        self.assertIn("state_tolerance = 1.e-12_r8", self.state_update_source)
        self.assertIn("aqueous_budget_tolerance = 1.e-10_r8", self.state_update_source)
        self.assertIn(
            "aqueousResidualIsClosed(residual, initial_inventory, final_inventory)",
            self.state_update_source,
        )

    def test_physical_aqueous_transport_is_default_off_and_exclusive(self) -> None:
        entry = self.namelist_definition.split(
            'id="use_microbe_aqueous_transport"', 1
        )[1].split("</entry>", 1)[0]
        self.assertIn('value=".false."', entry)
        self.assertIn("advanceMicrobeAqueousTracerTransport", self.state_update_source)
        self.assertIn("use_microbe_aqueous_transport and", self.control_source)
        self.assertIn("are mutually exclusive", self.build_namelist)
        self.assertIn(
            "use_microbe_aqueous_transport does not yet transport",
            self.control_source,
        )
        self.assertIn("C13 DOM; use_c13 must be false", self.control_source)
        self.assertIn("does not yet transport C13 DOM", self.build_namelist)

    def test_peatland_vascular_uptake_uses_root_profile_without_n_hotspot_weighting(self) -> None:
        self.assertNotIn("use_microbe_unsaturated_root_n_access", self.varctl_source)
        self.assertIn("use_peatland_roots", self.allocation_source)
        self.assertIn("veg_vp%nonvascular(ivt(p)) < 0.5_r8", self.allocation_source)
        self.assertIn("h2osoi_vol(c,j) < watsat(c,j)", self.allocation_source)
        self.assertIn("peatland_profile_sum", self.allocation_source)
        self.assertIn("peatland_weight = max(froot_prof(p,j), 0._r8)", self.allocation_source)
        vascular_block = self.allocation_source.split("if (use_vascular_root_profile) then", 1)[1]
        vascular_block = vascular_block.split("else if (use_moss_capillary_profile)", 1)[0]
        self.assertNotIn("smin_no3_vr", vascular_block)
        self.assertNotIn("smin_nh4_vr", vascular_block)
        self.assertIn("use TopounitType        , only : top_pp", self.allocation_source)
        self.assertIn(
            "top_pp%peat_depth(col_pp%topounit(c)) > 0._r8",
            self.allocation_source,
        )

    def test_moss_capillary_connectivity_is_retained(self) -> None:
        self.assertIn("use_moss_capillary_nutrients", self.allocation_source)
        self.assertIn("use_moss_capillary_profile", self.allocation_source)
        self.assertIn("moss_capillary_max_demand_fraction", self.allocation_source)
        self.assertIn("water_table_connectivity", self.allocation_source)

    def test_nh4_equilibrium_partitioning_retards_only_the_dissolved_fraction(self) -> None:
        coefficient = self.parameters[
            "microbe_methane_aqueous_nh4_partition_coefficient"
        ]
        mobile = nh4_dissolved_fraction(0.5, 100.0, coefficient)
        self.assertAlmostEqual(mobile, 0.5)
        self.assertEqual(nh4_dissolved_fraction(0.0, 100.0, coefficient), 0.0)
        self.assertEqual(nh4_dissolved_fraction(0.5, 100.0, 0.0), 1.0)
        unretarded = aqueous_tracer_transport(
            [10.0, 0.0], [0.1, 0.1], [0.5, 0.5], [0.0, 0.0],
            [0.0, 1.0e-7, 0.0], 1.0, 1.0e-4, 86400.0,
        )
        retarded = aqueous_tracer_transport(
            [10.0, 0.0], [0.1, 0.1], [0.5, 0.5], [0.0, 0.0],
            [0.0, 1.0e-7, 0.0], [mobile, mobile], 1.0e-4, 86400.0,
        )
        self.assertLess(retarded[1][1], unretarded[1][1])
        self.assertAlmostEqual(retarded[-1], 0.0, places=14)
        for parameter in (
            "microbe_methane_aqueous_nh4_molecular_diffusivity",
            "microbe_methane_aqueous_no3_molecular_diffusivity",
            "microbe_methane_aqueous_nh4_partition_coefficient",
        ):
            self.assertIn(parameter, self.parameters)
        self.assertIn("MM_NH4_MOBILE_FRAC", self.state_source)
        self.assertIn("MM_NH4_BOTTOM_EXPORT", self.state_source)
        self.assertIn("MM_NO3_BOTTOM_EXPORT", self.state_source)
        self.assertIn("mineral_nh4_export + mineral_no3_export", self.state_source)

    def test_diffusion_surface_budget_and_donor_limiting(self) -> None:
        dt = 86400.0
        _interfaces, tendency, surface_flux = vertical_diffusion(
            [1.0e-8, 0.0, 0.0],
            [0.1, 0.1, 0.1],
            [1.0, 1.0, 1.0],
            0.0,
            1.0,
            dt,
        )
        for concentration, rate in zip([1.0e-8, 0.0, 0.0], tendency):
            self.assertGreaterEqual(concentration + dt * rate, -1.0e-20)
        self.assertAlmostEqual(
            transport_residual(tendency, [0.1, 0.1, 0.1], surface_flux),
            0.0,
            places=20,
        )

    def test_capacity_aware_diffusion_preserves_phase_equilibrium(self) -> None:
        updated, interfaces, tendency, surface_flux = implicit_vertical_diffusion(
            concentration=[0.02, 0.002],
            layer_thickness=[0.1, 0.2],
            effective_diffusivity=[1.0e-6, 1.0e-9],
            transport_capacity=[0.2, 0.02],
            atmospheric_mobile_concentration=0.1,
            surface_conductance=1.0e-5,
            dt=1800.0,
        )
        self.assertEqual(updated, [0.02, 0.002])
        self.assertEqual(interfaces, [0.0, 0.0, 0.0])
        self.assertEqual(tendency, [0.0, 0.0])
        self.assertEqual(surface_flux, 0.0)

    def test_implicit_surface_uptake_is_positive_and_conservative(self) -> None:
        dt = 1800.0
        updated, _interfaces, tendency, surface_flux = implicit_vertical_diffusion(
            concentration=[0.0],
            layer_thickness=[0.1],
            effective_diffusivity=[1.0e-6],
            transport_capacity=[0.2],
            atmospheric_mobile_concentration=0.1,
            surface_conductance=1.0e-5,
            dt=dt,
        )
        self.assertGreater(updated[0], 0.0)
        self.assertGreaterEqual(updated[0], -1.0e-20)
        self.assertLess(surface_flux, 0.0)
        self.assertAlmostEqual(updated[0], dt * tendency[0])
        self.assertAlmostEqual(
            transport_residual(tendency, [0.1], surface_flux), 0.0, places=18
        )

    def test_frozen_zero_capacity_layer_retains_bulk_inventory(self) -> None:
        updated, interfaces, tendency, surface_flux = implicit_vertical_diffusion(
            concentration=[0.21, 0.02],
            layer_thickness=[0.1, 0.2],
            effective_diffusivity=[0.0, 1.0e-9],
            transport_capacity=[0.0, 0.02],
            atmospheric_mobile_concentration=0.1,
            surface_conductance=1.0e-5,
            dt=1800.0,
        )
        self.assertEqual(updated, [0.21, 0.02])
        self.assertEqual(interfaces, [0.0, 0.0, 0.0])
        self.assertEqual(tendency, [0.0, 0.0])
        self.assertEqual(surface_flux, 0.0)

    def test_zero_capacity_gap_splits_mobile_diffusion_segments(self) -> None:
        dt = 1800.0
        updated, interfaces, tendency, surface_flux = implicit_vertical_diffusion(
            concentration=[0.02, 0.7, 0.0],
            layer_thickness=[0.1, 0.1, 0.2],
            effective_diffusivity=[1.0e-6, 0.0, 1.0e-9],
            transport_capacity=[0.2, 0.0, 0.02],
            atmospheric_mobile_concentration=0.0,
            surface_conductance=1.0e-5,
            dt=dt,
        )
        self.assertEqual(updated[1], 0.7)
        self.assertEqual(interfaces[1:], [0.0, 0.0, 0.0])
        self.assertEqual(tendency[1:], [0.0, 0.0])
        self.assertGreaterEqual(updated[0], 0.0)
        self.assertAlmostEqual(
            transport_residual(tendency, [0.1, 0.1, 0.2], surface_flux),
            0.0,
            places=18,
        )

    def test_aerenchyma_sign_units_and_inventory_limit(self) -> None:
        dt = 2.0
        layer_flux, tendency, surface_flux = aerenchyma_transport(
            [1.0, 0.5], [0.0, 1.0], [0.2, 0.4], [10.0, 0.1], dt
        )
        self.assertEqual(layer_flux[0], 0.5)
        self.assertLess(layer_flux[1], 0.0)
        self.assertEqual(tendency, [-value for value in layer_flux])
        self.assertGreaterEqual(1.0 + dt * tendency[0], 0.0)
        self.assertAlmostEqual(
            transport_residual(tendency, [0.2, 0.4], surface_flux), 0.0
        )

    def test_aerenchyma_influx_cannot_cross_atmospheric_equilibrium(self) -> None:
        dt = 1800.0
        layer_flux, tendency, _surface_flux = aerenchyma_transport(
            [0.0], [0.3], [0.01], [4.0], dt, apply_donor_limit=False
        )
        self.assertAlmostEqual(layer_flux[0], -0.3 / dt)
        self.assertAlmostEqual(0.0 + dt * tendency[0], 0.3)

    def test_one_way_plant_threshold_cannot_import_atmospheric_methane(self) -> None:
        dt = 1800.0
        layer_flux, tendency, surface_flux = aerenchyma_transport(
            [0.0, 0.06],
            [3.0e-6, 3.0e-6],
            [0.1, 0.1],
            [4.0, 4.0],
            dt,
            apply_donor_limit=False,
            minimum_emission_concentration=[0.05, 0.05],
            allow_influx=False,
        )
        self.assertEqual(layer_flux[0], 0.0)
        self.assertEqual(tendency[0], 0.0)
        self.assertGreater(layer_flux[1], 0.0)
        self.assertGreater(surface_flux, 0.0)

    def test_ebullition_threshold_and_budget(self) -> None:
        dt = 10.0
        loss, tendency, surface_flux = methane_ebullition(
            [2.0, 0.5], [1.0, 1.0], [1.0, 1.0], [0.2, 0.4], dt
        )
        self.assertAlmostEqual(loss[0], 0.1)
        self.assertEqual(loss[1], 0.0)
        self.assertAlmostEqual(2.0 + dt * tendency[0], 1.0)
        self.assertAlmostEqual(
            transport_residual(tendency, [0.2, 0.4], surface_flux), 0.0
        )

    def test_effective_diffusivity_uses_named_controls(self) -> None:
        reference = 2.0e-9
        temperature = self.parameters["microbe_methane_aqueous_diffusion_t_ref"]
        expected = (
            reference
            * self.parameters["microbe_methane_aqueous_gas_diffusion_multiplier"]
            * 0.25
        )
        self.assertAlmostEqual(
            effective_aqueous_diffusivity(reference, temperature, 0.25, self.parameters),
            expected,
        )
        self.assertEqual(
            effective_aqueous_diffusivity(reference, temperature, 0.0, self.parameters),
            0.0,
        )

    def test_default_legacy_fickian_coefficients_match_executed_source(self) -> None:
        temperature = self.parameters["microbe_methane_aqueous_diffusion_t_ref"]
        multiplier = self.parameters[
            "microbe_methane_aqueous_gas_diffusion_multiplier"
        ]
        for gas, source_value in enumerate((1.49e-5, 2.10e-5, 1.92e-5, 4.50e-5)):
            with self.subTest(gas=gas):
                self.assertAlmostEqual(
                    legacy_fickian_gas_diffusivity(gas, temperature, self.parameters),
                    source_value * 1.0e-3 * multiplier,
                )

    def test_two_topounit_lateral_diffusion_applies_shared_area_weight(self) -> None:
        diffusivity = 2.0e-4
        updated, residual = topounit_lateral_diffusion(
            concentration=[[4.0], [0.0]],
            storage_weight=[[0.75], [0.25]],
            layer_top_elevation=[[1.0], [1.0]],
            layer_bottom_elevation=[[0.0], [0.0]],
            effective_diffusivity=[[diffusivity], [diffusivity]],
            edges=[(0, 1, 1.0)],
            dt=1.0,
        )
        transfer = (4.0 - 0.0) * diffusivity * min(0.75, 0.25)
        self.assertAlmostEqual(updated[0][0], (4.0 * 0.75 - transfer) / 0.75)
        self.assertAlmostEqual(updated[1][0], transfer / 0.25)
        self.assertAlmostEqual(residual, 0.0, places=15)

    def test_lateral_diffusion_scales_flux_for_tiny_partition_footprint(self) -> None:
        updated, residual = topounit_lateral_diffusion(
            concentration=[[1.0], [0.0]],
            storage_weight=[[0.5], [1.0e-8]],
            layer_top_elevation=[[1.0], [1.0]],
            layer_bottom_elevation=[[0.0], [0.0]],
            effective_diffusivity=[[4.5e-8], [4.5e-8]],
            edges=[(0, 1, 1.0)],
            dt=3600.0,
        )
        self.assertLessEqual(updated[1][0], updated[0][0])
        self.assertGreater(updated[1][0], 0.0)
        self.assertAlmostEqual(residual, 0.0, places=15)

    def test_multitopounit_lateral_diffusion_is_conservative_and_donor_limited(self) -> None:
        concentration = [[1.0, 0.5], [0.0, 0.0], [0.0, 0.0]]
        weights = [[0.05, 0.05], [0.3, 0.3], [0.65, 0.65]]
        updated, residual = topounit_lateral_diffusion(
            concentration=concentration,
            storage_weight=weights,
            layer_top_elevation=[[1.0, 0.5], [0.9, 0.4], [0.8, 0.3]],
            layer_bottom_elevation=[[0.5, 0.0], [0.4, -0.1], [0.3, -0.2]],
            effective_diffusivity=[[1.0, 1.0]] * 3,
            edges=[(0, 1, 1.0), (0, 2, 2.0)],
            dt=86400.0,
        )
        before = sum(
            concentration[node][layer] * weights[node][layer]
            for node in range(3)
            for layer in range(2)
        )
        after = sum(
            updated[node][layer] * weights[node][layer]
            for node in range(3)
            for layer in range(2)
        )
        self.assertAlmostEqual(after, before, places=14)
        self.assertAlmostEqual(residual, 0.0, places=14)
        self.assertTrue(all(value >= 0.0 for profile in updated for value in profile))
        self.assertTrue(any(value > 0.0 for profile in updated[1:] for value in profile))

    def test_lateral_aqueous_advection_is_area_weighted_and_conservative(self) -> None:
        updated, flux, residual = topounit_lateral_advection(
            concentration=[[10.0, 0.0], [0.0, 0.0]],
            layer_thickness=[[1.0, 1.0], [1.0, 1.0]],
            liquid_fraction=[[0.5, 0.5], [0.5, 0.5]],
            mobile_fraction=[[1.0, 1.0], [1.0, 1.0]],
            storage_fraction=[[1.0, 1.0], [1.0, 1.0]],
            water_exchange=[[-0.01, 0.0], [0.0, 0.003 / 0.7]],
            area_weight=[0.3, 0.7],
            edges=[(0, 1)],
            minimum_liquid_fraction=1.0e-12,
            dt=1.0,
        )
        self.assertAlmostEqual(updated[0][0], 9.8)
        self.assertAlmostEqual(updated[1][1], 0.06 / 0.7)
        self.assertAlmostEqual(0.3 * flux[0] + 0.7 * flux[1], 0.0)
        self.assertAlmostEqual(residual, 0.0, places=14)

    def test_lateral_aqueous_advection_respects_mobile_fraction_and_donor_limit(self) -> None:
        updated, _flux, residual = topounit_lateral_advection(
            concentration=[[0.01], [0.0]],
            layer_thickness=[[0.1], [0.1]],
            liquid_fraction=[[0.5], [0.5]],
            mobile_fraction=[[0.1], [0.1]],
            storage_fraction=[[1.0], [1.0]],
            water_exchange=[[-1.0], [1.0]],
            area_weight=[0.5, 0.5],
            edges=[(0, 1)],
            minimum_liquid_fraction=1.0e-12,
            dt=1.0,
        )
        self.assertAlmostEqual(updated[0][0], 0.0)
        self.assertAlmostEqual(updated[1][0], 0.01)
        self.assertAlmostEqual(residual, 0.0, places=14)

    def test_adapter_limits_lateral_aqueous_exchange_to_bog_pairs(self) -> None:
        for contract in (
            "advanceMicrobeLateralAqueousTracer",
            "use_microbe_lateral_aqueous_transport",
            "top_pp%is_bog",
            "qflx_lat_aqu_layer",
            "MM_LATERAL_DOM_C_FLUX",
            "MM_LATERAL_ACETATE_C_FLUX",
            "MM_LATERAL_NH4_FLUX",
            "MM_LATERAL_NO3_FLUX",
            "MM_LATERAL_DOM_P_FLUX",
            "MM_LATERAL_SOLUTION_P_FLUX",
        ):
            self.assertIn(contract, self.state_source)
        self.assertIn(
            "pure subroutine advanceMicrobeLateralAqueousTracer",
            self.state_update_source,
        )
        self.assertIn(
            "logical, public :: use_microbe_lateral_aqueous_transport = .false.",
            self.varctl_source,
        )
        self.assertIn(
            'entry id="use_microbe_lateral_aqueous_transport" type="logical"',
            self.namelist_definition,
        )

    def test_lateral_diffusion_respects_absolute_vertical_overlap(self) -> None:
        updated, residual = topounit_lateral_diffusion(
            concentration=[[2.0], [0.0]],
            storage_weight=[[0.5], [0.5]],
            layer_top_elevation=[[2.0], [1.0]],
            layer_bottom_elevation=[[1.1], [0.0]],
            effective_diffusivity=[[1.0], [1.0]],
            edges=[(0, 1, 1.0)],
            dt=1.0,
        )
        self.assertEqual(updated, [[2.0], [0.0]])
        self.assertEqual(residual, 0.0)

    def test_transport_mode_is_namelist_controlled_and_defaults_to_fickian(self) -> None:
        option = "use_elm_microbe_methane_transport"
        self.assertIn(
            f'entry id="{option}" type="logical" category="bgc"',
            self.namelist_definition,
        )
        entry = self.namelist_definition.split(f'<entry id="{option}"', 1)[1].split(
            "</entry>", 1
        )[0]
        self.assertIn('value=".false."', entry)
        self.assertIn(f"logical, public :: {option} = .false.", self.varctl_source)
        self.assertIn(f"namelist /elm_inparm/ &\n         use_nofire", self.control_source)
        self.assertIn(option, self.control_source)
        self.assertIn(
            f"{option}=.true. requires use_microbe_methane=.true.",
            self.build_namelist,
        )
        self.assertIn(f"if (.not. {option}) then", self.state_source)
        self.assertIn(f"if ({option}) then", self.state_source)

    def test_clm_humhol_saturation_parity_is_explicit_and_off_by_default(self) -> None:
        option = "use_clm_microbe_humhol_saturation"
        self.assertIn(
            f'entry id="{option}" type="logical" category="bgc"',
            self.namelist_definition,
        )
        entry = self.namelist_definition.split(f'<entry id="{option}"', 1)[1].split(
            "</entry>", 1
        )[0]
        self.assertIn('value=".false."', entry)
        self.assertIn(f"logical, public :: {option} = .false.", self.varctl_source)
        self.assertIn(f"{option}=.true. requires use_microbe_methane=.true.", self.build_namelist)
        self.assertIn(f"{option}=.true. requires use_humhol=.true.", self.build_namelist)
        self.assertIn("if (use_clm_microbe_humhol_saturation) fraction = 0.99_r8", self.state_source)

    def test_combined_four_gas_interface_jointly_limits_and_closes(self) -> None:
        dt = 86400.0
        concentration = [
            [1.0e-8, 0.1, 0.2, 0.3],
            [0.0, 0.1, 0.0, 0.0],
        ]
        _interfaces, _aerenchyma, _ebullition, tendency, surface_flux = gas_transport(
            concentration=concentration,
            layer_thickness=[0.1, 0.2],
            effective_diffusivity=[[1.0] * 4, [1.0] * 4],
            transport_capacity=[[1.0] * 4, [1.0] * 4],
            surface_equilibrium_concentration=[0.0, 0.2, 0.0, 0.0],
            surface_conductance=[1.0, 0.1, 0.0, 0.0],
            aerenchyma_equilibrium_concentration=[[0.0, 0.2, 0.0, 0.0]] * 2,
            aerenchyma_exchange_rate=[[1.0] * 4, [1.0] * 4],
            aerenchyma_minimum_emission_concentration=[[0.0] * 4] * 2,
            aerenchyma_allows_influx=[False, True, True, False],
            ch4_ebullition_threshold=[0.0, 0.0],
            ch4_ebullition_activation=[1.0, 1.0],
            dt=dt,
        )
        for layer in range(2):
            for gas in range(4):
                self.assertGreaterEqual(
                    concentration[layer][gas] + dt * tendency[layer][gas],
                    -1.0e-15,
                )
        for gas in range(4):
            gas_tendency = [layer[gas] for layer in tendency]
            self.assertAlmostEqual(
                transport_residual(gas_tendency, [0.1, 0.2], surface_flux[gas]),
                0.0,
                places=18,
            )

    def test_joint_limiter_preserves_relative_pathway_rates(self) -> None:
        interfaces, aerenchyma, ebullition, tendency, surface_flux = gas_transport(
            concentration=[[1.0, 0.0, 0.0, 0.0]],
            layer_thickness=[1.0],
            effective_diffusivity=[[0.0] * 4],
            transport_capacity=[[1.0] * 4],
            surface_equilibrium_concentration=[0.0] * 4,
            surface_conductance=[0.0] * 4,
            aerenchyma_equilibrium_concentration=[[0.0] * 4],
            aerenchyma_exchange_rate=[[1.0, 0.0, 0.0, 0.0]],
            aerenchyma_minimum_emission_concentration=[[0.0] * 4],
            aerenchyma_allows_influx=[False, True, True, False],
            ch4_ebullition_threshold=[0.0],
            ch4_ebullition_activation=[1.0],
            dt=1.0,
        )
        self.assertAlmostEqual(-interfaces[0][0], 0.0)
        self.assertAlmostEqual(aerenchyma[0][0], 0.5)
        self.assertAlmostEqual(ebullition[0], 0.5)
        self.assertAlmostEqual(tendency[0][0], -1.0)
        self.assertAlmostEqual(surface_flux[0], 1.0)

    def test_transport_is_pure_and_not_dispatched(self) -> None:
        for routine in (
            "repartitionMicrobeMethaneScalar",
            "computeMicrobeGasTransport",
            "computeMicrobeVerticalDiffusion",
            "computeMicrobeImplicitVerticalDiffusion",
            "computeMicrobeAerenchymaTransport",
            "computeMicrobeMethaneEbullition",
            "computeMicrobeTopounitLateralDiffusion",
        ):
            self.assertIn(f"pure subroutine {routine}", self.transport_source)
            self.assertNotIn(routine, DRIVER.read_text(encoding="utf-8"))
        self.assertNotIn("use CH4Mod", self.transport_source)
        self.assertNotIn("use MicrobeGasTransportMod", DRIVER.read_text(encoding="utf-8"))

    def test_adapter_retains_optional_elm_multiphase_transport_and_split_diagnostics(self) -> None:
        for contract in (
            "gasTransportProperties",
            "transport_capacity",
            "CH4ParamsInst%scale_factor_gasdiff",
            "CH4ParamsInst%scale_factor_liqdiff",
            "MM_CH4_SURF_DIFF_UNSAT",
            "MM_CH4_SURF_DIFF_SAT",
            "MM_CH4_SURF_AERE_UNSAT",
            "MM_CH4_SURF_AERE_SAT",
            "MM_CH4_SURF_EBUL_UNSAT",
            "MM_CH4_SURF_EBUL_SAT",
        ):
            self.assertIn(contract, self.state_source)
        for contract in (
            "legacyFickianGasDiffusivity",
            "legacyFickianAcetateDiffusivity",
            "legacyFickianSurfaceConductance",
            "source_fick_d_w = 1.49e-5_r8",
            "capacity = 1._r8",
            "top_pp%regional_target_ti",
            "top_pp%lateral_dist",
            "legacyFickianLateralGasDiffusivity",
            "lateral_layer_top",
            "lateral_storage_weight",
            "MM_LATERAL_C_FLUX",
            "lateral_carbon_flux_col",
        ):
            self.assertIn(contract, self.state_source)

    def test_design_records_transport_contract_and_source_repairs(self) -> None:
        design = DESIGN.read_text(encoding="utf-8")
        self.assertIn("area-transfer repartition", design)
        self.assertIn("equal-and-opposite interface fluxes", design)
        self.assertIn("regional_target_ti", design)
        self.assertIn("multi-topounit", design)
        self.assertIn("Step 3", design)


if __name__ == "__main__":
    unittest.main()
