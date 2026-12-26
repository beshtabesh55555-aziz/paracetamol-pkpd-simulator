import json
import math
import unittest

from core.paracetamol_model import (
    SimulationParams,
    analytical_one_compartment_concentration,
    get_preset_params,
    rumack_matthew_line,
    simulate_paracetamol,
)


class TestParacetamolModel(unittest.TestCase):
    # --------------------------------------------------------------------- #
    # 1. RK4 vs analytical Bateman
    # --------------------------------------------------------------------- #
    def _run_rk4(self, params: SimulationParams, linear_pk_only: bool):
        result = simulate_paracetamol(params, linear_pk_only=linear_pk_only)
        return result["time_h"], result["plasma_mg_l"]

    def test_rk4_matches_analytical_bateman_single_and_multiple_doses(self):
        # single dose
        p = SimulationParams(dose_mg=1000.0, n_doses=1, dose_interval_h=6.0)
        t, rk4_c = self._run_rk4(p, linear_pk_only=True)
        for ti, c_rk4 in zip(t, rk4_c):
            c_ana = analytical_one_compartment_concentration(
                ti,
                dose_mg=p.dose_mg,
                bioavailability=p.bioavailability,
                ka_per_h=p.ka_per_h,
                ke_per_h=p.ke_ref_per_h,
                vd_l=p.vd_l,
                n_doses=1,
                dose_interval_h=6.0,
            )
            self.assertLessEqual(abs(c_rk4 - c_ana), 0.01)

        # multiple doses
        p = SimulationParams(dose_mg=1000.0, n_doses=4, dose_interval_h=6.0)
        t, rk4_c = self._run_rk4(p, linear_pk_only=True)
        for ti, c_rk4 in zip(t, rk4_c):
            c_ana = analytical_one_compartment_concentration(
                ti,
                dose_mg=p.dose_mg,
                bioavailability=p.bioavailability,
                ka_per_h=p.ka_per_h,
                ke_per_h=p.ke_ref_per_h,
                vd_l=p.vd_l,
                n_doses=4,
                dose_interval_h=6.0,
            )
            self.assertLessEqual(abs(c_rk4 - c_ana), 0.01)

        # edge case ka == ke (use L'Hôpital)
        p = SimulationParams(
            dose_mg=1000.0,
            n_doses=1,
            dose_interval_h=6.0,
            ka_per_h=0.3466,  # set equal to ke (half-life 2h -> ke=ln2/2≈0.3466)
        )
        p.ka_per_h = p.ke_ref_per_h  # force equality
        t, rk4_c = self._run_rk4(p, linear_pk_only=True)
        for ti, c_rk4 in zip(t, rk4_c):
            c_ana = analytical_one_compartment_concentration(
                ti,
                dose_mg=p.dose_mg,
                bioavailability=p.bioavailability,
                ka_per_h=p.ka_per_h,
                ke_per_h=p.ke_ref_per_h,
                vd_l=p.vd_l,
                n_doses=1,
                dose_interval_h=6.0,
            )
            self.assertLessEqual(abs(c_rk4 - c_ana), 0.01)

    # --------------------------------------------------------------------- #
    # 2. Therapeutic PK literature match
    # --------------------------------------------------------------------- #
    def test_therapeutic_pk_parameters_match_literature(self):
        p = SimulationParams(dose_mg=1000.0, n_doses=1, weight_kg=70.0)
        res = simulate_paracetamol(p)
        summ = res["summary"]

        # Cmax 10‑18 mg/L
        self.assertGreaterEqual(summ["cmax_mg_l"], 10.0)
        self.assertLessEqual(summ["cmax_mg_l"], 18.0)

        # Tmax 0.7‑1.5 h
        self.assertGreaterEqual(summ["tmax_h"], 0.7)
        self.assertLessEqual(summ["tmax_h"], 1.5)

        # effective half‑life 1.9‑2.3 h
        self.assertGreaterEqual(summ["effective_half_life_h"], 1.9)
        self.assertLessEqual(summ["effective_half_life_h"], 2.3)

        # pathway fractions
        fr = summ["pathway_fractions_pct"]
        self.assertTrue(52.0 <= fr["glucuronidation"] <= 57.0)
        self.assertTrue(27.0 <= fr["sulfation"] <= 31.0)
        self.assertTrue(9.0 <= fr["cyp2e1_napqi"] <= 11.0)
        self.assertTrue(4.5 <= fr["renal"] <= 5.5)

    # --------------------------------------------------------------------- #
    # 3. Standard therapeutic safety
    # --------------------------------------------------------------------- #
    def test_standard_therapeutic_regimen_is_safe(self):
        p = get_preset_params("therapeutic_standard")
        res = simulate_paracetamol(p)
        summ = res["summary"]

        self.assertGreater(summ["min_gsh_pct"], 75.0)
        self.assertFalse(summ["exceeds_rumack_150"])
        self.assertEqual(summ["risk_level"], "SAFE")
        self.assertGreater(summ["peak_effect_pct"], 50.0)

    # --------------------------------------------------------------------- #
    # 4. Rumack‑Matthew nomogram
    # --------------------------------------------------------------------- #
    def test_rumack_matthew_nomogram_decay(self):
        self.assertIsNone(rumack_matthew_line(3.9))
        self.assertIsNone(rumack_matthew_line(24.1))

        self.assertAlmostEqual(rumack_matthew_line(4.0), 150.0, places=6)
        self.assertAlmostEqual(rumack_matthew_line(8.0), 75.0, places=6)
        self.assertAlmostEqual(rumack_matthew_line(12.0), 37.5, places=6)
        self.assertAlmostEqual(rumack_matthew_line(24.0), 4.6875, places=6)

    # --------------------------------------------------------------------- #
    # 5. Acute overdose saturation & toxicity
    # --------------------------------------------------------------------- #
    def test_acute_overdose_saturation_and_gsh_collapse(self):
        p = get_preset_params("acute_overdose")
        res = simulate_paracetamol(p)
        summ = res["summary"]
        fr = summ["pathway_fractions_pct"]

        # sulfation fraction drops below 20%
        self.assertLess(fr["sulfation"], 20.0)
        # CYP2E1 fraction rises above 13%
        self.assertGreater(fr["cyp2e1_napqi"], 13.0)
        # effective half‑life > 2.4 h
        self.assertGreater(summ["effective_half_life_h"], 2.4)
        # exceeds Rumack‑Matthew 150 line
        self.assertTrue(summ["exceeds_rumack_150"])
        # GSH collapse below 15%
        self.assertLess(summ["min_gsh_pct"], 15.0)
        # severe hepatotoxicity
        self.assertEqual(summ["risk_level"], "SEVERE_HEPATOTOXICITY")

    # --------------------------------------------------------------------- #
    # 6. High‑risk hepatocyte vulnerability
    # --------------------------------------------------------------------- #
    def test_high_risk_hepatocyte_vulnerability(self):
        high_risk = get_preset_params("high_risk_hepatocyte")
        res_hr = simulate_paracetamol(high_risk)
        self.assertLess(res_hr["summary"]["min_gsh_pct"], 30.0)

        # healthy counterpart
        healthy = SimulationParams(
            dose_mg=2000.0,
            n_doses=3,
            dose_interval_h=6.0,
            cyp2e1_factor=1.0,
            gsh_baseline_pct=100.0,
        )
        res_hl = simulate_paracetamol(healthy)
        self.assertGreater(res_hl["summary"]["min_gsh_pct"], 60.0)

    # --------------------------------------------------------------------- #
    # 7. Timely vs delayed NAC rescue
    # --------------------------------------------------------------------- #
    def test_timely_vs_delayed_nac_antidote_rescue(self):
        timely = simulate_paracetamol(get_preset_params("timely_nac_rescue"))
        delayed = simulate_paracetamol(get_preset_params("delayed_nac_rescue"))
        overdose = simulate_paracetamol(get_preset_params("acute_overdose"))

        final_adduct_timely = timely["summary"]["final_adduct_umol"]
        final_adduct_delayed = delayed["summary"]["final_adduct_umol"]
        final_adduct_overdose = overdose["summary"]["final_adduct_umol"]

        # Timely NAC reduces adducts >60% relative to no NAC
        self.assertGreater(final_adduct_overdose, 0.0)
        self.assertLess(final_adduct_timely, 0.4 * final_adduct_overdose)

        # Delayed NAC is less effective than timely
        self.assertGreater(final_adduct_delayed, final_adduct_timely)

        # GSH nadir protection is higher with timely NAC than delayed NAC
        gsh_timely = timely["gsh_pct"]
        gsh_delayed = delayed["gsh_pct"]
        self.assertGreater(min(gsh_timely), min(gsh_delayed))

    # --------------------------------------------------------------------- #
    # 8. Hill PD monotonicity and EC50
    # --------------------------------------------------------------------- #
    def test_hill_pd_monotonicity_and_ec50(self):
        base = SimulationParams(dose_mg=500.0, n_doses=1)
        doses = [250, 500, 1000, 2000]
        effects = []
        for d in doses:
            p = SimulationParams(**{**base.__dict__, "dose_mg": d})
            res = simulate_paracetamol(p)
            effects.append(max(res["analgesic_effect_pct"]))

        # monotonic increase
        for i in range(len(effects) - 1):
            self.assertGreater(effects[i + 1], effects[i])

        # EC50 approx 50% effect when effect site equals ec50
        p = SimulationParams(dose_mg=1000.0, n_doses=1)
        res = simulate_paracetamol(p)
        # find time where effect_site ~ ec50
        diffs = [abs(c - p.ec50_mg_l) for c in res["effect_site_mg_l"]]
        idx = diffs.index(min(diffs))
        self.assertAlmostEqual(res["analgesic_effect_pct"][idx], 50.0, delta=5.0)

    # --------------------------------------------------------------------- #
    # 9. Mass conservation and non‑negativity
    # --------------------------------------------------------------------- #
    def test_mass_conservation_and_non_negativity(self):
        for preset in ["therapeutic_standard", "acute_overdose", "high_risk_hepatocyte"]:
            p = get_preset_params(preset)
            res = simulate_paracetamol(p)
            # non‑negative checks
            for key in [
                "gut_mg",
                "plasma_mg_l",
                "effect_site_mg_l",
                "gsh_pct",
                "napqi_umol",
                "adduct_umol",
                "hepatotoxicity_index_pct",
            ]:
                series = res[key]
                self.assertTrue(all(v >= 0.0 for v in series), f"{key} has negative values")

            # mass balance: absorbed dose = gut + plasma*Vd + eliminated
            total_absorbed = p.n_doses * p.dose_mg * p.bioavailability
            gut_end = res["gut_mg"][-1]
            plasma_end = res["plasma_mg_l"][-1] * p.vd_l
            # eliminated amount approximated by cumulative clearance
            eliminated = sum(
                sum(res["pathway_rates_mg_h"][k]) * p.dt_h
                for k in ["glucuronidation", "sulfation", "cyp2e1_napqi", "renal"]
            )
            balance = gut_end + plasma_end + eliminated
            rel_err = abs(balance - total_absorbed) / total_absorbed
            self.assertLess(rel_err, 0.005)

    # --------------------------------------------------------------------- #
    # 10. Serialization and CLI JSON compatibility
    # --------------------------------------------------------------------- #
    def test_serialization_and_cli_json(self):
        p = SimulationParams(dose_mg=1234.5, weight_kg=80.0, nac_enabled=True)
        d = p.to_dict()
        p2 = SimulationParams.from_dict(d)
        self.assertEqual(p, p2)

        # ensure result dict is JSON serializable
        res = simulate_paracetamol(p)
        try:
            json_str = json.dumps(res, default=str)
        except TypeError as e:
            self.fail(f"Result not JSON serializable: {e}")

        # round‑trip check
        loaded = json.loads(json_str)
        self.assertIn("summary", loaded)
        self.assertIn("time_h", loaded)


if __name__ == "__main__":
    unittest.main()
