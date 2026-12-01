import math
import unittest

from mpmath import mp

from scripts.oracle.negative_binomial import (
    DispersionObjective,
    Gene,
    GlmObjective,
    evaluate_case,
    fit_dispersion,
    fit_glm,
    wald,
)


class PrecisionOracleTests(unittest.TestCase):
    def assert_close(self, actual, expected, tolerance="1e-49"):
        self.assertLessEqual(abs(actual - expected), mp.mpf(tolerance) * max(1, abs(expected)))

    def test_intercept_solution_and_deviance(self):
        with mp.workdps(80):
            counts = [2, 4, 9]
            gene = Gene.prepare(counts, [2] * 3, [[1]] * 3)
            fit = fit_glm(gene, "0.25")
            self.assert_close(fit.coefficients[0], mp.log(mp.mpf(5) / 2))
            self.assert_close(fit.covariance[0][0], mp.mpf("0.15"))
            self.assertTrue(all(abs(mean - 5) < mp.mpf("1e-49") for mean in fit.means))
            deviance = -2 * mp.fsum(mp.log(
                math.comb(count + 3, count) * (mp.mpf(4) / 9) ** 4 * (mp.mpf(5) / 9) ** count
            ) for count in counts)
            self.assert_close(fit.deviance, deviance)
            self.assert_close(wald(fit, [1])["statistic"], mp.log(mp.mpf(5) / 2) / mp.sqrt(mp.mpf("0.15")))

    def test_glm_step_resolves_a_gain_below_objective_rounding(self):
        with mp.workdps(80):
            gene = Gene.prepare([2, 4, 9], [2] * 3, [[1]] * 3)
            objective = GlmObjective(gene, "1e-8", None)
            optimum = mp.log(mp.mpf(5) / 2)
            beta = mp.matrix([optimum - mp.mpf("1e-51")])
            step = mp.matrix([mp.mpf("1e-51")])
            gain = objective.gain(beta, objective.means(beta), step)
            curvature = mp.mpf(15) / (1 + 5 * mp.mpf("1e-8"))
            self.assert_close(gain / (curvature * step[0] ** 2 / 2), 1, "1e-27")

    def test_weighted_cox_reid_and_prior_score(self):
        with mp.workdps(80):
            counts = [1, 21, 0, 3]
            means = list(map(mp.mpf, [2, 4, 3, 5]))
            weights = list(map(mp.mpf, ["0.9", "2", "0", "0.005"]))
            gene = Gene.prepare(counts, [1] * 4, [[1, 0], [1, 0], [1, 1], [1, 2]], weights)
            objective = DispersionObjective(gene, means, prior=("1.4", "0.35"))
            for point in (mp.mpf(-18), mp.mpf("-0.4"), mp.mpf(3)):
                self.assert_close(objective.score(point), mp.diff(objective.value, point))
            point = mp.mpf("-0.4")
            unadjusted = DispersionObjective(gene, means, prior=("1.4", "0.35"), cox_reid=False)
            determinant = mp.fsum(mean / (1 + mp.exp(point) * mean) for mean in means[:2])
            self.assert_close(objective.value(point), unadjusted.value(point) - mp.log(determinant) / 2)

    def test_dispersion_root_and_bound_routes_at_two_precisions(self):
        def fit(digits, intervals):
            with mp.workdps(digits):
                gene = Gene.prepare([0, 20], [1, 1], [[1], [1]])
                objective = DispersionObjective(gene, [10, 10])
                self.assertEqual(fit_dispersion(objective, ["1e-8", "0.01"], intervals).route,
                                 "upper_bound")
                self.assertEqual(fit_dispersion(objective, [25, 50], intervals).route,
                                 "lower_bound")
                result = fit_dispersion(objective, ["1e-8", 50], intervals)
                self.assertEqual(result.route, "interior_root")
                self.assertEqual(result.stationary_points, 1)
                self.assert_close(result.score, mp.zero)
                return result.dispersion

        coarse = fit(70, 24)
        fine = fit(95, 48)
        with mp.workdps(95):
            self.assert_close(coarse, fine)

    def test_same_sign_endpoints_can_contain_the_global_maximum(self):
        class Objective:
            def value(self, point):
                return point ** 3 / 3 - point

            def score(self, point):
                return point ** 2 - 1

        with mp.workdps(80):
            result = fit_dispersion(Objective(), [mp.exp(-2), mp.exp(mp.mpf("1.5"))])
            self.assertEqual(result.stationary_points, 2)
            self.assertEqual(result.route, "interior_root")
            self.assert_close(result.dispersion, mp.exp(-1))

    def test_nested_likelihood_ratio_and_log_tails(self):
        with mp.workdps(80):
            case = dict(counts=[2, 3, 20, 33], offsets=[1] * 4,
                        design=[[1, 0], [1, 0], [1, 1], [1, 1]],
                        glm=dict(dispersion="0.5", contrast=[0, 1], reduced_design=[[1]] * 4))
            result = evaluate_case(case, 48)
            self.assert_close(result["glm"]["coefficients"][1], mp.log(mp.mpf("10.6")))
            likelihood_ratio = result["likelihood_ratio"]
            statistic = likelihood_ratio["statistic"]
            self.assertGreater(statistic, 0)
            self.assertEqual(likelihood_ratio["degrees_of_freedom"], 1)
            self.assert_close(likelihood_ratio["log_pvalue"], mp.log(mp.erfc(mp.sqrt(statistic / 2))))
            case["glm"]["reduced_design"] = [[-1], [1], [0], [0]]
            with self.assertRaisesRegex(ValueError, "not nested"):
                evaluate_case(case, 48)


if __name__ == "__main__":
    unittest.main()
