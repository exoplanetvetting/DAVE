"""Tests for covar.computeProbabilityOfObservedOffset

Run with
    python misc/test_covar.py
"""

from __future__ import division
import unittest

import matplotlib
matplotlib.use('Agg')
import numpy as np

import covar


class TestProbabilityOfObservedOffset(unittest.TestCase):

    def falseAlarmRate(self, n, threshold, nTrial=10000, seed=1234):
        """Fraction of trials with no true offset that exceed ``threshold``"""
        rng = np.random.RandomState(seed)
        # Correlated scatter with unequal widths, centred on the origin
        a = np.array([[0.05, 0.00], [0.03, 0.02]])
        nFail = 0
        for i in range(nTrial):
            xy = np.dot(rng.randn(n, 2), a.T)
            prob, s = covar.computeProbabilityOfObservedOffset(xy[:, 0], xy[:, 1])
            if prob > threshold:
                nFail += 1
        return nFail / float(nTrial)

    def testFalseAlarmRate(self):
        """With Gaussian scatter and no offset, prob > 0.99 should happen ~1% of the time"""
        for n in [3, 5, 10, 20]:
            rate = self.falseAlarmRate(n, 0.99)
            # Binomial sd for 10000 trials is 0.001
            self.assertTrue(abs(rate - 0.01) < 0.004,
                            "N=%i: false-alarm rate %.4f, expected 0.01" % (n, rate))

    def testKnownValue(self):
        """Compare with a direct evaluation of Hotelling's T^2 test"""
        x = np.array([0.10, -0.05, 0.20, 0.07, 0.15])
        y = np.array([0.02, 0.08, -0.03, 0.11, 0.06])
        n = len(x)
        d = np.array([np.mean(x), np.mean(y)])
        t2 = n * np.dot(d, np.linalg.solve(np.cov(x, y), d))
        prob, s = covar.computeProbabilityOfObservedOffset(x, y)
        self.assertAlmostEqual(s, t2, places=8)
        # For n=5 and 2 dimensions, (n-2)/(2(n-1)) T^2 ~ F(2, 3), whose cdf is
        # 1 - (1 + 2F/3)^(-3/2)
        F = (n - 2) / (2. * (n - 1)) * t2
        self.assertAlmostEqual(prob, 1 - (1 + 2 * F / 3.)**(-1.5), places=8)

    def testTwoPoints(self):
        """Two points have a singular covariance, so no probability can be computed"""
        prob, s = covar.computeProbabilityOfObservedOffset(np.array([0.1, 0.2]),
                                                           np.array([0.3, 0.1]))
        self.assertTrue(np.isnan(prob))
        self.assertRaises(ValueError, covar.computeProbabilityOfObservedOffset,
                          np.array([0.1]), np.array([0.3]))


if __name__ == "__main__":
    unittest.main()
