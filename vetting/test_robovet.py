"""Tests for the significant-secondary logic in RoboVet.sig_sec

Run with
    python vetting/test_robovet.py
"""

import unittest

import RoboVet


def makeModshift(sig_sec, sig_ter, sig_pos, sig_pri=20.):
    return {'mod_sig_pri': sig_pri, 'mod_sig_sec': sig_sec,
            'mod_sig_ter': sig_ter, 'mod_sig_pos': sig_pos,
            'mod_sig_oe': 0., 'mod_sig_fa1': 7., 'mod_sig_fa2': 3.,
            'mod_Fred': 1.}


class TestSigSec(unittest.TestCase):

    def testTruthTable(self):
        """Secondary must be significant and stronger than the tertiary and
        the positive event, each comparison skipped only if that event is absent
        (<= 0), as in the Kepler DR24/DR25 Robovetter"""
        # (sig_sec, sig_ter, sig_pos, expected flag)
        cases = [
            (10., 0., 0., 1),    # Significant secondary, no tertiary or positive event
            (5., 0., 0., 0),     # Secondary below sig_fa1
            (10., 2., 0., 1),    # Secondary well above tertiary
            (10., 8., 0., 0),    # Tertiary comparable to secondary: not unique
            (10., -1., 0., 1),   # Tertiary absent
            (10., 0., 2., 1),    # Secondary well above positive event
            (10., 0., 8., 0),    # Positive event comparable to secondary
            (10., 0., -1., 1),   # Positive event absent
            (10., 8., 8., 0),
            (10., 2., 2., 1),
        ]
        for sig_sec, sig_ter, sig_pos, expected in cases:
            out = RoboVet.sig_sec(makeModshift(sig_sec, sig_ter, sig_pos))
            self.assertEqual(out['sig_sec_flag'], expected,
                             "sig_sec=%g sig_ter=%g sig_pos=%g: flag %i, expected %i"
                             % (sig_sec, sig_ter, sig_pos, out['sig_sec_flag'], expected))


if __name__ == "__main__":
    unittest.main()
