import unittest
import copy

import numpy as np
from astropy.io import fits


from hipercam import Winhead, Window, CCD, HipercamError

class TestCCDPercentile(unittest.TestCase):
    """Tests of CCD.percentile."""

    def test_ccd_percentile_sample(self):
        # a CCD with a range of values: sampling should give nearly the same
        # percentiles, from fewer pixels, and none at all if small enough
        rng = np.random.default_rng(3)
        winds = []
        # windows of different sizes, as they can be
        for n, (llx, lly, nx, ny) in enumerate(((1, 1, 1000, 800), (1025, 1, 900, 700))):
            win = Winhead(llx, lly, nx, ny, 1, 1, 'LL')
            winds.append((str(n), Window(win, rng.normal(1000., 50., (win.ny, win.nx)))))
        ccd = CCD(winds, 2048, 1024)
        exact = ccd.percentile((5., 95.))
        sampled = ccd.percentile((5., 95.), sample=True)
        self.assertTrue(np.allclose(exact, sampled, atol=2.),
                        'sampled percentiles too far from exact ones')
        self.assertTrue(np.array_equal(exact, ccd.percentile((5., 95.), sample=False)),
                        'percentiles should be exact unless sample is True')
        self.assertTrue(np.array_equal(
            exact, ccd.percentile((5., 95.), sample=True, sampling_limit=10**7)),
            'percentiles should be exact when the pixels are under sampling_limit')
        # also for a sub-region
        region = (1., 500., 1., 500.)
        self.assertTrue(np.allclose(
            ccd.percentile(50., *region), ccd.percentile(50., *region, sample=True, sampling_limit=1000),
            atol=5.), 'sampled percentile of a region too far from exact one')


class TestCCD(unittest.TestCase):
    """Provides simple tests of CCD methods and attributes.

    """

    def setUp(self):

        # build a CCD
        self.level1 = 10.
        win1 = Winhead(31,41,5,5,1,2)
        data1 = np.empty((win1.ny,win1.nx))
        data1[:] = self.level1
        wind1 = Window(win1,data1)

        self.level3 = 20.
        win2 = Winhead(250,561,5,5,1,2)
        data2 = np.empty((win1.ny,win1.nx))
        data2[:] = self.level3
        wind2 = Window(win2,data2)

        winds = ((1,wind1),(3,wind2))

        head = fits.Header()
        head['OBJECT'] = ('Fake 1','Name')
        self.ccd = CCD(winds, 2048, 1024, head)

    def test_ccd_copy(self):
        ccd = self.ccd.copy()
        ccd[1].data[0,0] = 0.
        self.assertEqual(ccd[1].data[0,0]+self.level1,self.ccd[1].data[0,0],
                         'copy of CCD failed')

        ccd = copy.copy(self.ccd)
        ccd[1].data[0,0] = 0.
        self.assertEqual(ccd[1].data[0,0]+self.level1,self.ccd[1].data[0,0],
                         'copy.copy of CCD failed')

        ccd = copy.deepcopy(self.ccd)
        ccd[1].data[0,0] = 0.
        self.assertEqual(ccd[1].data[0,0]+self.level1,self.ccd[1].data[0,0],
                         'copy.deepcopy of CCD failed')

    def test_ccd_iadd(self):
        self.ccd += 5.
        self.assertTrue(self.ccd[1].data[0,0] == self.level1 + 5.
                        and self.ccd[3].data[0,0] == self.level3 + 5.,
                        'in place addition of a constant to a CCD failed')

    def test_ccd_isub(self):
        self.ccd -= 5.
        self.assertTrue(self.ccd[1].data[0,0] == self.level1 - 5.
                        and self.ccd[3].data[0,0] == self.level3 - 5.,
                        'in place subtraction of a constant from a CCD failed')

    def test_ccd_imul(self):
        self.ccd *= 2.
        self.assertTrue(self.ccd[1].data[0,0] == 2.*self.level1
                        and self.ccd[3].data[0,0] == 2.*self.level3,
                        'in place multiplication of a CCD by a constant failed')

    def test_ccd_idiv(self):
        self.ccd /= 2.
        self.assertTrue(self.ccd[1].data[0,0] == self.level1/2.
                        and self.ccd[3].data[0,0] == self.level3/2.,
                        'in place division of a CCD by a constant failed')

    def test_ccd_add(self):
        ccd = self.ccd + 5.
        self.assertTrue(ccd[1].data[0,0] == self.level1 + 5.
                        and ccd[3].data[0,0] == self.level3 + 5.,
                        'addition of a constant to a CCD failed')

if __name__ == '__main__':
    unittest.main()
