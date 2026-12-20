# Licensed under a 3-clause BSD style license - see LICENSE.rst
"""
Code for profile fitting. Currently supports symmetric 2D Gaussian and
Moffat profiles plus constants.
"""

import numpy as np
from scipy.optimize import least_squares

from . import _fitting_cpp
from .core import HipercamError
from .window import Window

__all__ = ("combFit", "fitMoffat", "fitGaussian", "moffat", "gaussian", "Pfit")


def combFit(
    wind,
    sigma,
    method,
    sky,
    height,
    x,
    y,
    fwhm,
    fwhm_min,
    fwhm_fix,
    beta,
    beta_max,
    beta_fix,
    thresh,
    ndiv=0,
    max_nfev=None,
    ls_tol=1e-8,
):
    """Fits a stellar profile in a :class:Window using either a 2D Gaussian
    or Moffat profile. This is a convenience wrapper of fitMoffat and
    fitGaussian because one often wants both options.

    Arguments::

        wind : :class:`Window`
            the Window containing the stellar profile to fit.

        sigma : np.array
            array of sigma estimates matching dimensions of wind. Modified
            on exit. Rejected points will be negative.

        method : string
            fitting method 'g' for Gaussian, 'm' for Moffat

        sky : float
            initial sky level

        height : float
            initial peak height

        x : float
            initial central X value

        y : float
            initial central Y value

        fwhm : float
            initial FWHM, unbinned pixels.

        fwhm_min : float
            minimum FWHM, unbinned pixels.

        fwhm_fix : bool
            fix the FWHM (i.e. don't fit it)

        beta : float [if method == 'm']
            exponent of Moffat function

        beta_max : float [if method == 'm']
            maximum beta

        beta_fix : bool [if method == 'm']
            fix beta (i.e. don't fit it)

        thresh : float
            threshold in terms of RMS for rejection. The RMS is obtained from
            read and gain but scaled by the sqrt(chi**2/d.o.f). Typical value
            = 4. The first fit is carried out with 2*thresh as the rejection
            threshold to avoid spurious rejections.

        ndiv : int
            Parameter controlling treatment of sub-pixellation. If ndiv > 0,
            every pixel in `wind` will be sub-divided first into unbinned
            pixels, and then each unbinned pixel will be split into a square
            array of ndiv by ndiv points. The profile will be evaluated and
            averaged over each of these points. Thus if the pixels in `wind`
            are binned xbin by ybin, there will be xbin*ybin*ndiv**2
            evaluations per pixel. This is to cope with the case where the
            seeing is becoming small compared to the pixels, but obviously
            will slow things. To simply evaluate the profile once at the
            centre of each pixel in `wind`, set ndiv = 0.

        max_nfev : int or None
           maximum number of function evaluations during fits.
           Passed directly to scipy.optimize.least_squares.

        ls_tol : float or None
            tolerance for least squares termination.
            Used to set ftol, xtol and gtol in scipy.optimize.least_squares.


    Returns:: (pars, epars, extras)

    where::

       pars : tuple
          (sky, height, x, y, fwhm, beta), the fitted parameters
          (`beta` == 0 if `method`=='g')

       epars : tuple
          (esky, eheight, ex, ey, efwhm, ebeta), fitted standard errors.
          `ebeta` == -1 if `method`=='g'; `efwhm` == -1 if the FWHM was fixed
          or it hit the minimum value.

       extras : tuple
          (fit,x,y,chisq,nok,nrej,npar,message) -- `fit` is an Window
          containing the best fit; `x` and `x` are the X and Y coordinates of
          the pixels; `chisq` is the chi**2 of the fit; `nok`
          is the number of points fitted; `nrej` is the number rejected;
          `npar` is the number of parameters fitted; `message` summarises the
          fit values. `x`  and `y` are 2D numpy arrays matching
          the dimensions of the data.

    Raises a HipercamError if least_squares fails.

    """

    if method == "g":
        # gaussian fit
        (
            (sky, height, x, y, fwhm),
            (esky, eheight, ex, ey, efwhm),
            (fit, X, Y, chisq, nok, nrej, npar, nfev),
        ) = fitGaussian(
            wind,
            sigma,
            sky,
            height,
            x,
            y,
            fwhm,
            fwhm_min,
            fwhm_fix,
            thresh,
            ndiv,
            max_nfev,
            ls_tol,
        )

    elif method == "m":
        # moffat fit
        (
            (sky, height, x, y, fwhm, beta),
            (esky, eheight, ex, ey, efwhm, ebeta),
            (fit, X, Y, chisq, nok, nrej, npar, nfev),
        ) = fitMoffat(
            wind,
            sigma,
            sky,
            height,
            x,
            y,
            fwhm,
            fwhm_min,
            fwhm_fix,
            beta,
            beta_max,
            beta_fix,
            thresh,
            ndiv,
            max_nfev,
            ls_tol,
        )

    else:
        raise NotImplementedError(f"Fitting method = {method} method not implemented")

    if method == "g":
        message = (
            f"x,y= {x:.2f}({ex:.2f}), {y:.2f}({ey:.2f}),"
            f" FWHM= {fwhm:.2f}({efwhm:.2f}),"
            f" peak= {height:.1f}({eheight:.1f}),"
            f" sky= {sky:.1f}({esky:.1f}),"
            f" counts= {(fit - sky).sum():.0f}, chi**2= {chisq:.1f},"
            f" nok= {nok}, nrej= {nrej}, nfev= {nfev}"
        )
        beta, ebeta = 0.0, -1.0
    elif method == "m":
        message = (
            f"x,y= {x:.2f}({ex:.2f}), {y:.2f}({ey:.2f}),"
            f" FWHM= {fwhm:.2f}({efwhm:.2f}),"
            f" peak= {height:.1f}({eheight:.1f}),"
            f" sky= {sky:.1f}({esky:.1f}),"
            f" counts= {(fit - sky).sum():.0f}, "
            f" beta= {beta:.2f}({ebeta:.2f}),"
            f" chi**2= {chisq:.1f},"
            f" nok= {nok}, nrej= {nrej}, nfev= {nfev}"
        )

    return (
        (sky, height, x, y, fwhm, beta),
        (esky, eheight, ex, ey, efwhm, ebeta),
        (fit, X, Y, chisq, nok, nrej, npar, nfev, message),
    )


################################
#
# Symmetric 2D Moffat + constant
#
################################


def fitMoffat(
    wind,
    sigma,
    sky,
    height,
    xcen,
    ycen,
    fwhm,
    fwhm_min,
    fwhm_fix,
    beta,
    beta_max,
    beta_fix,
    thresh,
    ndiv,
    max_nfev=None,
    ls_tol=1e-8,
):
    """Fits the profile of one target in a Window with a symmetric 2D Moffat
    profile plus a constant "c + h/(1+alpha**2)**beta" where r is the distance
    from the centre of the aperture. The constant alpha is determined by the
    parameters `fwhm` and `beta`. The routine returns the fitted parameters,
    the covariances and a few extras including the best fit itself. The FWHM
    can be constrained to lie above a lower limit which can be useful when
    data are heavily binned. If when `fwhm_fix` == False, the first fit with a
    free FWHM fails, the routine will try again with the fwhm held fixed at
    its input value `fwhm`. Similarly the Moffat exponent beta can be limited
    to a maximum value as Moffat profiles are degenerate with Gaussians for
    large beta.

    Arguments::

        wind : :class:`Window`
            the Window with the data to be fitted. Ideally should contain
            only one target, so chopping down to a small region around
            the target of interest is usually a good idea.

        sigma : np.array
            array of sigma estimates matching dimensions of wind. Modified on
            exit; rejected points are multiplied by -1

        sky : float or None
            initial value of the (assumed constant) sky background (counts
            per pixel). Set None to ignore (i.e. regard as = 0)

        height : float
            initial peak height of profile (counts)

        xcen : float
            initial X value at centre of profile (unbinned absolute
            coordinates)

        ycen : float
            initial Y value at centre of profile (unbinned absolute
            coordinates)

        fwhm : float
            initial FWHM (unbinned pixels).

        fwhm_min : float
            minimum value to allow FWHM to go to. Useful for heavily binned
            data especially where all signal might be in a single pixel to
            prevent going to silly values. Routine first fits with a free
            FWHM. If it goes below this value it tries again, setting to
            this value. (unbinned pixels)

        fwhm_fix : bool
            fix the FWHM at the value `fwhm` during fits. Should be a bit
            faster and more robust.

        beta : float
            initial value of Moffat exponent beta

        beta_max : float
            maximum value to allow beta to go to. For large beta,
            Moffat profiles degenerate into guassians. The routines
            tries with a free beta, but restarts if beta goes above
            this value.

        beta_fix : bool
            fix beta at its initial value during fits. Should be a bit
            faster and more robust.

        read : float | array
            readout noise, from which weights are generated (RMS counts)

        gain : float | array
            gain, from which weights are generated (e- per count)

        thresh : float
            threshold in terms of RMS for rejection. The RMS is obtained from
            read and gain but scaled by the sqrt(chi**2/d.o.f). Typical value
            = 4

        ndiv : int
            Parameter controlling treatment of sub-pixellation. If ndiv > 0,
            every pixel will be sub-divided first into unbinned pixels, and
            then each unbinned pixels will be split into a square array of
            ndiv by ndiv points. The profile will be evaluated and averaged
            over each of these points. Thus if the pixels in `wind` are binned
            xbin by ybin, there will be xbin*ybin*ndiv**2 evaluations per
            pixel. This is to cope with the case where the seeing is becoming
            small compared to the pixels, but obviously will slow things. To
            simply evaluate the profile once at the centre of each pixel in
            `wind`, set ndiv = 0.

        max_nfev : int or None
           maximum number of function evaluations during fits.
           Passed directly to scipy.optimize.least_squares.

        ls_tol : float or None
            tolerance for least squares termination.
            Used to set ftol, xtol and gtol in scipy.optimize.least_squares.

    Returns:: tuple

        (pars, sigs, extras) where::

           pars : tuple
                (sky, height, xcen, yce, fwhm, beta), the fitted parameters.
                fwhm = fwhm_min if initial fit returns an fwhm < fwhm_min,
                or == initial fwhm if fwhm_fix == True. sky = 0 if sky
                not fitted.

           sigs : tuple
                (skye, heighte, xcene, ycene, fwhme, betae), standard errors
                on the fit parameters. If fwhm defaults to `fwhm_min` or
                `fwhm_fix` == True, then `fwhme` will come back as -1. If
                the sky is not fitted, skye comes back as -1.

           extras : tuple
                (fit, x, y, chisq, nok, nrej, npar, nfev) where: `fit`
                is an :class:`Window` containing the best fit; `x` and
                `y` are the x and y positions of all pixels (2D numpy
                arrays); `chisq` is the raw chi**2; `nok` is the
                number of points fitted; `nrej` is the number
                rejected; `npar` is the number of parameters fitted (3
                to 6), `nfev` is the number of functions evaluations.

    The program re-scales the uncertainties on the fit parameters by
    sqrt(chi**2/ndof) where ndof is the number of degrees of freedom =
    number of points - 5 or 6, depending on the fit. This allows for
    poor values of `read` and `gain` to a certain extent, which happen
    especially if a sky background has been removed at the start. The
    value of `sigma` on any rejected pixel is < 0.

    Raises a HipercamError if the least_squares fails.

    """

    if fwhm < fwhm_min:
        raise HipercamError(f"fwhm < fwhm_min ({fwhm} < {fwhm_min})")

    if beta > beta_max:
        raise HipercamError(f"beta > beta_max ({beta} > {beta_max})")

    # construct function object for Moffat fit. First the mode.
    mode = "" if sky is None else "s"
    mode = mode if fwhm_fix else mode + "f"
    mode = mode if beta_fix else mode + "b"
    mfit = Mfit(wind, sigma, ndiv, mode, fwhm, beta)

    mode_switch = False

    first_fit = True
    nfev = 0
    while True:
        # retrieve current fit mode
        mode = mfit.mode

        # Rejection loop. There is a break statement at the end of the
        # loop if no pixels have been rejected.

        # set parameters
        param = mfit.set_par(sky, height, xcen, ycen, fwhm, beta)

        # carry out fit
        res = least_squares(
            mfit.fun,
            param,
            jac=mfit.jac,
            method="lm",
            max_nfev=max_nfev,
            ftol=ls_tol,
            xtol=ls_tol,
            gtol=ls_tol,
        )
        if not res.success:
            raise HipercamError(res.message)
        nfev += res.nfev

        # get Jacobian
        try:
            # try / except for singularity
            covar = np.linalg.inv(res.jac.T @ res.jac)
        except (np.linalg.LinAlgError, ValueError) as err:
            raise HipercamError(err)

        param = res.x
        skyf, heightf, xf, yf, fwhmf, betaf = mfit.get_par(param)
        fwhmf = abs(fwhmf)

        if mode.find("b") > -1 and betaf > beta_max:
            # switch to fixed beta fit
            beta = beta_max
            mfit.set_mode(mode.replace("b", ""), fwhm, beta)

        elif mode.find("f") > -1 and fwhmf < fwhm_min:
            # switch to fixed fwhm fit
            mfit.set_mode(mode.replace("f", ""), fwhm_min, beta)

        else:
            # no mode switch, compute fit
            fit = Window(wind, mfit.model(param))

            covs = np.diag(covar)
            if (covs < 0).any():
                raise HipercamError("Negative covariance in fitMoffat")

            # compute chi**2 and number of OK points
            ok = mfit.mask & (sigma > 0)
            resid = (wind.data - fit.data) / sigma
            chisq = (resid[ok] ** 2).sum()
            nok1 = len(resid[ok])
            sfac = np.sqrt(chisq / nok1)

            # reject any above the defined threshold
            if first_fit:
                # first fit carried out with higher threshold for safety
                sigma[ok & (np.abs(resid) > 2 * sfac * thresh)] *= -1
            else:
                sigma[ok & (np.abs(resid) > sfac * thresh)] *= -1

            # check whether any have been rejected
            ok = mfit.mask & (sigma > 0)
            nok = len(sigma[ok])

            if nok == nok1:
                # no more pixels have been rejected.  calculate how
                # many have been, re-scale the uncertainties to
                # reflect the actual chi**2
                nrej = len(sigma[mfit.mask]) - nok
                skyfe, heightfe, xfe, yfe, fwhmfe, betafe = mfit.get_epar(
                    sfac * np.sqrt(covs)
                )
                if not first_fit:
                    # always carry out at least 1
                    break
            first_fit = False

    # Make sure all regions masked off have sigma < 0
    sigma[~mfit.mask] = -np.abs(sigma[~mfit.mask])

    # OK we are done.
    extras = (fit, mfit.x, mfit.y, chisq, nok, nrej, len(param), nfev)

    if sky is None:
        return (
            (0.0, heightf, xf, yf, fwhmf, betaf),
            (-1.0, heightfe, xfe, yfe, fwhmfe, betafe),
            extras,
        )
    else:
        return (
            (skyf, heightf, xf, yf, fwhmf, betaf),
            (skyfe, heightfe, xfe, yfe, fwhmfe, betafe),
            extras,
        )


def moffat(x, y, sky, height, xcen, ycen, fwhm, beta, xbin, ybin, ndiv):
    """
    Returns a numpy array corresponding to the ordinate grids in xy
    set to a Moffat profile plus a constant. Defined by
    sky + height/(1+alpha*r**2)**beta where r is the distance from the
    centre and alpha is set to give the desired FWHM given the exponent
    beta. As beta becomes large, this tends to a Gaussian shape but has
    more extended wings at low beta.

    Parameters:

      x  : numpy array
         the X ordinates over which you want to compute the
         profile. They should be measured in term of unbinned pixels.

      y  : numpy array
         the Y ordinates over which you want to compute the
         profile. They should be measured in term of unbinned pixels.
         Must have the same shape as `x`.

      sky : float
         sky background.

      height : float
         height of central peak

      xcen : float
         X-ordinate of centre

      ycen : float
         Y-ordinate of centre

      fwhm : float
         FWHM of the profile

      beta : float
         Moffat exponent

      xbin : int
         X-size of pixels in terms of unbinned pixels, i.e. the binning factor in X

      ybin : int
         Y-size of pixels in terms of unbinned pixels, i.e. the binning factor in Y

      ndiv : int
         Parameter controlling treatment of sub-pixellation. If > 0, every
         pixel will be sub-divided first into unbinned pixels, and then each
         unbinned pixel will be split into a square array of ndiv by ndiv
         points. The profile will be evaluated and averaged over each of these
         points. Thus if the pixels are binned xbin by ybin, there will be
         xbin*ybin*ndiv**2 evaluations per pixel. This is to cope with the
         case where the seeing is becoming small compared to the pixels, but
         obviously will slow things. To simply evaluate the profile once at
         the centre of each pixel, set ndiv = 0.

    Returns:: a numpy array with the same shape as `x` and `y`, containing the
    Moffat profile plus constant evaluated at each coordinate pair.

    """
    return _fitting_cpp.moffat(
        x, y, sky, height, xcen, ycen, fwhm, beta, xbin, ybin, ndiv
    )


def dmoffat(
    x, y, sky, height, xcen, ycen, fwhm, beta, xbin, ybin, ndiv, comp_dfwhm, comp_dbeta
):
    """Returns a list of numpy arrays corresponding to the ordinate grids
    in xy set to the partial derivatives of a Moffat profile plus a
    constant. Defined by sky + height/(1+alpha*r**2)**beta where r is
    the distance from the centre and alpha is set to give the desired
    FWHM given the exponent beta. As beta becomes large, this tends to
    a Gaussian shape but has more extended wings at low beta. The
    partial derivatives are in the order of the parameters.

    Parameters:

      x  : numpy array
         the X ordinates over which you want to compute the
         profile. They should be measured in term of unbinned pixels.

      y  : numpy array
         the Y ordinates over which you want to compute the
         profile. They should be measured in term of unbinned pixels.
         Must have the same shape as `x`.

      sky : float or None
         sky background. If `None` it will be ignored.

      height : float
         height of central peak

      xcen : float
         X-ordinate of centre

      ycen : float
         Y-ordinate of centre

      fwhm : float
         FWHM of the profile

      beta : float
         Moffat exponent

      xbin : int
         X-size of pixels in terms of unbinned pixels, i.e. the
         binning factor in X

      ybin : int
         Y-size of pixels in terms of unbinned pixels, i.e. the
         binning factor in Y

      ndiv : int
         Parameter controlling treatment of sub-pixellation. If > 0, every
         pixel will be sub-divided first into unbinned pixels, and then each
         unbinned pixels will be split into a square array of ndiv by ndiv
         points. The profile will be evaluated and averaged over each of these
         points. Thus if the pixels are binned xbin by ybin, there will be
         xbin*ybin*ndiv**2 evaluations per pixel. This is to cope with the
         case where the seeing is becoming small compared to the pixels, but
         obviously will slow things. To simply evaluate the profile once at
         the centre of each pixel, set ndiv = 0.

      comp_dfwhm : bool
         compute derivative wrt FWHM (or not). If False, derivative with respect
         to FWHM will not be computed

      comp_dbeta : bool
         compute derivative wrt beta (or not). If False, derivative with respect
         to beta will not be computed.

    Returns:: in all cases a 6-element tuple is returned, but
    depending upon the comp flags only the first 4, 5 or 6 elements
    may be useful.

    """
    return _fitting_cpp.dmoffat(
        x,
        y,
        sky,
        height,
        xcen,
        ycen,
        fwhm,
        beta,
        xbin,
        ybin,
        ndiv,
        comp_dfwhm,
        comp_dbeta,
    )


def _mask(wind, x, y):
    """Returns circular mask centred on wind, extending to nearest side"""
    x1, x2 = wind.x(0), wind.x(wind.nx - 1)
    y1, y2 = wind.y(0), wind.y(wind.ny - 1)
    xc, yc = (x1 + x2) / 2, (y1 + y2) / 2.0
    rad = 1.01 * min((x2 - x1) / 2, (y2 - y1) / 2)
    return (x - xc) ** 2 + (y - yc) ** 2 < rad**2


class Mfit:
    """Object providing 'fun' and 'jac' methods for least_squares for
    Moffat models. Eight operating modes each of which allows the
    following to be free [else not]. Sky assumed = 0 when not free.

       mode == 'sfb' : sky, FWHM, beta
       mode == 'sb' : sky, beta
       mode == 'sf' : sky, FWHM
       mode == 's' : sky
       mode == 'fb' : FWHM, beta
       mode == 'b' : beta
       mode == 'f' : FWHM
       mode == '' : None of the above.

    It is up to the user to set the values of fwhm and beta
    appropriate to the mode. A method 'set_mode' provides some basic
    checks.

    """

    def __init__(self, wind, sigma, ndiv, mode, fwhm=None, beta=None):
        """
        Arguments::

          wind : Window
             the Window containing data to fit

          sigma : np.array
             matching array of uncertainties

          ndiv  : int
             pixel sub-division factor. See comments in fitMoffat
        """
        x = wind.x(np.arange(wind.nx))
        y = wind.y(np.arange(wind.ny))
        self.x, self.y = np.meshgrid(x, y)
        self.data = wind.data
        self.xbin = wind.xbin
        self.ybin = wind.ybin
        self.ndiv = ndiv
        self.sigma = sigma
        self.mask = _mask(wind, self.x, self.y)
        self.ok = self.mask & (self.sigma > 0)
        self.ok_indices = np.flatnonzero(self.ok.ravel()).astype(np.int64)

        self.set_mode(mode, fwhm, beta)

    def set_mode(self, mode, fwhm, beta):
        """Set the operation mode with some light checks"""
        if mode not in ("sfb", "sb", "sf", "s", "fb", "b", "f", ""):
            raise HipercamError("invalid mode = {:s}".format(mode))
        self.mode = mode

        self.fwhm = fwhm
        self.beta = beta
        self.comp_fwhm = mode.find("f") > -1
        self.comp_beta = mode.find("b") > -1
        if (self.fwhm is None and not self.comp_fwhm) or (
            self.beta is None and not self.comp_beta
        ):
            raise HipercamError("invalid mode / fwhm / beta combination")

        # Precompute derivative indices (moved out of jac() for performance)
        if mode == "sfb":
            self.inds = (0, 1, 2, 3, 4, 5)
        elif mode == "sb" or mode == "sf":
            self.inds = (0, 1, 2, 3, 4)
        elif mode == "s":
            self.inds = (0, 1, 2, 3)
        elif mode == "fb":
            self.inds = (1, 2, 3, 4, 5)
        elif mode == "b" or mode == "f":
            self.inds = (1, 2, 3, 4)
        elif mode == "":
            self.inds = (1, 2, 3)

    def get_par(self, param):
        """Gets parameters (sky, height, xcen, ycen, fwhm, beta) according to
        current least_squares parameter vector, accounting for the
        operating mode. All six are returned in each case, even when this
        is meaningless.

        """
        if self.mode == "sfb":
            sky, height, xcen, ycen, fwhm, beta = param
        elif self.mode == "sb":
            sky, height, xcen, ycen, beta = param
            fwhm = self.fwhm
        elif self.mode == "sf":
            sky, height, xcen, ycen, fwhm = param
            beta = self.beta
        elif self.mode == "s":
            sky, height, xcen, ycen = param
            fwhm = self.fwhm
            beta = self.beta
        elif self.mode == "fb":
            height, xcen, ycen, fwhm, beta = param
            sky = 0.0
        elif self.mode == "b":
            height, xcen, ycen, beta = param
            sky = 0.0
            fwhm = self.fwhm
        elif self.mode == "f":
            height, xcen, ycen, fwhm = param
            sky = 0.0
            beta = self.beta
        elif self.mode == "":
            height, xcen, ycen = param
            sky = 0.0
            fwhm = self.fwhm
            beta = self.beta
        else:
            raise HipercamError("invalid mode")

        return (sky, height, xcen, ycen, fwhm, beta)

    def set_par(self, sky, height, xcen, ycen, fwhm, beta):
        """Sets parameters (sky, height, xcen, ycen, fwhm, beta) into correct
        vector for least_squares according to the operating mode

        Argument::

            param : 1D array
                unpacks to (sky, height, xcen, ycen, fwhm, beta) where:
                'sky' is the background per pixel; 'height' is the
                central height of the Moffat function; 'xcen' and 'ycen'
                are the ordinates of its centre in unbinned CCD pixels
                with (1,1) at the left corner of the physical imagine
                area; 'fwhm' is the FWHM in unbinned

        """
        if self.mode == "sfb":
            return (sky, height, xcen, ycen, fwhm, beta)
        elif self.mode == "sb":
            return (sky, height, xcen, ycen, beta)
        elif self.mode == "sf":
            return (sky, height, xcen, ycen, fwhm)
        elif self.mode == "s":
            return (sky, height, xcen, ycen)
        elif self.mode == "fb":
            return (height, xcen, ycen, fwhm, beta)
        elif self.mode == "b":
            return (height, xcen, ycen, beta)
        elif self.mode == "f":
            return (height, xcen, ycen, fwhm)
        elif self.mode == "":
            return (height, xcen, ycen)
        else:
            raise HipercamError("invalid mode")

    def get_epar(self, param):
        """Gets parameter errors (skye, heighte, xcene, ycene, fwhme, betae)
        passed a vector of errors, accounting for the operating
        mode. All six are returned in each case, with fixed ones set =
        -1

        """
        if self.mode == "sfb":
            skye, heighte, xcene, ycene, fwhme, betae = param
        elif self.mode == "sb":
            skye, heighte, xcene, ycene, betae = param
            fwhme = -1.0
        elif self.mode == "sf":
            skye, heighte, xcene, ycene, fwhme = param
            betae = -1.0
        elif self.mode == "s":
            skye, heighte, xcene, ycene = param
            fwhme = -1.0
            betae = -1.0
        elif self.mode == "fb":
            heighte, xcene, ycene, fwhme, betae = param
            skye = -1.0
        elif self.mode == "b":
            heighte, xcene, ycene, betae = param
            skye = -1.0
            fwhme = -1.0
        elif self.mode == "f":
            heighte, xcene, ycene, fwhme = param
            skye = -1.0
            betae = -1.0
        elif self.mode == "":
            heighte, xcene, ycene = param
            skye = -1.0
            fwhme = -1.0
            betae = -1.0

        return (skye, heighte, xcene, ycene, fwhme, betae)

    def model(self, param):
        """
        Returns 2D array with model given a parameter vector.

        Argument::

            param : 1D array
                parameter vector, with values that depend upon the mode,
                but could include some or all of (sky, height, xcen, ycen,
                fwhm, beta) where 'sky' is the background per pixel;
                'height' is the central height of the Moffat function;
                'xcen' and 'ycen' are the ordinates of its centre in
                unbinned CCD pixels with (1,1) at the left corner of the
                physical imaging area; 'fwhm' is the FWHM in unbinned
                pixels; 'beta' is the Moffat exponent.
        """
        sky, height, xcen, ycen, fwhm, beta = self.get_par(param)
        return moffat(
            self.x,
            self.y,
            sky,
            height,
            xcen,
            ycen,
            fwhm,
            beta,
            self.xbin,
            self.ybin,
            self.ndiv,
        )

    def dmodel(self, param):
        """
        Returns list of 2D arrays of the partial derivatives of
        the model with respect to the variable parameters.

        See the model method for a description of the argument 'param'.
        """
        sky, height, xcen, ycen, fwhm, beta = self.get_par(param)
        return dmoffat(
            self.x,
            self.y,
            sky,
            height,
            xcen,
            ycen,
            fwhm,
            beta,
            self.xbin,
            self.ybin,
            self.ndiv,
            self.comp_fwhm,
            self.comp_beta,
        )

    def fun(self, param):
        """
        Returns 1D array of normalised residuals.
        See the model method for a description of the argument 'param'.

        Used by scipy.optimize.least_squares.
        """
        sky, height, xcen, ycen, fwhm, beta = self.get_par(param)
        return _fitting_cpp.moffat_resid(
            self.x,
            self.y,
            self.data,
            self.sigma,
            self.ok_indices,
            sky,
            height,
            xcen,
            ycen,
            fwhm,
            beta,
            self.xbin,
            self.ybin,
            self.ndiv,
        )

    def jac(self, param):
        """
        Returns list of 1D arrays of the partial derivatives of
        the normalised residuals with respect to the variable
        parameters.

        Used by scipy.optimize.least_squares.
        """
        sky, height, xcen, ycen, fwhm, beta = self.get_par(param)
        return _fitting_cpp.dmoffat_jac(
            self.x,
            self.y,
            self.sigma,
            self.ok_indices,
            sky,
            height,
            xcen,
            ycen,
            fwhm,
            beta,
            self.xbin,
            self.ybin,
            self.ndiv,
            self.comp_fwhm,
            self.comp_beta,
            self.inds,
        )


##########################################
#
# 2D Gaussian + constant section
#
##########################################


def fitGaussian(
    wind,
    sigma,
    sky,
    height,
    xcen,
    ycen,
    fwhm,
    fwhm_min,
    fwhm_fix,
    thresh,
    ndiv,
    max_nfev=None,
    ls_tol=1e-8,
):
    """Fits the profile of one target in an Window with a 2D symmetric Gaussian
    profile "c + h*exp(-alpha*r**2)" where r is the distance from the centre
    of the aperture. The constant alpha is fixed by the FWHM. The function
    returns the fitted parameters, covariances and a few extras; see below.
    The FWHM can be constrained to lie above a lower limit which can be useful
    when data are heavily binned. If when fwhm_fix == False, the first fit
    with a free FWHM fails, the routine will try again with the fwhm held
    fixed at its input value `fwhm`.

    Arguments::

        wind : Window
            the Window with the data to be fitted. Ideally should contain only
            one target, so chopping down to a small region around the target
            of interest is usually a good idea.

        sigma : np.array
            array of uncertainties matching wind. Modified on exit. Rejected
            points multiplied by -1

        sky : float
            initial value of the (assumed constant) sky background (counts per
            pixel)

        height : float
            initial peak height of profile (counts)

        xcen : float
            initial X value at centre of profile (unbinned absolute
            coordinates)

        ycen : float
            initial Y value at centre of profile (unbinned absolute
            coordinates)

        fwhm : float
            initial FWHM (unbinned pixels).

        fwhm_min : float
            minimum value to allow FWHM to go to. Useful for heavily binned
            data especially where all signal might be in a single pixel to
            prevent going to silly values. Routine first fits with a free
            FWHM. If it goes below this value it tries again, setting to this
            value. (unbinned pixels)

        fwhm_fix : bool
            fix the FWHM at the value 'fwhm' during fits. Should be a bit
            faster and more robust.

        read : float / array
            readout noise, from which weights are generated. If an
            array it must match the dimensions of the Window. (RMS counts)

        gain : float / array
            gain, from which weights are generated. If an array it
            must match the dimensions of the Window (e- per count)

        thresh : float
            threshold in terms of RMS for rejection. The RMS is obtained from
            read and gain but scaled by the sqrt(chi**2/d.o.f). Typical value
            = 4

        ndiv : int
            Parameter controlling treatment of sub-pixellation. If ndiv > 0,
            every pixel will be sub-divided first into unbinned pixels, and
            then each unbinned pixels will be split into a square array of
            ndiv by ndiv points. The profile will be evaluated and averaged
            over each of these points. Thus if the pixels in `wind` are binned
            xbin by ybin, there will be xbin*ybin*ndiv**2 evaluations per
            pixel. This is to cope with the case where the seeing is becoming
            small compared to the pixels, but obviously will slow things. To
            simply evaluate the profile once at the centre of each pixel in
            `wind`, set ndiv = 0.

        max_nfev : int or None
            maximum number of function evaluations during fits.
            Passed directly to scipy.optimize.least_squares.

        ls_tol : float or None
            tolerance for least squares termination.
            Used to set ftol, xtol and gtol in scipy.optimize.least_squares.


    Returns:: tuple of tuples

        (pars, sigs, extras) where::

           pars : tuple
                (sky, height, xcen, yce, fwhm). Fitted parameters.
                `fwhm` == `fwhm_min` if fwhm after first fit is < `fwhm_min`,
                or == initial fwhm if `fwhm_fix` == True.

           sigs : tuple
                (skye, heighte, xcene, ycene, fwhme). Standard errors on
                the fit parameters. If `fwhm` defaults to `fwhm_min` or
                `fwhm_fix` == True, then `fwhme` will come back as -1.

           extras : tuple
                (fit, x, y, chisq, nok, nrej, npar, nfev) where: `fit`
                is an :class:`Window` containing the best fit; `x` and
                `y` are the x and y positions of all pixels (2D numpy
                arrays); `chisq` is the raw chi**2; `nok` is the
                number of points fitted; `nrej` is the number
                rejected; `npar` is the number of parameters fitted (3
                to 5), `nfev` is the number of functions evaluations.

    Raises a HipercamError least_squares fails.

    """

    if fwhm < fwhm_min:
        raise HipercamError("fwhm out of range")

    # construct function object for gaussian fit. First the mode.
    mode = "" if sky is None else "s"
    mode = mode if fwhm_fix else mode + "f"
    gfit = Gfit(wind, sigma, ndiv, mode, fwhm)

    mode_switch = False

    first_fit = True
    nfev = 0
    while True:
        # retrieve current fit mode
        mode = gfit.mode

        # Rejection loop. There is a break statement at the end of the
        # loop if no pixels have been rejected.

        # set parameters
        param = gfit.set_par(sky, height, xcen, ycen, fwhm)

        # carry out fit
        res = least_squares(
            gfit.fun,
            param,
            jac=gfit.jac,
            method="lm",
            max_nfev=max_nfev,
            ftol=ls_tol,
            xtol=ls_tol,
            gtol=ls_tol,
        )
        if not res.success:
            raise HipercamError(res.message)
        nfev += res.nfev

        # get Jacobian
        try:
            # try / except for singularity
            covar = np.linalg.inv(res.jac.T @ res.jac)
        except (np.linalg.LinAlgError, ValueError) as err:
            raise HipercamError(err)

        param = res.x
        skyf, heightf, xf, yf, fwhmf = gfit.get_par(param)
        fwhmf = abs(fwhmf)

        if mode.find("f") > -1 and fwhmf < fwhm_min:
            # switch to fixed fwhm fit
            gfit.set_mode(mode.replace("f", ""), fwhm_min)

        else:
            # no mode switch, compute fit
            fit = Window(wind, gfit.model(param))

            covs = np.diag(covar)
            if (covs < 0).any():
                raise HipercamError("Negative covariance in fitGaussian")

            # compute chi**2 and number of OK points
            ok = gfit.mask & (sigma > 0)
            resid = (wind.data - fit.data) / sigma
            chisq = (resid[ok] ** 2).sum()
            nok1 = len(resid[ok])
            sfac = np.sqrt(chisq / nok1)

            # reject any above the defined threshold
            if first_fit:
                # first fit carried out with higher threshold for safety
                sigma[ok & (np.abs(resid) > 2 * sfac * thresh)] *= -1
            else:
                sigma[ok & (np.abs(resid) > sfac * thresh)] *= -1

            # check whether any have been rejected
            ok = gfit.mask & (sigma > 0)
            nok = len(sigma[ok])

            if nok == nok1:
                # no more pixels have been rejected.  calculate how
                # many have been, re-scale the uncertainties to
                # reflect the actual chi**2
                nrej = len(sigma[gfit.mask]) - nok
                skyfe, heightfe, xfe, yfe, fwhmfe = gfit.get_epar(sfac * np.sqrt(covs))
                if not first_fit:
                    # always carry out at least 1
                    break
            first_fit = False

    # Make sure all regions masked off have sigma < 0
    sigma[~gfit.mask] = -np.abs(sigma[~gfit.mask])

    # OK we are done.
    extras = (fit, gfit.x, gfit.y, chisq, nok, nrej, len(param), nfev)

    if sky is None:
        return (
            (0.0, heightf, xf, yf, fwhmf),
            (-1.0, heightfe, xfe, yfe, fwhmfe),
            extras,
        )
    else:
        return (
            (skyf, heightf, xf, yf, fwhmf),
            (skyfe, heightfe, xfe, yfe, fwhmfe),
            extras,
        )


def gaussian(x, y, sky, height, xcen, ycen, fwhm, xbin, ybin, ndiv):
    """Returns a numpy array corresponding to the ordinate grids in xy set to a
    symmetric 2D Gaussian plus a constant. The profile is essentially defined
    by sky + height*exp(-alpha*r**2) where r is the distance from the centre
    and alpha is set to give the desired FWHM, but account is taken of the
    finite size of the pixels by summing over multiple points in each one.

    Arguments::

      x  : numpy array
         the X ordinates over which you want to compute the
         profile. They should be measured in term of unbinned pixels.

      y  : numpy array
         the Y ordinates over which you want to compute the
         profile. They should be measured in term of unbinned pixels.
         Must have the same shape as `x`.

      sky : float
         sky background

      height : float
         height of central peak

      xcen : float
         X-ordinate of centre

      ycen : float
         Y-ordinate of centre

      fwhm : float
         FWHM of the profile (unbinned pixels)

      xbin : int
         X-size of pixels in terms of unbinned pixels, i.e. the binning factor in X

      ybin : int
         Y-size of pixels in terms of unbinned pixels, i.e. the binning factor in Y

      ndiv : int
         Parameter controlling treatment of sub-pixellation. If > 0, every
         pixel will be sub-divided first into unbinned pixels, and then each
         unbinned pixels will be split into a square array of ndiv by ndiv
         points. The profile will be evaluated and averaged over each of these
         points. Thus if the pixels are binned xbin by ybin, there will be
         xbin*ybin*ndiv**2 evaluations per pixel. This is to cope with the
         case where the seeing is becoming small compared to the pixels, but
         obviously will slow things. To simply evaluate the profile once at
         the centre of each pixel, set ndiv = 0.

    Returns:: a numpy array with the same shape as `x` and `y`, containing the
    Gaussian profile plus constant evaluated at each coordinate pair.

    """
    return _fitting_cpp.gaussian(x, y, sky, height, xcen, ycen, fwhm, xbin, ybin, ndiv)


def dgaussian(x, y, sky, height, xcen, ycen, fwhm, xbin, ybin, ndiv, comp_dfwhm):
    """Returns a list of four or five numpy arrays corresponding to the ordinate
    grids in xy set to the partial derivatives of a symmetric 2D Gaussian plus
    a constant. Defined by sky + height*exp(-alpha*r**2) where r is the
    distance from the centre and alpha is set to give the desired FWHM.  The
    partial derivatives are in the order of the parameters.

    Arguments::

      x  : numpy array
         the X ordinates over which you want to compute the
         profile. They should be measured in term of unbinned pixels.

      y  : numpy array
         the Y ordinates over which you want to compute the
         profile. They should be measured in term of unbinned pixels.
         Must have the same shape as `x`.

      sky : float
         sky background

      height : float
         height of central peak

      xcen : float
         X-ordinate of centre

      ycen : float
         Y-ordinate of centre

      fwhm : float
         FWHM of the profile

      xbin : int
         X-size of pixels in terms of unbinned pixels, i.e. the binning factor in X

      ybin : int
         Y-size of pixels in terms of unbinned pixels, i.e. the binning factor in Y

      ndiv : int
         Parameter controlling treatment of sub-pixellation. If > 0, every
         pixel will be sub-divided first into unbinned pixels, and then each
         unbinned pixels will be split into a square array of ndiv by ndiv
         points. The profile will be evaluated and averaged over each of these
         points. Thus if the pixels are binned xbin by ybin, there will be
         xbin*ybin*ndiv**2 evaluations per pixel. This is to cope with the
         case where the seeing is becoming small compared to the pixels, but
         obviously will slow things. To simply evaluate the profile once at
         the centre of each pixel, set ndiv = 0.

    comp_dfwhm : bool
         compute derivative wrt FWHM (or not). If False, derivative with respect
         to FWHM will not be computed

    Returns:: a list of five numpy arrays with the same shape as `x` and `y`,
    containing the partial derivatives of a symmetric 2D Gaussian plus constant.
    They come in the same order as they appear in the function call.

    """
    return _fitting_cpp.dgaussian(
        x, y, sky, height, xcen, ycen, fwhm, xbin, ybin, ndiv, comp_dfwhm
    )


class Gfit:
    """Object providing 'fun' and 'jac' methods for least_squares for
    Gaussian models. Four operating modes each of which allows the
    following to be free [else not]. Sky assumed = 0 when not free.

       mode == 'sf' : sky, FWHM
       mode == 's' : sky
       mode == 'f' : FWHM
       mode == '' : None of the above.

    It is up to the user to set the value of fwhm appropriate to the
    mode. A method 'set_mode' provides some basic checks.

    """

    def __init__(self, wind, sigma, ndiv, mode, fwhm=None):
        """
        Arguments::

          wind  : Window
             the Window containing data to fit

          sigma : np.array
             array of uncertainties matching wind

          ndiv : int
             pixel sub-division factor. See comments in fitMoffat

          mode : str
             see comments about operating mode in class description

          fwhm : float
             FWHM in unbinned pixels

        """
        x = wind.x(np.arange(wind.nx))
        y = wind.y(np.arange(wind.ny))
        self.x, self.y = np.meshgrid(x, y)
        self.data = wind.data
        self.xbin = wind.xbin
        self.ybin = wind.ybin
        self.ndiv = ndiv
        self.sigma = sigma
        self.mask = _mask(wind, self.x, self.y)
        self.ok = self.mask & (self.sigma > 0)
        self.ok_indices = np.flatnonzero(self.ok.ravel()).astype(np.int64)
        self.set_mode(mode, fwhm)

    def set_mode(self, mode, fwhm):
        """Set the operation mode with some light checks"""
        if mode not in ("sf", "s", "f", ""):
            raise HipercamError("invalid mode = {}".format(mode))
        self.mode = mode

        self.fwhm = fwhm
        self.comp_fwhm = mode.find("f") > -1
        if fwhm is None and not self.comp_fwhm:
            raise HipercamError("invalid mode / fwhm combination")

        # Precompute derivative indices (moved out of jac() for performance)
        if mode == "sf":
            self.inds = (0, 1, 2, 3, 4)
        elif mode == "s":
            self.inds = (0, 1, 2, 3)
        elif mode == "f":
            self.inds = (1, 2, 3, 4)
        elif mode == "":
            self.inds = (1, 2, 3)

    def get_par(self, param):
        """Gets parameters (sky, height, xcen, ycen, fwhm) according to
        current least_squares parameter vector, accounting for the
        operating mode. All five are returned in each case, even when this
        is meaningless.

        """
        if self.mode == "sf":
            sky, height, xcen, ycen, fwhm = param
        elif self.mode == "s":
            sky, height, xcen, ycen = param
            fwhm = self.fwhm
        elif self.mode == "f":
            height, xcen, ycen, fwhm = param
            sky = 0.0
        elif self.mode == "":
            height, xcen, ycen = param
            sky = 0.0
            fwhm = self.fwhm
        else:
            raise HipercamError("invalid mode")

        return (sky, height, xcen, ycen, fwhm)

    def set_par(self, sky, height, xcen, ycen, fwhm):
        """Sets parameters (sky, height, xcen, ycen, fwhm) into correct
        vector for least_squares according to the operating mode. The
        vector is returned. e.g. if self.mode == "s", then (sky, height, xcen, ycen)
        will be returned.
        """
        if self.mode == "sf":
            return (sky, height, xcen, ycen, fwhm)
        elif self.mode == "s":
            return (sky, height, xcen, ycen)
        elif self.mode == "f":
            return (height, xcen, ycen, fwhm)
        elif self.mode == "":
            return (height, xcen, ycen)
        else:
            raise HipercamError("invalid mode")

    def get_epar(self, param):
        """Gets parameter errors (skye, heighte, xcene, ycene, fwhme)
        passed a vector of errors, accounting for the operating
        mode. All five are returned in each case, with fixed ones set =
        -1.
        """
        if self.mode == "sf":
            skye, heighte, xcene, ycene, fwhme = param
        elif self.mode == "s":
            skye, heighte, xcene, ycene = param
            fwhme = -1.0
        elif self.mode == "f":
            heighte, xcene, ycene, fwhme = param
            skye = -1.0
        elif self.mode == "":
            heighte, xcene, ycene = param
            skye = -1.0
            fwhme = -1.0
        else:
            raise HipercamError("invalid mode")

        return (skye, heighte, xcene, ycene, fwhme)

    def model(self, param):
        """
        Returns 2D array with model given a parameter vector.

        Argument::

            param : 1D array
                parameter vector, with values that depend upon the mode,
                but could include some or all of (sky, height, xcen, ycen,
                fwhm) where 'sky' is the background per pixel;
                'height' is the central height of the gaussian function;
                'xcen' and 'ycen' are the ordinates of its centre in
                unbinned CCD pixels with (1,1) at the left corner of the
                physical imaging area; 'fwhm' is the FWHM in unbinned
                pixels.
        """
        sky, height, xcen, ycen, fwhm = self.get_par(param)
        return gaussian(
            self.x,
            self.y,
            sky,
            height,
            xcen,
            ycen,
            fwhm,
            self.xbin,
            self.ybin,
            self.ndiv,
        )

    def dmodel(self, param):
        """
        Returns list of 2D arrays of the partial derivatives of
        the model with respect to the variable parameters.

        See the model method for a description of the argument 'param'.
        """
        sky, height, xcen, ycen, fwhm = self.get_par(param)
        return dgaussian(
            self.x,
            self.y,
            sky,
            height,
            xcen,
            ycen,
            fwhm,
            self.xbin,
            self.ybin,
            self.ndiv,
            self.comp_fwhm,
        )

    def fun(self, param):
        """
        Returns 1D array of normalised residuals.
        See the model method for a description of the argument 'param'.

        Used by scipy.optimize.least_squares.
        """
        sky, height, xcen, ycen, fwhm = self.get_par(param)
        return _fitting_cpp.gaussian_resid(
            self.x,
            self.y,
            self.data,
            self.sigma,
            self.ok_indices,
            sky,
            height,
            xcen,
            ycen,
            fwhm,
            self.xbin,
            self.ybin,
            self.ndiv,
        )

    def jac(self, param):
        """
        Returns list of 1D arrays of the partial derivatives of
        the normalised residuals with respect to the variable
        parameters.

        Used by scipy.optimize.least_squares.
        """
        sky, height, xcen, ycen, fwhm = self.get_par(param)
        return _fitting_cpp.dgaussian_jac(
            self.x,
            self.y,
            self.sigma,
            self.ok_indices,
            sky,
            height,
            xcen,
            ycen,
            fwhm,
            self.xbin,
            self.ybin,
            self.ndiv,
            self.comp_fwhm,
            self.inds,
        )


#: minimum number of pixels for measuring the readout noise near the sky
#: level (see Pfit.fit)
NSKY = 20


class Pfit:
    """A target for profile fits, tracked from frame to frame (as in rtplot):
    its CCD and window, its current position, FWHM and Moffat beta, and the
    centre of the box searched for it (moved to the fitted position with
    :meth:`update_sbox`). :meth:`fit` locates and fits the target in a CCD.

    ntarg is a number to label the target with (rtplot numbers its targets
    1, 2, ...)."""

    def __init__(self, cnam, wnam, x, y, shbox, fwhm, beta, ntarg=0):
        """
        x,y used as initial target position and initial centre of search box
        """
        self.cnam = cnam
        self.wnam = wnam
        self.shbox = shbox
        self.x_cbox = self.x = x
        self.y_cbox = self.y = y
        self.fwhm = fwhm
        self.beta = beta
        self.ntarg = ntarg
        # number of pixels rejected by the last successful fit
        self.nrej = 0

    def region(self):
        """
        Returns current search region
        """
        return (
            self.x_cbox - self.shbox,
            self.x_cbox + self.shbox,
            self.y_cbox - self.shbox,
            self.y_cbox + self.shbox,
        )

    def plot(self, ax, animated=False):
        """Plots the Pfit on matplotlib axes 'ax' as its search box, a circle
        of radius FWHM and a dot for the target. Returns the three artists,
        (dot, circle, box), which can be animated if they are to be updated.
        """
        from matplotlib.patches import Circle

        xlo, xhi, ylo, yhi = self.region()

        (sbox,) = ax.plot(
            [xlo, xhi, xhi, xlo, xlo],
            [ylo, ylo, yhi, yhi, ylo],
            color="b",
            animated=animated,
        )
        circ = Circle(
            (self.x, self.y), self.fwhm, fill=False, color="g", animated=animated
        )
        ax.add_patch(circ)
        (dot,) = ax.plot(self.x, self.y, ".g", animated=animated)
        return (dot, circ, sbox)

    def fit(self, ccd, method, smooth, fhbox, hmin, fwhm_min, read, gain, thresh):
        """Carries out a fit when passed a CCD. If successful,
        x, y, fwhm and beta will be altered but the centre
        of the search region will be unchanged.

        Returns (results, message) where results = (fradii, fdata, fok, vmin,
        vmax, r, f) if successful, None if not: the radii, data values
        and OK flags of the pixels fitted (1D arrays), a plot range, and the
        fitted profile f(r). "message" is a string summarising the result.

        If read < 0, the readout noise is estimated from the residuals of a
        first fit, and a second fit made.
        """

        if read < 0:
            # Set a fairly high readout noise to start with in this case
            # to equalise weights a bit as we are going to cycle it with a
            # second fit
            read1 = 40.0
        else:
            read1 = read

        try:
            # extract search box data from the CCD.
            xlo, xhi, ylo, yhi = self.region()
            swind = ccd[self.wnam].window(xlo, xhi, ylo, yhi)

            # carry out initial search
            x, y, peak = swind.search(smooth, self.x, self.y, hmin, False)

            # now for a more refined fit. First extract region centred
            # on new position
            fwind = ccd[self.wnam].window(x - fhbox, x + fhbox, y - fhbox, y + fhbox)

            # crude estimate of sky background
            sky = np.percentile(fwind.data, 50)

            # uncertainties
            sigma = np.sqrt(read1**2 + np.maximum(0, fwind.data) / gain)

            # refine the Aperture position by fitting the profile
            (
                (sky, height, x, y, fwhm, beta),
                epars,
                (wfit, X, Y, chisq, nok, nrej, npar, nfev, message),
            ) = combFit(
                fwind,
                sigma,
                method,
                sky,
                peak - sky,
                x,
                y,
                self.fwhm,
                fwhm_min,
                False,
                self.beta,
                20.0,
                False,
                thresh,
            )

            if read < 0:
                # Estimate the read noise post fit and have another go ...
                sfac = np.sqrt(chisq / nok)
                diff = fwind.data - wfit.data
                good = (sigma > 0) & (np.abs(diff / sigma) < 4 * sfac)
                read2 = np.std(diff[good])

                # measure the noise where the star contributes little: where
                # the model is within read2 of the sky or, for bright stars
                # whose wings fill the fit region, in its faintest quarter
                excess = wfit.data - sky
                ok = good & (excess < read2)
                if len(excess[ok]) < NSKY and len(excess[good]) >= NSKY:
                    ok = good & (excess <= np.percentile(excess[good], 25))

                if len(sigma[ok]) > 5:
                    # variance of the residuals (so that the slope of any
                    # wings does not count as noise), less that expected
                    # from photon noise in the model
                    height2 = excess.max()
                    var = np.var(diff[ok])
                    level = np.mean(wfit.data[ok])
                    pvar = max(0.0, level) / gain
                    if var < pvar:
                        # variance less than expected: attribute this to an
                        # offset in the data level (e.g. no bias subtracted)
                        corr = level - gain * var
                        fwind -= corr
                        extra = (
                            f", set read = 0 and applied bias correction of {corr:.1f}."
                        )
                        sky -= corr
                        read2 = 0
                    else:
                        # compute read noise to give correct variance in sky
                        read2 = np.sqrt(var - pvar)
                        extra = f", read = {read2:.2f}"

                    # uncertainties
                    sigma = np.sqrt(read2**2 + np.maximum(0, fwind.data) / gain)

                    # refine the Aperture position by fitting the profile
                    (
                        (sky, height, x, y, fwhm, beta),
                        epars,
                        (wfit, X, Y, chisq, nok, nrej, npar, nfev, message),
                    ) = combFit(
                        fwind,
                        sigma,
                        method,
                        sky,
                        height2,
                        x,
                        y,
                        fwhm,
                        fwhm_min,
                        False,
                        beta,
                        20.0,
                        False,
                        thresh,
                    )
                    message += extra
                else:
                    message += f', failed to measure "read"; used value = {read1}'

            if peak > hmin and ccd[self.wnam].distance(x, y) > 1:
                self.nrej = nrej
                # update some initial parameters for next time
                if method == "g":
                    self.x, self.y, self.fwhm = x, y, fwhm
                elif method == "m":
                    self.x, self.y, self.fwhm, self.beta = x, y, fwhm, beta

                # values vs radial distance, plot range
                ok = sigma > 0
                R = np.sqrt((X - x) ** 2 + (Y - y) ** 2)
                vmin = min(sky, sky + height, fwind.min())
                vmax = max(sky, sky + height, fwind.max())
                extent = vmax - vmin
                vmin -= 0.05 * extent
                vmax += 0.05 * extent

                # line fit
                r = np.linspace(0, R.max(), 400)
                if method == "g":
                    alpha = 4 * np.log(2.0) / fwhm**2
                    f = sky + height * np.exp(-alpha * r**2)
                elif method == "m":
                    alpha = 4 * (2 ** (1 / beta) - 1) / fwhm**2
                    f = sky + height / (1 + alpha * r**2) ** beta

                # save the radii, data, flags, plot range, fit x & y
                results = (R.ravel(), fwind.data.ravel(), ok.ravel(), vmin, vmax, r, f)

            else:
                results = None
                message += "\n*** below detection threshold. Parameters unchanged."

        except HipercamError as err:
            results = None
            message = f"fit failed: {err}"

        return (results, message)

    def update_sbox(self):
        """Moves centre of box to match target position"""
        self.x_cbox = self.x
        self.y_cbox = self.y
