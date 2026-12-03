Radial basis function interpolation (INTER=5)
=============================================

INTER=5 interpolates with radial basis functions (RBF) on a library whose
spectra are described by a NODEFILE coordinate table (see sparse-grids.rst).
The nodes can be scattered anywhere in the parameter box: they do not need to
share axis values, so Sobol or other space-filling designs work directly.
Everything else in FERRE (optimization algorithms, ties, continuum, LSF
convolution, PCA libraries, error estimates, MCMC) works unchanged, because
RBF only replaces the interpolation step.

Model
-----

Node coordinates are normalized to [0,1] on each axis using the box spanned by
the NODEFILE coordinates, which is the same box FERRE uses for its search
parameters. Each normalized axis is then multiplied by RBF_SCALE(i) and by
RBF_EPSILON. For a request x the model is::

    F(x) = sum_j w_j phi(|x - x_j|) + sum_l c_l P_l(x)

where P is a polynomial tail of degree RBF_DEGREE. The weights solve::

    [ A + s I   P ] [w]   [F]
    [   P^T     0 ] [c] = [0],     A_ij = phi(|x_i - x_j|)

with s = RBF_SMOOTH. This is the same interpolant as
scipy.interpolate.RBFInterpolator, and the test suite compares the two.
Every pixel (or PCA coefficient) shares the same node weights, so FERRE solves
one system per request and forms the spectrum as a weighted sum of node
spectra. The linear algebra is done in double precision.

Options
-------

Add these to the LISTA control namelist::

    INTER=5
    RBF_KERNEL='cubic'      ! default
    RBF_DEGREE=1            ! default; -1 (none), 0, 1 or 2
    RBF_EPSILON=1.0         ! default; multiplies the scaled coordinates
    RBF_SMOOTH=0.0          ! default; > 0 gives a smoothing (non-interpolating) fit
    RBF_NEIGHBORS=0         ! default; 0 = global, k > 0 = k nearest nodes
    RBF_SCALE=1 1 1 ...     ! default; relative weight of each normalized axis
    RBF_MAXDIST=0           ! default (off); see below

Kernels (r is the scaled distance):

==========================  ======================  ===============
RBF_KERNEL                  phi(r)                  minimum degree
==========================  ======================  ===============
linear                      -r                      0
thin_plate                  r^2 log r               1
cubic                       r^3                     1
quintic                     -r^5                    2
multiquadric                -sqrt(1+r^2)            0
inverse_multiquadric        1/sqrt(1+r^2)           -1
inverse_quadratic           1/(1+r^2)               -1
gaussian                    exp(-r^2)               -1
==========================  ======================  ===============

The polyharmonic kernels (linear, thin_plate, cubic, quintic) do not depend on
RBF_EPSILON when RBF_SMOOTH=0. For the shape-parameter kernels (multiquadric,
inverse_*, gaussian) RBF_EPSILON sets the width and should be tuned to the
node spacing. Cubic with a linear tail is a good default and was used for the
irregular-grid ASPCAP tests. thin_plate with RBF_DEGREE=2 is a useful
alternative for small grids.

RBF_SCALE sets the relative importance of each axis in the distance. With the
default every axis spans [0,1]. Increase the weight of an axis along which the
spectra change quickly (for example Teff), or reduce it for an axis that only
changes the spectrum weakly.

Global and local modes
----------------------

With RBF_NEIGHBORS=0 the whole (N+m) x (N+m) system is factored once, when the
library or the RBF options change. Each request then costs one O(N^2)
triangular solve and an O(N x NPIX) weighted sum. The factorization needs
8 (N+m)^2 bytes of memory and O(N^3) time: about 1 s for 1500 nodes and
12 s for 4000 nodes on four cores. Libraries stored on disk (F_ACCESS=1) or as
quantized PCA grids are read into memory once in this mode.

With RBF_NEIGHBORS=k a local RBF is fitted to the k nearest nodes for every
request, as in RBFInterpolator(neighbors=k). There is no setup cost and only
k spectra are read for each request, so this mode suits large grids and
direct-access libraries. The model changes discontinuously where the set of
nearest neighbors changes; use enough neighbors (typically 30-100 in a few
dimensions) to keep these jumps small. k must exceed the number of polynomial
terms, and a request whose local system is singular (for example all
neighbors lie in a plane) returns an invalid model.

Coverage and invalid models
---------------------------

Records that are entirely zero (uncompressed libraries) or contain nonfinite
values are dropped from the node set, as in the other sparse modes. RBF
extrapolates smoothly into regions with no nodes, which may not be desired in
an irregular grid with holes. Set RBF_MAXDIST to a positive distance, in the
same scaled normalized units, to reject requests whose nearest node is
farther away; those requests return NaN flux in pure interpolation mode and a
fit penalty during optimization, like a missing corner in the other modes.
A request exactly at a node returns that node's stored spectrum.

Interpolating log flux
----------------------

RBF interpolation of ln F (as in the Python ASPCAP RBF model) is often more
accurate than interpolating the flux. FERRE gives zero weight to observed
values <= 0, so store ln F + c with a constant c that makes every value
positive (for example c = 2), and fit ln(obs) + c with errors err/obs. With
RBF_DEGREE >= 0 the constant is absorbed exactly by the polynomial tail.

Uncertainties
-------------

Covariance derivatives (ERRBAR=1) use a fixed step of 0.001 in normalized
coordinates for INTER=5, rather than a fraction of the local axis spacing,
because scattered nodes can have nearly coincident axis values.

Example
-------

A 6-label library with an irregular node table::

    &SYNTH
      N_OF_DIM=6
      LABEL(1)='C' LABEL(2)='N' LABEL(3)='ALPHA' LABEL(4)='METALS'
      LABEL(5)='LOGG' LABEL(6)='TEFF'
      NODEFILE='hge.nodes'
      NPIX=8575
      ...
    /

and a fit that uses it::

    &LISTA
      NDIM=6
      NOV=6
      INDV=1 2 3 4 5 6
      SYNTHFILE(1)='hge.hdr'
      F_FORMAT=1
      INTER=5
      RBF_KERNEL='cubic'
      RBF_DEGREE=1
      ERRBAR=1
      ...
    /

Testing
-------

``tests/test_rbf.py`` compares all kernels, polynomial degrees, smoothing,
axis scaling and local neighbors against an independent NumPy
implementation (and SciPy's RBFInterpolator when SciPy is installed), checks
exact node reproduction, direct-access and binary storage, exclusion of zero
records, RBF_MAXDIST rejection, fitting with covariance errors in both global
and local modes, and option errors. It needs NumPy.
