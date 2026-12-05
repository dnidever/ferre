"""Integration tests for radial basis function interpolation (INTER=5).

The nodes are scattered (no shared axis values), as in an irregular synthetic
grid. FERRE output is compared with an independent NumPy implementation of
the same interpolant and, when SciPy is installed, with
scipy.interpolate.RBFInterpolator.
"""

import math
import os
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile
import unittest

try:
    import numpy as np
except ImportError:  # pragma: no cover - the workflow installs NumPy
    np = None
try:
    from scipy.interpolate import RBFInterpolator
except ImportError:
    RBFInterpolator = None

NPIX = 24
LOW = np.array([3400., 0., -1.]) if np is not None else None
HIGH = np.array([4200., 2., .5]) if np is not None else None

KERNELS = {
    "linear": lambda r: -r,
    "thin_plate": lambda r: np.where(r > 0, r**2*np.log(np.where(r > 0, r, 1)), 0.),
    "cubic": lambda r: r**3,
    "quintic": lambda r: -r**5,
    "multiquadric": lambda r: -np.sqrt(1+r**2),
    "inverse_multiquadric": lambda r: 1/np.sqrt(1+r**2),
    "inverse_quadratic": lambda r: 1/(1+r**2),
    "gaussian": lambda r: np.exp(-r**2),
}


def spectrum(point):
    """Smooth, nonlinear model spectrum of (TEFF, LOGG, METALS)."""
    t, g, m = point
    x = (t-3800)/400
    pix = np.arange(NPIX)
    depth = .3*np.exp(m)*(1-.3*x+.2*x**2)*np.exp(-.5*((pix % 8)-3.5-g)**2)
    return 1-depth+.01*np.sin(pix*.5+x)


def monomials(z, degree):
    columns = [np.ones(len(z))] if degree >= 0 else []
    if degree >= 1:
        columns += [z[:, i] for i in range(z.shape[1])]
    if degree >= 2:
        columns += [z[:, i]*z[:, j] for i in range(z.shape[1]) for j in range(i, z.shape[1])]
    return np.array(columns).T.reshape(len(z), len(columns))


def reference(nodes, values, queries, kernel="cubic", degree=1, epsilon=1., smooth=0.,
              scale=(1, 1, 1), neighbors=0):
    """Independent implementation of FERRE's INTER=5 interpolant."""
    low, high = nodes.min(0), nodes.max(0)
    weight = np.asarray(scale, float)*epsilon
    y = (nodes-low)/(high-low)*weight
    x = (np.asarray(queries)-low)/(high-low)*weight
    shift = .5*(y.min(0)+y.max(0))
    width = .5*(y.max(0)-y.min(0))
    phi = KERNELS[kernel]
    out = []
    for point in x:
        index = np.arange(len(y))
        if neighbors:
            index = np.argsort(np.linalg.norm(y-point, axis=1), kind="stable")[:neighbors]
        yy = y[index]
        a = phi(np.linalg.norm(yy[:, None]-yy[None], axis=2))+smooth*np.eye(len(yy))
        p = monomials((yy-shift)/width, degree)
        m = p.shape[1]
        lhs = np.block([[a, p], [p.T, np.zeros((m, m))]])
        rhs = np.vstack([values[index], np.zeros((m, values.shape[1]))])
        coefficients = np.linalg.solve(lhs, rhs)
        basis = np.concatenate([phi(np.linalg.norm(yy-point, axis=1)),
                                monomials(((point-shift)/width)[None], degree)[0]])
        out.append(basis @ coefficients)
    return np.array(out)


@unittest.skipIf(np is None, "NumPy is required for the RBF tests")
class RBFTest(unittest.TestCase):
    def setUp(self):
        self.ferre = os.environ.get("FERRE_TEST_EXECUTABLE") or shutil.which("ferre")
        self.converter = os.environ.get("FERRE_TEST_CONVERTER") or shutil.which("ascii2bin")
        if not self.ferre or not self.converter:
            self.skipTest("Install FERRE or set FERRE_TEST_EXECUTABLE and FERRE_TEST_CONVERTER")
        self.ferre, self.converter = (str(Path(p).resolve()) for p in (self.ferre, self.converter))
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.work = Path(self.temporary.name)
        rng = np.random.default_rng(7)
        # Scattered nodes plus the box corners, so the normalization box is known.
        corners = np.array([[a, b, c] for a in (0, 1) for b in (0, 1) for c in (0, 1)], float)
        unit = np.vstack([corners, rng.random((112, 3))])
        self.nodes = np.round(LOW+unit*(HIGH-LOW), 3)
        self.values = np.array([spectrum(p) for p in self.nodes])
        self.queries = np.array([[3555., .37, -.61], [3810., 1.22, .05], [4105., 1.71, -.22],
                                 [3650., 1.9, -.95]])

    def library(self, values=None, binary=False):
        values = self.values if values is None else values
        header = ("&SYNTH\n ID='rbf-test'\n N_OF_DIM=3\n LABEL(1)='TEFF'\n LABEL(2)='LOGG'\n"
                  f" LABEL(3)='METALS'\n NODEFILE='grid.nodes'\n NPIX={NPIX}\n WAVE=15000 1\n"
                  " LOGW=0\n VACUUM=1\n RESOLUTION=22500\n/\n")
        (self.work / "grid.nodes").write_text("".join(
            " ".join(f"{v:.3f}" for v in row)+"\n" for row in self.nodes))
        if binary:
            (self.work / "grid.hdr").write_text(header)
            flat = values.astype(np.float32).ravel()
            (self.work / "grid.unf").write_bytes(struct.pack(f"={flat.size}f", *flat))
            return self.work / "grid.hdr"
        (self.work / "grid.dat").write_text(header+"".join(
            " ".join(f"{v:.7g}" for v in row)+"\n" for row in values))
        return self.work / "grid.dat"

    def control(self, library, points, extra="", access=0, threads=1, fit=False, inter=5):
        (self.work / "start.ipf").write_text("".join(
            f"s{i:03d} "+" ".join(map(str, row))+"\n" for i, row in enumerate(points)))
        fitting = ""
        if fit:
            fitting = (" INDV=1 2 3\n INIT=0\n ALGOR=1\n STOPCR=1.e-9\n SIMP=1.e-9\n ERRBAR=1\n"
                       " COVPRINT=1\n FFILE='obs.frd'\n ERFILE='obs.err'\n")
        (self.work / "input.nml").write_text(f"""&LISTA
 NDIM=3
 NOV={3 if fit else 0}
 NOBJ={len(points)}
 NTHREADS={threads}
 SYNTHFILE(1)='{library}'
 F_FORMAT={int(library.suffix == ".hdr")}
 F_ACCESS={access}
 INTER={inter}
 PFILE='start.ipf'
 OPFILE='result.opf'
 OFFILE='model.mdl'
{fitting}{extra}/
""")

    def execute(self, succeeds=True):
        result = subprocess.run([self.ferre], cwd=self.work, capture_output=True,
                                text=True, errors="replace", timeout=300)
        log = result.stdout+result.stderr
        if succeeds:
            self.assertTrue(result.returncode == 0 or
                            (result.returncode == 1 and "quit: Run ended" in log), log)
        else:
            self.assertNotIn("quit: Run ended", log)
        return log

    def models(self):
        return np.array([[float(x) for x in row.split()] for row in
                         (self.work / "model.mdl").read_text().splitlines()])

    def check(self, expected, delta=3e-5):
        actual = self.models()
        self.assertEqual(actual.shape, expected.shape)
        np.testing.assert_allclose(actual, expected, atol=delta, rtol=0)

    def test_kernels_match_reference(self):
        path = self.library()
        cases = [("cubic", 1, 1., 0.), ("thin_plate", 1, 1., 0.), ("linear", 0, 1., 0.),
                 ("quintic", 2, 1., 0.), ("multiquadric", 1, 2., 0.),
                 ("inverse_multiquadric", 1, 2., 0.), ("inverse_quadratic", 0, 3., 0.),
                 ("gaussian", -1, 3., 0.), ("cubic", 2, 1., 1e-3)]
        for kernel, degree, epsilon, smooth in cases:
            for threads in (1, 3):
                with self.subTest(kernel=kernel, degree=degree, threads=threads):
                    extra = (f" RBF_KERNEL='{kernel}'\n RBF_DEGREE={degree}\n"
                             f" RBF_EPSILON={epsilon}\n RBF_SMOOTH={smooth}\n")
                    self.control(path, self.queries, extra, threads=threads)
                    log = self.execute()
                    self.assertIn("RBF interpolation: kernel="+kernel, log)
                    expected = reference(self.nodes, self.values, self.queries, kernel,
                                         degree, epsilon, smooth)
                    self.check(expected)

    @unittest.skipIf(RBFInterpolator is None, "SciPy not installed")
    def test_matches_scipy(self):
        path = self.library()
        scale = (1., 2., .5)
        self.control(path, self.queries, " RBF_SCALE=1 2 .5\n RBF_KERNEL='thin_plate'\n")
        self.execute()
        low, high = self.nodes.min(0), self.nodes.max(0)
        y = (self.nodes-low)/(high-low)*scale
        x = (self.queries-low)/(high-low)*scale
        expected = RBFInterpolator(y, self.values, kernel="thin_plate_spline", degree=1)(x)
        self.check(expected)
        self.control(path, self.queries, " RBF_NEIGHBORS=40\n RBF_KERNEL='cubic'\n")
        self.execute()
        y = (self.nodes-low)/(high-low)
        x = (self.queries-low)/(high-low)
        expected = RBFInterpolator(y, self.values, kernel="cubic", neighbors=40)(x)
        self.check(expected)

    def test_scale_and_local_neighbors(self):
        path = self.library()
        self.control(path, self.queries, " RBF_SCALE=1 2 .5\n")
        self.execute()
        self.check(reference(self.nodes, self.values, self.queries, scale=(1, 2, .5)))
        for neighbors in (12, 40):
            for threads in (1, 3):
                with self.subTest(neighbors=neighbors, threads=threads):
                    self.control(path, self.queries, f" RBF_NEIGHBORS={neighbors}\n",
                                 threads=threads)
                    self.execute()
                    self.check(reference(self.nodes, self.values, self.queries,
                                         neighbors=neighbors))

    def test_accuracy_and_exact_nodes(self):
        path = self.library()
        points = np.vstack([self.queries, self.nodes[[3, 20, 77]]])
        self.control(path, points)
        self.execute()
        models = self.models()
        truth = np.array([spectrum(p) for p in points])
        # 120 scattered nodes in 3D reproduce the smooth model to better than 1%.
        self.assertLess(np.abs(models[:4]-truth[:4]).max(), .01)
        np.testing.assert_allclose(models[4:], self.values[[3, 20, 77]], atol=1e-5)

    def test_binary_direct_access_and_conversion(self):
        path = self.library()
        expected = reference(self.nodes, self.values, self.queries)
        subprocess.run([self.converter], input=str(path)+"\n", cwd=self.work,
                       capture_output=True, text=True, errors="replace", timeout=60)
        self.assertTrue((self.work / "grid.unf").exists())
        for access in (0, 1):
            for neighbors in (0, 30):
                with self.subTest(access=access, neighbors=neighbors):
                    self.control(self.work / "grid.hdr", self.queries,
                                 f" RBF_NEIGHBORS={neighbors}\n", access=access)
                    self.execute()
                    if neighbors:
                        self.check(reference(self.nodes, self.values, self.queries,
                                             neighbors=neighbors))
                    else:
                        self.check(expected)

    def test_zero_records_are_excluded(self):
        values = self.values.copy()
        values[[10, 11, 50]] = 0
        path = self.library(values)
        keep = np.setdiff1d(np.arange(len(self.nodes)), [10, 11, 50])
        self.control(path, self.queries)
        log = self.execute()
        self.assertIn(f"nodes={len(keep)}", log)
        # Corner nodes (0-7) are kept, so the normalization box is unchanged.
        self.check(reference(self.nodes[keep], values[keep], self.queries))

    def test_maximum_distance_rejects_holes(self):
        path = self.library()
        far = [3800., 1., -.25]
        unit = (self.nodes-LOW)/(HIGH-LOW)
        nearest = np.linalg.norm(unit-(np.array(far)-LOW)/(HIGH-LOW), axis=1).min()
        self.control(path, [self.queries[0].tolist(), far],
                     f" RBF_MAXDIST={nearest*.5:.6f}\n")
        self.execute()
        models = self.models()
        self.assertTrue(np.all(np.isnan(models[1])))
        self.control(path, [far], f" RBF_MAXDIST={nearest*1.5:.6f}\n")
        self.execute()
        self.assertTrue(np.all(np.isfinite(self.models())))

    def test_fitting_and_covariance(self):
        path = self.library()
        truth = np.array([3735., .83, -.41])
        (self.work / "obs.err").write_text(" ".join([".003"]*NPIX)+"\n")
        for neighbors in (0, 40):
            with self.subTest(neighbors=neighbors):
                flux = reference(self.nodes, self.values, [truth], neighbors=neighbors)[0]
                (self.work / "obs.frd").write_text(" ".join(f"{v:.7g}" for v in flux)+"\n")
                self.control(path, [[3600., .5, -.2]], f" RBF_NEIGHBORS={neighbors}\n", fit=True)
                self.execute()
                result = (self.work / "result.opf").read_text().split()
                fitted = np.array(result[1:4], float)
                self.assertTrue(np.all(np.abs(fitted-truth) < [1., .005, .003]), result)
                self.assertTrue(all(float(x) > 0 for x in result[4:7]), result)

    def test_option_errors(self):
        path = self.library()
        for extra, message in ((" RBF_KERNEL='bogus'\n", "Unknown RBF_KERNEL"),
                               (" RBF_KERNEL='quintic'\n", "RBF_DEGREE must be at least 2"),
                               (" RBF_NEIGHBORS=3\n", "RBF_NEIGHBORS must exceed"),
                               (" RBF_EPSILON=0\n", "RBF_EPSILON must be positive")):
            with self.subTest(extra=extra):
                self.control(path, self.queries[:1], extra)
                self.assertIn(message, self.execute(succeeds=False))

    def test_regular_library_requires_nodefile(self):
        header = ("&SYNTH\n N_OF_DIM=3\n N_P=2 2 2\n LLIMITS=3400 0 -1\n STEPS=800 2 1.5\n"
                  f" NPIX={NPIX}\n WAVE=15000 1\n LOGW=0\n VACUUM=1\n RESOLUTION=22500\n/\n")
        path = self.work / "regular.dat"
        path.write_text(header+"".join(" ".join(["1"]*NPIX)+"\n" for _ in range(8)))
        self.control(path, [[3500, 1, 0]])
        self.assertIn("requires a library with a NODEFILE", self.execute(succeeds=False))


if __name__ == "__main__":
    unittest.main()
