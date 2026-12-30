"""Run 'python -m unittest discover -s tests' with the v15 requirements.

Check the archived Python calculation without rebuilding or replacing the paper.
The manifest guards against accidental changes to the versioned inputs.
"""

from hashlib import sha256
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


EDITION = Path(__file__).resolve().parents[1] / "v15"
PROGRAMS = ("experiments.py",)
FIGURES = {"front.pdf", "cone.pdf", "heat.pdf"}


class FiveSpheresXV(unittest.TestCase):
    def compare_report(self, expected, actual):
        """Require all rows, labels and counts. Allow rounding only on measured values."""
        reference = expected.splitlines()
        observed = actual.splitlines()
        self.assertEqual(len(observed), len(reference))
        for line, (old, new) in enumerate(zip(reference, observed), 1):
            with self.subTest(line=line):
                if not old.startswith("sign, centre density,"):
                    self.assertEqual(new, old)
                    continue
                # Preserve the sign and label, allowing two units of the last
                # printed decimal in the four integrals and centre values.
                lhs, rhs = old.rsplit(" ", 4), new.rsplit(" ", 4)
                self.assertEqual(len(rhs), 5)
                self.assertEqual(rhs[0], lhs[0])
                for want, got in zip(lhs[1:], rhs[1:]):
                    self.assertTrue(math.isclose(float(got), float(want), rel_tol=0, abs_tol=2e-10),
                                    (want, got))

    def test_reproduce(self):
        manifest = {}
        for line in (EDITION / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
            digest, name = line.split("  ", 1)
            self.assertNotIn(name, manifest)
            manifest[name] = digest
        with TemporaryDirectory() as scratch:
            work = Path(scratch)
            for name in (*PROGRAMS, "checks.txt"):
                data = (EDITION / name).read_bytes()
                self.assertEqual(sha256(data).hexdigest(), manifest[name], name)
                (work / name).write_bytes(data)
            baseline = (work / "checks.txt").read_text(encoding="utf-8")
            # A fresh interpreter keeps assertions on even when the caller runs
            # with -O. Only the copied edition supplies sibling modules.
            env = {key: os.environ[key] for key in ("PATH", "SYSTEMROOT") if key in os.environ}
            env.update(HOME=scratch, MPLCONFIGDIR=scratch, TMPDIR=scratch,
                       OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
            run = subprocess.run(
                [sys.executable, "-E", "-s", "-B", "experiments.py"],
                cwd=work, env=env, capture_output=True, encoding="utf-8", timeout=120,
            )
            self.assertEqual(run.returncode, 0, run.stderr[-2000:])
            self.compare_report(baseline, run.stdout)
            self.assertEqual({p.name for p in work.glob("*.pdf")}, FIGURES)
            for name in FIGURES:
                pdf = (work / name).read_bytes()
                self.assertTrue(pdf.startswith(b"%PDF-") and pdf.rstrip().endswith(b"%%EOF"), name)


if __name__ == "__main__":
    unittest.main()
