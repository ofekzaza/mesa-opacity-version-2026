"""Verify the command-line converter on synthetic MESA-format logs."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import h5py
import numpy as np


class ConversionTest(unittest.TestCase):
    def test_hdf5_profile_and_preserved_text(self):
        script = Path(__file__).with_name("trim_mesa_archive.py")
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            src = root / "runs"
            dst = root / "converted"
            logs = src / "example" / "LOGS"
            logs.mkdir(parents=True)
            history = logs / "history.data"
            history.write_text(
                "1\nversion_number\nr26.4.1\n\n1 2 3\n"
                "model_number star_age center_h1\n"
                "10 100 0.700\n20 200 0.697\n30 300 0.600\n40 400 0.500\n",
                encoding="utf-8",
            )
            for number, h1 in enumerate((0.700, 0.697, 0.600, 0.500), 1):
                (logs / f"profile{number}.data").write_text(
                    "1 2 3 4\nmodel_number star_age center_h1 num_zones\n"
                    f"{number * 10} {number * 100} {h1} 2\n\n"
                    "1 2 3 4\nzone unused logT mass\n"
                    "1 987 5.25 30.0\n2 654 7.125 0.01\n",
                    encoding="utf-8",
                )
            originals = {path.name: path.read_bytes() for path in logs.iterdir()}
            result = subprocess.run(
                [
                    sys.executable, str(script), "--src", str(src), "--dst", str(dst),
                    "--format", "hdf5", "--columns", "zone,mass,logT",
                    "--jobs", "1", "--verify", "1",
                ],
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            output = dst / "example" / "LOGS"
            self.assertEqual((output / "history.data").read_bytes(), originals["history.data"])
            self.assertEqual((output / "profile4.data").read_bytes(), originals["profile4.data"])
            self.assertTrue((output / "profiles.index").is_file())
            self.assertTrue((output.parent / "trim_manifest.json").is_file())
            with h5py.File(output / "profile3.data", "r") as profile:
                self.assertEqual(profile["data_names"][:].tolist(), [b"zone", b"mass", b"logT"])
                self.assertEqual(profile["data_vals"].compression, "gzip")
                np.testing.assert_array_equal(
                    profile["data_vals"][:], [[1, 30.0, 5.25], [2, 0.01, 7.125]]
                )
            self.assertEqual({path.name: path.read_bytes() for path in logs.iterdir()}, originals)


if __name__ == "__main__":
    unittest.main()
