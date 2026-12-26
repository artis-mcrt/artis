"""Test the scripts that combine the output files of the ranks and of the direction bins."""

import subprocess
import sys
import tempfile
import unittest
from compression import zstd
from pathlib import Path

from scripts.mergeangleres import get_mabins

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


class TestMergeOutput(unittest.TestCase):
    """Check that an incomplete set of files cannot replace a combined file."""

    def setUp(self) -> None:
        """Make an empty model folder."""
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.model = Path(folder.name)

    def run_script(self, script: str, *args: str, success: bool) -> None:
        """Run the script in the model folder and check its exit status."""
        result = subprocess.run(
            [sys.executable, SCRIPTS / script, *args], cwd=self.model, capture_output=True, text=True, check=False
        )
        self.assertEqual(result.returncode, 0 if success else 1, result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    def test_rank_assignments(self) -> None:
        """A file of a rank that does not agree with the rank assignments must stop the combination."""
        job = self.model / "job_from_ts0000"
        job.mkdir()
        assignments = self.model / "modelgridrankassignments.out"
        combined = job / "nlte_allranks.out.zst"
        combined.write_bytes(b"previous")
        header = "timestep modelgridindex value\n"
        files = [job / f"nlte_{rank:04d}.out" for rank in range(2)]
        for rank, path in enumerate(files):
            path.write_text(f"{header}0 {rank} 42\n", encoding="utf-8")

        # A short row, an extra rank and a cell that belongs to another rank must all stop removal.
        for table in ["0 0\n", "0 0 1 1\n", "0 0 2 1\n1 2 1 1\n"]:
            with self.subTest(table=table):
                assignments.write_text(table, encoding="utf-8")
                self.run_script("combine_allrank_out_files.py", "--rm", success=False)
                self.assertEqual(combined.read_bytes(), b"previous")
                self.assertTrue(all(path.exists() for path in files))

        assignments.write_text("0 0 1 1\n1 1 1 1\n", encoding="utf-8")
        self.run_script("combine_allrank_out_files.py", "--rm", success=True)
        self.assertEqual(zstd.decompress(combined.read_bytes()).decode(), f"{header}0 0 42\n0 1 42\n")
        self.assertFalse(any(path.exists() for path in files))

    def test_direction_bins(self) -> None:
        """An incomplete or mixed set must keep the previous merged file."""
        self.run_script("mergeangleres.py", success=True)
        combined = self.model / "spec_res.out"
        combined.write_bytes(b"previous")
        (self.model / "spec_res_01.out").write_bytes(b"one")
        self.run_script("mergeangleres.py", success=False)
        self.assertEqual(combined.read_bytes(), b"previous")

        (self.model / "spec_res_00.out.zst").write_bytes(zstd.compress(b"zero"))
        self.run_script("mergeangleres.py", success=False)
        self.assertEqual(combined.read_bytes(), b"previous")

        (self.model / "spec_res_01.out").unlink()
        bins = [f"{index}\n".encode() for index in range(get_mabins())]
        for index, data in enumerate(bins):
            (self.model / f"spec_res_{index:02d}.out.zst").write_bytes(zstd.compress(data))
        self.run_script("mergeangleres.py", success=True)
        self.assertFalse(combined.exists())
        self.assertEqual(zstd.decompress((self.model / "spec_res.out.zst").read_bytes()), b"".join(bins))

    def test_incomplete_set_keeps_other_sets(self) -> None:
        """An incomplete set must not stop the merge of a complete set."""
        resfolder = self.model / "speclc_angle_res"
        resfolder.mkdir()
        bins = [f"{index}\n".encode() for index in range(get_mabins())]
        for index, data in enumerate(bins):
            (resfolder / f"spec_res_{index:02d}.out").write_bytes(data)
        # the script must ignore an old file in the model folder when speclc_angle_res holds the set
        (self.model / "spec_res_00.out").write_bytes(b"old")
        self.run_script("mergeangleres.py", success=True)
        combined = self.model / "spec_res.out"
        self.assertEqual(combined.read_bytes(), b"".join(bins))

        combined.unlink()
        (resfolder / "light_curve_res_00.out").write_bytes(b"one")
        self.run_script("mergeangleres.py", success=False)
        self.assertEqual(combined.read_bytes(), b"".join(bins))
        self.assertFalse((self.model / "light_curve_res.out").exists())

    def test_write_error_keeps_other_sets(self) -> None:
        """An error of the file system in one set must not stop the merge of the other sets."""
        bins = [f"{index}\n".encode() for index in range(get_mabins())]
        for fileprefix in ["light_curve", "spec"]:
            for index, data in enumerate(bins):
                (self.model / f"{fileprefix}_res_{index:02d}.out").write_bytes(data)
        # the script cannot replace a folder with the merged file
        (self.model / "light_curve_res.out").mkdir()
        self.run_script("mergeangleres.py", success=False)
        self.assertEqual((self.model / "spec_res.out").read_bytes(), b"".join(bins))
