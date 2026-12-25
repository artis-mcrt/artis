"""Check that an incomplete set of files cannot replace a combined file."""

import subprocess
import sys
import tempfile
import unittest
from compression import zstd
from pathlib import Path

from scripts.mergeangleres import get_mabins

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


class TestMergeOutput(unittest.TestCase):
    def setUp(self) -> None:
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.model = Path(folder.name)

    def run_script(self, script: str, *args: str, success: bool) -> None:
        result = subprocess.run(
            [sys.executable, SCRIPTS / script, *args], cwd=self.model, capture_output=True, text=True, check=False
        )
        self.assertEqual(result.returncode, 0 if success else 1, result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    def test_rank_assignments(self) -> None:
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
