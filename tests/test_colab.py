"""Exercise the actual generated subprocess boundary used by Colab."""

import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from scripts.build_colab import RUN_COMMAND_CODE


class ColabCommandTests(unittest.TestCase):
    def test_inherited_inline_backend_does_not_reach_plotting_process(self):
        with tempfile.TemporaryDirectory() as folder:
            namespace = {"subprocess": subprocess, "PROJECT": Path(folder)}
            exec(RUN_COMMAND_CODE, namespace)
            output = io.StringIO()
            with patch.dict(os.environ, {"MPLBACKEND": "module://unavailable_inline"}):
                with contextlib.redirect_stdout(output):
                    namespace["run_command"]([
                        sys.executable, "-c",
                        "import matplotlib; print(matplotlib.get_backend()); "
                        "import sys; print('visible stderr', file=sys.stderr)",
                    ])
                self.assertEqual(os.environ["MPLBACKEND"], "module://unavailable_inline")
            self.assertIn("agg", output.getvalue().lower())
            self.assertIn("visible stderr", output.getvalue())

    def test_failure_is_visible_and_stops_execution(self):
        with tempfile.TemporaryDirectory() as folder:
            namespace = {"subprocess": subprocess, "PROJECT": Path(folder)}
            exec(RUN_COMMAND_CODE, namespace)
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                with self.assertRaises(subprocess.CalledProcessError):
                    namespace["run_command"]([
                        sys.executable, "-c", "print('specific error'); raise SystemExit(3)",
                    ])
            self.assertIn("specific error", output.getvalue())


if __name__ == "__main__":
    unittest.main()
