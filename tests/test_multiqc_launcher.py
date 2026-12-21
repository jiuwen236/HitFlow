"""MultiQC process isolation, without a scheduler or MultiQC installation."""
import sys
import unittest
from types import SimpleNamespace
from unittest.mock import Mock, mock_open, patch

from scripts.snakemake import multiqc_launcher as launcher


class MultiQCLauncherTests(unittest.TestCase):
    def test_container_args_preserve_binds_and_existing_pid_flags(self):
        args = "--cleanenv -B '/path with spaces:/data'"
        self.assertEqual(launcher.pid_args(args), args + " --pid")
        self.assertEqual(launcher.pid_args(None), "--pid")
        for flag in ("--pid", "-p"):
            self.assertEqual(launcher.pid_args(flag + " " + args), flag + " " + args)
        with self.assertRaisesRegex(ValueError, "--no-pid"):
            launcher.pid_args("--no-pid")

    def test_conda_checks_only_its_own_process(self):
        plot = SimpleNamespace(is_running_under_rosetta=Mock(side_effect=AssertionError))
        cli = Mock(side_effect=lambda: plot.is_running_under_rosetta())
        modules = {
            "multiqc.__main__": SimpleNamespace(run_multiqc=cli),
            "multiqc.plots": SimpleNamespace(plot=plot),
        }
        with patch.dict(sys.modules, modules), patch.object(sys, "platform", "linux"), \
                patch("os.readlink", return_value="/usr/bin/python") as exe, \
                patch("builtins.open", mock_open(read_data="00-ff r-xp /usr/bin/python")) as maps, \
                patch("subprocess.check_output", side_effect=AssertionError):
            self.assertFalse(launcher.main())
            cli.assert_called_once_with()
            exe.assert_called_once_with("/proc/self/exe")
            self.assertEqual(maps.call_args.args[0], "/proc/self/maps")

    def test_rosetta_runtime_remains_detectable(self):
        with patch("os.readlink", return_value="/usr/bin/python"), \
                patch("builtins.open", mock_open(read_data="00-ff r-xp /run/rosetta/rosetta")):
            self.assertTrue(launcher.under_rosetta())


if __name__ == "__main__":
    unittest.main()
