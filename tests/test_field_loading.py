"""Read internal temperatures from combined fields and preserved older runs."""

from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "postprocessing"))
from plot_cli import read_field_data, read_internal_temperatures


class FieldLoadingTests(unittest.TestCase):
    def setUp(self):
        self.data = np.array([
            [0, 0, 1e17, 10, 20, 300, 300, 300],
            [0, 1, 0, 0, 0, 0, 0, 0],
        ], dtype=float)
        self.metadata = {
            "rotation": {"degrees_of_freedom": 2},
            "vibration": {"enabled": True},
        }

    def test_combined_field_needs_no_separate_files(self):
        with tempfile.TemporaryDirectory() as directory:
            field = Path(directory) / "DSMC2D_Field.plt"
            data = np.column_stack((self.data, [[250, 280, 200, 1e-21], [0, 0, 0, 0]]))
            np.savetxt(field, data, header="VARIABLES\nZONE", comments="")
            # Obsolete files must not override temperatures in the combined field.
            field.with_name("DSMC2D_Rotation.plt").write_text("obsolete")
            field.with_name("DSMC2D_Vibration.plt").write_text("obsolete")
            loaded = read_field_data(field)
            rotation, vibration = read_internal_temperatures(field, loaded, self.metadata)
            self.assertEqual(rotation[0], 250)
            self.assertEqual(vibration[0], 200)
            self.assertTrue(np.isnan(rotation[1]) and np.isnan(vibration[1]))

    def test_preserved_older_runs_read_separate_fields(self):
        with tempfile.TemporaryDirectory() as directory:
            field = Path(directory) / "DSMC2D_Field.plt"
            for name, temperature in (("Rotation", 250), ("Vibration", 200)):
                data = np.column_stack((self.data[:, :2], [temperature, 0], [0, 0]))
                np.savetxt(field.with_name(f"DSMC2D_{name}.plt"), data,
                           header="VARIABLES\nZONE", comments="")
            rotation, vibration = read_internal_temperatures(field, self.data, self.metadata)
            self.assertEqual(rotation[0], 250)
            self.assertEqual(vibration[0], 200)

    def test_older_run_coordinate_mismatch_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            field = Path(directory) / "DSMC2D_Field.plt"
            data = np.column_stack((self.data[:, :2] + 1, [250, 0], [0, 0]))
            np.savetxt(field.with_name("DSMC2D_Rotation.plt"), data,
                       header="VARIABLES\nZONE", comments="")
            with self.assertRaisesRegex(ValueError, "coordinates"):
                read_internal_temperatures(field, self.data, self.metadata)

    def test_disabled_modes_need_no_separate_files(self):
        field = Path("DSMC2D_Field.plt")
        metadata = {"rotation": {"degrees_of_freedom": 0}, "vibration": {"enabled": False}}
        self.assertEqual(read_internal_temperatures(field, self.data, metadata), (None, None))

    def test_unrecognized_column_count_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            field = Path(directory) / "DSMC2D_Field.plt"
            np.savetxt(field, np.column_stack((self.data, [0, 0])),
                       header="VARIABLES\nZONE", comments="")
            with self.assertRaisesRegex(ValueError, "columns"):
                read_field_data(field)


if __name__ == "__main__":
    unittest.main()
