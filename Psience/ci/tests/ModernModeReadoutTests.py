"""Modern mode data must work without caller-created legacy wrappers."""
import importlib
import inspect
import unittest
from unittest.mock import patch
import numpy as np

from Psience.Molecools import Molecule, MolecularVibrations


class ModernModeReadoutTests(unittest.TestCase):
    def molecule_and_modes(self):
        mol = Molecule(["O", "H", "H"], [[0., 0., 0.], [1.8, 0., 0.], [-.4, 1.7, 0.]])
        modes = mol.get_normal_modes(potential_derivatives=[np.zeros(9), np.eye(9)],
                                     use_internals=False, project_transrot=True)
        return mol, modes

    def test_legacy_wrapper_is_explicitly_deprecated(self):
        self.assertIn("Psience.Modes.NormalModes", MolecularVibrations.__deprecated__)
        self.assertIn("deprecated", inspect.getdoc(MolecularVibrations).lower())

    def test_modern_modes_assignment_preserves_frequency_readouts(self):
        mol, modes = self.molecule_and_modes()
        mol.normal_modes = modes
        np.testing.assert_allclose(mol.normal_modes.modes.freqs, modes.freqs)
        node = mol.to_readout(include=["normal_modes.frequencies"], strict=True)
        text = node.to_text()
        self.assertIn("frequency", text.lower())
        self.assertNotIn("unavailable", text.lower())

    def test_standalone_modern_mode_animation_needs_no_legacy_data(self):
        mol, modes = self.molecule_and_modes()
        package = inspect.getmodule(mol.get_readout_interface()).__package__
        interface = importlib.import_module(".ModeReadouts", package).NormalModesReadoutInterface
        self.assertIsNone(mol.normal_modes.load())
        with patch.object(MolecularVibrations, "__init__", side_effect=AssertionError("legacy wrapper constructed")):
            node = interface(modes, molecule=mol).to_readout(
                include=["frequencies", "animations"], animations={"which": [0], "steps": 2}, strict=True)
            html = node.to_html()
        self.assertIn("<X3D", html)
        self.assertIn('data-role="playback-position"', html)
        self.assertIsNone(mol.normal_modes.load())


if __name__ == "__main__":
    unittest.main()
