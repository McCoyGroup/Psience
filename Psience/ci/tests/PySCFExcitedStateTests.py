"""Root selection stays within the existing electronic-structure interface."""
import unittest
from unittest import mock
import numpy as np
from Psience.ElectronicStructure import PySCFBackend


class PySCFExcitedStateTests(unittest.TestCase):
    def test_ghost_centers_keep_basis_labels_and_zero_nuclear_numbers(self):
        import inspect
        backend=PySCFBackend(['O','H','H'],level_of_theory='hf',basis_set='sto-3g',ghost_atoms=[1,2])
        fake=mock.Mock();molecule=mock.Mock();fake.Mole.return_value=molecule
        with mock.patch.object(inspect.getmodule(PySCFBackend),'import_or_explain',return_value=fake):
            backend.get_molecule(np.zeros((3,3)))
        self.assertEqual([atom for atom,coords in molecule.atom],['O','ghost-H','ghost-H'])
        np.testing.assert_array_equal(backend.numbers,[8,0,0])
        molecule.build.assert_called_once()
        for indices in [[3],[-1],[.5],[True]]:
            with self.assertRaises(ValueError):PySCFBackend(['H','H'],level_of_theory='hf',basis_set='sto-3g',ghost_atoms=indices)

    def calculator(self, **options):
        backend=PySCFBackend(['H','H'],level_of_theory='hf',basis_set='sto-3g',**options)
        td=mock.Mock()
        td.e_tot=np.array([-1.1,-.8]);td.converged=np.array([True,True])
        td.nuc_grad_method.return_value.kernel.return_value=np.arange(6).reshape(2,3)
        scf=mock.Mock(e_tot=-1.2)
        scf.TDA.return_value=td;scf.TDDFT.return_value=td
        backend.caller=mock.Mock(return_value=scf)
        backend.get_molecule=mock.Mock(return_value=object())
        return backend,scf,td

    def test_ground_state_remains_scalar_and_does_not_run_tda(self):
        backend,scf,td=self.calculator()
        result=backend.run_calculation(np.zeros((2,3)))
        self.assertIs(result,scf);scf.TDA.assert_not_called()
        self.assertEqual(backend.get_energy_from_calc(result),-1.2)

    def test_selected_root_energy_gradient_and_solver_settings(self):
        backend,scf,td=self.calculator(excited_state=2,excited_state_options={'nstates':1,'conv_tol':1.e-8})
        result=backend.run_calculation(np.zeros((2,3)))
        self.assertIs(result,td);td.set.assert_called_once_with(nstates=2,conv_tol=1.e-8)
        self.assertEqual(backend.get_energy_from_calc(result),-.8)
        np.testing.assert_array_equal(backend.get_gradient_from_calc(result),np.arange(6).reshape(2,3))
        td.nuc_grad_method.return_value.kernel.assert_called_once_with(state=2)

    def test_tddft_and_selected_root_convergence(self):
        backend,scf,td=self.calculator(excited_state=1,excited_state_method='tddft')
        backend.run_calculation(np.zeros((2,3)));scf.TDDFT.assert_called_once()
        td.converged=np.array([False,True])
        with self.assertRaises(RuntimeError):backend.run_calculation(np.zeros((2,3)))

    def test_invalid_roots_and_unavailable_analytic_hessian(self):
        for index in [0,-1,True,1.5]:
            with self.assertRaises(ValueError):self.calculator(excited_state=index)
        with self.assertRaises(ValueError):self.calculator(excited_state=1,analytic_hessian=True)


if __name__=='__main__':unittest.main()
