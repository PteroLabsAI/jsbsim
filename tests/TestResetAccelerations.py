# TestResetAccelerations.py
#
# Check that a reset clears the body angular accelerations, so a model that
# feeds them back into its forces does not start the next run with the last
# run's values.
#
# Copyright (c) 2026 Alexander Kalmykov
#
# This program is free software; you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the Free Software
# Foundation; either version 3 of the License, or (at your option) any later
# version.
#
# This program is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
# FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more
# details.
#
# You should have received a copy of the GNU General Public License along with
# this program; if not, see <http://www.gnu.org/licenses/>
#

from JSBSim_utils import JSBSimTestCase, RunTest

DONT_EXECUTE_RUN_IC = 2  # FGFDMExec::DONT_EXECUTE_RUN_IC
ANGULAR = ['accelerations/pdot-rad_sec2', 'accelerations/qdot-rad_sec2',
           'accelerations/rdot-rad_sec2']


class TestResetAccelerations(JSBSimTestCase):
    def test_reset_clears_angular_accelerations(self):
        fdm = self.create_fdm()
        fdm.load_model('c172x')
        fdm.load_ic('reset01', True)
        fdm.run_ic()
        for name in ANGULAR:
            self.assertNotEqual(fdm[name], 0.0, msg=name)

        fdm.reset_to_initial_conditions(DONT_EXECUTE_RUN_IC)
        for name in ANGULAR:
            self.assertEqual(fdm[name], 0.0, msg=name)

    def test_reset_clears_ground_forces(self):
        # On its wheels, the friction holds the aircraft before the reset.
        fdm = self.create_fdm()
        fdm.load_model('c172x')
        fdm.load_ic('reset00', True)
        fdm.run_ic()
        for _ in range(120):
            fdm.run()
        ground = [f'forces/fb{axis}-gear-lbs' for axis in 'xyz']
        self.assertNotEqual(fdm['forces/fbx-gear-lbs'], 0.0)

        fdm.reset_to_initial_conditions(DONT_EXECUTE_RUN_IC)
        for name in ground:
            self.assertEqual(fdm[name], 0.0, msg=name)

    def test_reset_keeps_stall_hysteresis(self):
        fdm = self.create_fdm()
        fdm.load_model('c172p')
        fdm['ic/h-sl-ft'] = 5000.0
        fdm['ic/vc-kts'] = 60.0
        fdm['ic/alpha-deg'] = 25.0  # Above the maximum of <hysteresis_limits>
        fdm.run_ic()
        self.assertEqual(fdm['aero/stall-hyst-norm'], 1.0)

        fdm.reset_to_initial_conditions(0)
        self.assertEqual(fdm['aero/stall-hyst-norm'], 1.0)

    def test_reset_keeps_aero_reference_point_shift(self):
        fdm = self.create_fdm()
        fdm.load_model('Concorde')  # It has an <aero_ref_pt_shift_x>
        fdm['ic/h-sl-ft'] = 30000.0
        fdm['ic/mach'] = 0.9
        fdm['ic/alpha-deg'] = 5.0
        fdm.run_ic()
        moment = fdm['moments/m-aero-lbsft']
        self.assertNotEqual(moment, 0.0)

        fdm.reset_to_initial_conditions(0)
        self.assertAlmostEqual(fdm['moments/m-aero-lbsft']/moment, 1.0)


RunTest(TestResetAccelerations)
