# TestEngineCut.py
#
# Check that propulsion/engine[N]/cut stops one engine and its thruster: its
# thrust, moments and RPM drop to zero and it burns nothing, while the other
# engines keep running, and that a reset clears it.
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

CUT_SECONDS = 0.1  # chosen: a few steps, a stopped engine stays stopped
SPOOL_DOWN_SECONDS = 20.0  # measured: a cut 737 engine's N2 is then near 0, below idle

PROPULSION_TOTALS = ['forces/fbx-prop-lbs', 'forces/fby-prop-lbs',
                     'forces/fbz-prop-lbs', 'moments/l-prop-lbsft',
                     'moments/m-prop-lbsft', 'moments/n-prop-lbsft',
                     'propulsion/angular-momentum-x-slugs_ft2_sec',
                     'propulsion/angular-momentum-y-slugs_ft2_sec',
                     'propulsion/angular-momentum-z-slugs_ft2_sec']

PROPELLANT = ['propulsion/total-fuel-lbs', 'propulsion/total-oxidizer-lbs']

PROPELLER_OUTPUTS = ['thrust-coefficient', 'prop-induced-velocity_fps',
                     'propeller-power-ftlbps', 'propeller-torque-ftlb']

TURBINE_INPUTS = {'fcs/throttle-cmd-norm[0]': 0.5,
                  'fcs/throttle-cmd-norm[1]': 0.5}
AH1S_INPUTS = {'fcs/throttle-cmd-norm[0]': 1.0}


class TestEngineCut(JSBSimTestCase):
    def run_for(self, fdm, inputs, seconds):
        for _ in range(round(seconds / fdm.get_delta_t())):
            # The commands are zeroed by the reset, so they are set at each step.
            for name, value in inputs.items():
                fdm[name] = value
            fdm.run()

    def start_engines(self, fdm, inputs, seconds):
        fdm['propulsion/set-running'] = -1
        self.run_for(fdm, inputs, seconds)
        for n in range(fdm.get_propulsion().get_num_engines()):
            self.assertNotEqual(fdm[f'propulsion/engine[{n}]/thrust-lbs'], 0.0,
                                msg=f'engine {n} does not run')

    def check_stopped(self, fdm, n, zeroed):
        for name in zeroed:
            self.assertEqual(fdm[f'propulsion/engine[{n}]/{name}'], 0.0,
                             msg=f'engine {n}')

    # start_seconds is chosen long enough for every engine to make thrust.
    def check_cut(self, aircraft, ic, inputs, start_seconds, cut, neighbour,
                  zeroed):
        fdm = self.create_fdm()
        fdm.load_model(aircraft)
        fdm.load_ic(ic, True)
        fdm.run_ic()
        num_engines = fdm.get_propulsion().get_num_engines()
        self.start_engines(fdm, inputs, start_seconds)

        fdm[f'propulsion/engine[{cut}]/cut'] = 1
        self.run_for(fdm, inputs, CUT_SECONDS)
        self.check_stopped(fdm, cut, zeroed)
        if neighbour is not None:
            self.assertNotEqual(
                fdm[f'propulsion/engine[{neighbour}]/thrust-lbs'], 0.0)

        # With every engine cut, the totals hold what the cut engines leave in
        # them: nothing, not even the last step's force or moment.
        for n in range(num_engines):
            fdm[f'propulsion/engine[{n}]/cut'] = 1
        propellant = [fdm[name] for name in PROPELLANT]
        self.run_for(fdm, inputs, CUT_SECONDS)
        for n in range(num_engines):
            self.check_stopped(fdm, n, zeroed)
        for name in PROPULSION_TOTALS:
            self.assertEqual(fdm[name], 0.0, msg=name)
        self.assertEqual([fdm[name] for name in PROPELLANT], propellant)
        # Starting the engines spins them up to their steady state, cut ones
        # stay stopped.
        fdm['propulsion/set-running'] = -1
        for n in range(num_engines):
            self.check_stopped(fdm, n, zeroed)
        for name in PROPULSION_TOTALS:
            self.assertEqual(fdm[name], 0.0, msg=name + ' after a start')

        fdm.reset_to_initial_conditions(0)
        for n in range(num_engines):
            self.assertEqual(fdm[f'propulsion/engine[{n}]/cut'], 0.0)
        self.start_engines(fdm, inputs, start_seconds)

    def test_brushless_multirotor(self):
        # The throttle is below the F450 hover throttle: it stays on the ground.
        self.check_cut('F450', 'initGrnd', {'fcs/throttle-cmd-norm': 0.3}, 4.0,
                       0, 1, ['thrust-lbs', 'propeller-rpm', 'power-hp',
                              'current-amperes'] + PROPELLER_OUTPUTS)

    def test_piston(self):
        self.check_cut('c310', 'reset00',
                       {'propulsion/magneto_cmd': 3,
                        'propulsion/starter_cmd': 1,
                        'fcs/mixture-cmd-norm[0]': 1.0,
                        'fcs/mixture-cmd-norm[1]': 1.0,
                        'fcs/throttle-cmd-norm[0]': 1.0,
                        'fcs/throttle-cmd-norm[1]': 1.0}, 5.0,
                       0, 1, ['thrust-lbs', 'propeller-rpm', 'power-hp',
                              'fuel-flow-rate-pps', 'set-running'] +
                       PROPELLER_OUTPUTS)

    def test_turbine(self):
        self.check_cut('737', 'reset00', TURBINE_INPUTS, 1.0, 0, 1,
                       ['thrust-lbs', 'fuel-flow-rate-pps', 'set-running'])

    def test_turbine_flames_out(self):
        # A cut turbine spools down and stops running: clearing the cut does
        # not give its thrust back at once.
        fdm = self.create_fdm()
        fdm.load_model('737')
        fdm.load_ic('reset00', True)
        fdm.run_ic()
        self.start_engines(fdm, TURBINE_INPUTS, 1.0)
        n2 = fdm['propulsion/engine[0]/n2']
        thrust = fdm['propulsion/engine[0]/thrust-lbs']
        fdm['propulsion/engine[0]/cut'] = 1
        self.run_for(fdm, TURBINE_INPUTS, SPOOL_DOWN_SECONDS)
        self.assertLess(fdm['propulsion/engine[0]/n2'], n2)
        # Starting the engines does not spin a cut one back up.
        n2 = fdm['propulsion/engine[0]/n2']
        fdm['propulsion/set-running'] = -1
        self.assertLessEqual(fdm['propulsion/engine[0]/n2'], n2)
        fdm['propulsion/engine[0]/cut'] = 0
        self.run_for(fdm, TURBINE_INPUTS, fdm.get_delta_t())
        self.assertLess(fdm['propulsion/engine[0]/thrust-lbs'], thrust)

    def test_rocket(self):
        self.check_cut('x24b', 'reset00', {'fcs/throttle-cmd-norm': 1.0}, 0.1,
                       0, None, ['thrust-lbs', 'vacuum-thrust_lbs',
                                 'fuel-flow-rate-pps', 'oxi-flow-rate-pps'])

    def test_rotor(self):
        # Electric engine driving the main rotor through a transmission, the
        # tail rotor RPM is slaved to the main rotor: cutting the tail rotor
        # leaves the main rotor running.
        self.check_cut('ah1s', 'reset00', AH1S_INPUTS, 5.0, 1, 0,
                       ['thrust-lbs', 'rotor-rpm', 'engine-rpm'])

    def test_rotor_stopped_in_flight(self):
        # mu = V/(Omega R): a rotor stopped in forward flight has a larger
        # advance ratio than a turning one and no torque, and its wake follows
        # the free stream, past the wing and the tail: the ah1s aero reads all
        # of them.
        fdm = self.create_fdm()
        fdm.load_model('ah1s')
        fdm.load_ic('reset00', True)
        fdm['ic/h-agl-ft'] = 2000.0
        fdm['ic/vc-kts'] = 80.0
        fdm.run_ic()
        self.start_engines(fdm, AH1S_INPUTS, CUT_SECONDS)
        mu = fdm['propulsion/engine[0]/advance-ratio']
        fdm['propulsion/engine[0]/cut'] = 1
        self.run_for(fdm, AH1S_INPUTS, CUT_SECONDS)
        self.assertGreater(fdm['propulsion/engine[0]/advance-ratio'], mu)
        self.assertEqual(fdm['propulsion/engine[0]/torque-lbsft'], 0.0)
        self.assertEqual(fdm['aero/downwash-window-wing'], 0.0)
        self.assertEqual(fdm['aero/downwash-window-ht'], 0.0)

    def test_rotor_restarts_from_rest(self):
        # The transmission holds the rotor's RPM, it stops with the rotor: once
        # the cut is cleared, the rotor does not take back its former RPM.
        fdm = self.create_fdm()
        fdm.load_model('ah1s')
        fdm.load_ic('reset00', True)
        fdm.run_ic()
        self.start_engines(fdm, AH1S_INPUTS, 5.0)
        rpm = fdm['propulsion/engine[0]/rotor-rpm']
        fdm['propulsion/engine[0]/cut'] = 1
        self.run_for(fdm, AH1S_INPUTS, CUT_SECONDS)
        self.assertEqual(fdm['propulsion/engine[0]/rotor-rpm'], 0.0)
        fdm['propulsion/engine[0]/cut'] = 0
        self.run_for(fdm, AH1S_INPUTS, fdm.get_delta_t())
        self.assertGreater(fdm['propulsion/engine[0]/rotor-rpm'], 0.0)
        self.assertLess(fdm['propulsion/engine[0]/rotor-rpm'], rpm)

RunTest(TestEngineCut)
