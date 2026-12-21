# TestPropellerBidirectional.py
#
# Check that a brushless DC motor turns a bidirectional propeller backwards when
# its throttle is negative, as the mirror image of the same throttle forwards,
# and that any other propeller never turns backwards.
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

import math

from JSBSim_utils import JSBSimTestCase, RunTest

PROP = 'propulsion/engine[0]/'
IXX_SLUG_FT2 = 2.5E-5
MAX_VOLTS = 14.8
KV = 1160
COIL_OHM = 0.25
NO_LOAD_AMPS = 0.5
THROTTLE = 0.5
SETTLE_STEPS = 240  # 2 seconds at the default 120 Hz, many motor time constants
RTOL = 1E-9

BRUSHLESS = f'''<brushless_dc_motor>
        <maxvolts>{MAX_VOLTS}</maxvolts>
        <velocityconstant>{KV}</velocityconstant>
        <coilresistance>{COIL_OHM}</coilresistance>
        <noloadcurrent>{NO_LOAD_AMPS}</noloadcurrent>
      </brushless_dc_motor>'''
ELECTRIC = '<electric_engine><power unit="WATTS">100</power></electric_engine>'
BOTH_WAYS = '<bidirectional>1</bidirectional>'

# Odd under a change of the way the propeller turns, and even.
MIRRORED = ('propeller-rpm', 'thrust-lbs', 'propeller-torque-ftlb',
            'current-amperes', 'prop-induced-velocity_fps')
SAME = ('power-hp', 'propeller-power-ftlbps', 'advance-ratio',
        'thrust-coefficient', 'helical-tip-Mach',
        'propeller-in-plane-force-lbs', 'propeller-ground-factor')


class TestPropellerBidirectional(JSBSimTestCase):
    def load(self, extra=BOTH_WAYS, engine=BRUSHLESS, sense=1, hub='2 3 4',
             ixx=IXX_SLUG_FT2):
        x, y, z = hub.split()
        with open('prop.xml', 'w') as f:
            f.write(f'''<?xml version="1.0"?>
<fdm_config name="prop" version="2.0" release="ALPHA">
  <fileheader/>
  <metrics/>
  <mass_balance>
    <ixx unit="SLUG*FT2">1.0</ixx>
    <iyy unit="SLUG*FT2">1.0</iyy>
    <izz unit="SLUG*FT2">1.0</izz>
    <emptywt unit="LBS">10.0</emptywt>
    <location name="CG" unit="IN"><x>0</x><y>0</y><z>0</z></location>
  </mass_balance>
  <propulsion>
    <engine>
      {engine}
      <thruster>
        <propeller version="1.1">
          <ixx unit="SLUG*FT2">{ixx}</ixx>
          <diameter unit="IN">8</diameter>
          <numblades>2</numblades>
          {extra}
          <table name="C_THRUST" type="internal">
            <tableData>
             -0.6 0.12
              0.0 0.09
              0.6 0.00
            </tableData>
          </table>
          <table name="C_POWER" type="internal">
            <tableData>
             -0.6 0.05
              0.0 0.04
              0.6 0.01
            </tableData>
          </table>
          <table name="CT_RPM_FACTOR" type="internal">
            <tableData>
              0.0     0.8
              12000.0 1.0
            </tableData>
          </table>
          <table name="CP_RPM_FACTOR" type="internal">
            <tableData>
              0.0     1.2
              12000.0 1.0
            </tableData>
          </table>
          <table name="C_INPLANE_FORCE" type="internal">
            <tableData>
              0.0 0.00
              1.0 0.02
            </tableData>
          </table>
          <table name="CT_GROUND_FACTOR" type="internal">
            <tableData>
              0.5  1.3
              20.0 1.0
            </tableData>
          </table>
        </propeller>
        <sense>{sense}</sense>
        <p_factor>5.0</p_factor>
        <location unit="IN"><x>{x}</x><y>{y}</y><z>{z}</z></location>
        <orient unit="DEG"><roll>0</roll><pitch>60</pitch><yaw>0</yaw></orient>
      </thruster>
    </engine>
  </propulsion>
  <ground_reactions/>
  <aerodynamics/>
</fdm_config>''')

        fdm = self.create_fdm()
        fdm.set_aircraft_path('.')
        if not fdm.load_model('prop', False):
            return None
        fdm['forces/hold-down'] = 1.0  # keeps the velocity and the body rates
        return fdm

    def run_steps(self, fdm, throttle, steps=SETTLE_STEPS):
        fdm['fcs/throttle-cmd-norm'] = throttle
        for _ in range(steps):
            fdm.run()

    def fly(self, throttle, sense, turned):
        # turned: the vehicle turned by 180 deg about its Y axis, hub and all.
        # Over the same ground, moving and turning the same way, a propeller
        # that turns backwards then does what the other one does forwards.
        s = -1.0 if turned else 1.0
        fdm = self.load(sense=sense, hub='-2 3 -4' if turned else '2 3 4')
        for name, value in {'h-sl-ft': 3.0, 'phi-deg': 180.0 if turned else 0.0,
                            'psi-true-deg': 180.0 if turned else 0.0,
                            'u-fps': s*20.0, 'v-fps': 10.0, 'w-fps': s*-1.0,
                            'p-rad_sec': s*0.2, 'q-rad_sec': 0.1,
                            'r-rad_sec': s*0.3}.items():
            fdm['ic/' + name] = value
        fdm.run_ic()
        self.run_steps(fdm, throttle)
        body = [s * fdm['forces/fbx-prop-lbs'], fdm['forces/fby-prop-lbs'],
                s * fdm['forces/fbz-prop-lbs'],
                s * fdm['moments/l-prop-lbsft'], fdm['moments/m-prop-lbsft'],
                s * fdm['moments/n-prop-lbsft']]
        return {name: fdm[PROP + name] for name in MIRRORED + SAME}, body

    def test_backwards_mirrors_forwards(self):
        for sense in (1, -1):
            with self.subTest(sense=sense):
                forwards, f_body = self.fly(THROTTLE, sense, turned=False)
                backwards, b_body = self.fly(-THROTTLE, sense, turned=True)
                self.assertGreater(forwards['propeller-rpm'], 1000.0)
                self.assertGreater(forwards['propeller-ground-factor'], 1.0)
                for sign, names in ((-1.0, MIRRORED), (1.0, SAME)):
                    for name in names:
                        self.assertAlmostEqual(
                            backwards[name], sign * forwards[name],
                            delta=RTOL * abs(forwards[name]), msg=name)
                for b, f in zip(b_body, f_body):
                    self.assertGreater(abs(f), 1E-3)
                    self.assertAlmostEqual(b, f, delta=RTOL)

    def test_reversal(self):
        # Every step obeys I dw/dt = Qmotor - Qpropeller, through zero RPM too.
        for throttle in (THROTTLE, -THROTTLE):
            with self.subTest(throttle=throttle):
                fdm = self.load()
                fdm.run_ic()
                self.run_steps(fdm, throttle)
                fdm['fcs/throttle-cmd-norm'] = -throttle
                dt = fdm.get_delta_t()
                rad_s = 2.0 * math.pi / 60.0
                rpms = [fdm[PROP + 'propeller-rpm']]
                for _ in range(SETTLE_STEPS):
                    omega = rpms[-1] * rad_s
                    fdm.run()
                    rpms.append(fdm[PROP + 'propeller-rpm'])
                    motor = -fdm[PROP + 'propeller-torque-ftlb']
                    drag = fdm[PROP + 'propeller-power-ftlbps'] / omega
                    self.assertAlmostEqual(
                        (rpms[-1] * rad_s - omega) * IXX_SLUG_FT2,
                        (motor - drag) * dt, delta=1E-12)
                self.assertEqual(
                    sum(a * b < 0.0 for a, b in zip(rpms, rpms[1:])), 1)
                self.assertAlmostEqual(rpms[-1] / rpms[0], -1.0, delta=1E-6)

    def test_friction_holds_a_stopped_propeller(self):
        holds = NO_LOAD_AMPS * COIL_OHM / MAX_VOLTS
        for way in (1.0, -1.0):
            for throttle in (0.0, 0.99 * holds, -0.99 * holds):
                with self.subTest(way=way, throttle=throttle):
                    fdm = self.load()
                    fdm.run_ic()
                    self.run_steps(fdm, way * THROTTLE)
                    self.run_steps(fdm, throttle)
                    for _ in range(10):
                        fdm.run()
                        self.assertEqual(fdm[PROP + 'propeller-rpm'], 0.0)
                    self.run_steps(fdm, 1.01 * way * holds)
                    self.assertGreater(way * fdm[PROP + 'propeller-rpm'], 0.0)

    def test_long_steps_stay_bounded(self):
        # set-running steps the engine at 0.5 s until its thrust is steady.
        for way in (1.0, -1.0):
            with self.subTest(way=way):
                fdm = self.load()
                fdm.run_ic()
                fdm['fcs/throttle-cmd-norm'] = way * THROTTLE
                fdm.run()
                fdm['propulsion/set-running'] = -1
                for _ in range(SETTLE_STEPS):
                    fdm.run()
                    self.assertTrue(math.isfinite(fdm[PROP + 'thrust-lbs']))
                rpm = way * fdm[PROP + 'propeller-rpm']
                self.assertGreater(rpm, 1000.0)
                self.assertLess(rpm, THROTTLE * MAX_VOLTS * KV)

    def test_throttle_that_flips_every_step_stays_bounded(self):
        fdm = self.load(ixx=1E-6)  # the shaft's time constant is under a step
        fdm.run_ic()
        for _ in range(SETTLE_STEPS):
            for throttle in (1.0, -1.0):
                self.run_steps(fdm, throttle, 1)
                self.assertLess(abs(fdm[PROP + 'propeller-rpm']),
                                MAX_VOLTS * KV)

    def test_tables_before_the_element_are_read(self):
        self.load()
        with open('prop.xml') as f:
            model = f.read().replace(BOTH_WAYS, '')
        with open('prop.xml', 'w') as f:
            f.write(model.replace('</propeller>', BOTH_WAYS + '</propeller>'))
        fdm = self.create_fdm()
        fdm.set_aircraft_path('.')
        self.assertTrue(fdm.load_model('prop', False))
        fdm.run_ic()
        self.run_steps(fdm, -THROTTLE)
        self.assertLess(fdm[PROP + 'propeller-rpm'], -1000.0)

    def test_refused(self):
        variable_pitch = '<minpitch>5</minpitch><maxpitch>30</maxpitch>'
        for engine, extra in ((ELECTRIC, BOTH_WAYS),
                              (BRUSHLESS, variable_pitch + BOTH_WAYS)):
            with self.subTest(engine=engine):
                self.assertIsNone(self.load(extra, engine))

    def test_other_propellers_never_turn_backwards(self):
        for extra in ('', '<bidirectional>0</bidirectional>'):
            with self.subTest(extra=extra):
                fdm = self.load(extra)
                fdm.run_ic()
                self.run_steps(fdm, THROTTLE)
                self.assertGreater(fdm[PROP + 'propeller-rpm'], 1000.0)
                self.run_steps(fdm, -THROTTLE)
                self.assertEqual(fdm[PROP + 'propeller-rpm'], 0.0)
                self.assertEqual(fdm[PROP + 'thrust-lbs'], 0.0)


RunTest(TestPropellerBidirectional)
