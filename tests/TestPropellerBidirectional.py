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
THROTTLE = 0.5
SETTLE_STEPS = 240  # 2 seconds at the default 120 Hz, many motor time constants
RTOL = 1E-6

# Odd under a change of the way the propeller turns, and even.
MIRRORED = ('propeller-rpm', 'thrust-lbs', 'propeller-torque-ftlb',
            'current-amperes', 'prop-induced-velocity_fps')
SAME = ('power-hp', 'propeller-power-ftlbps', 'advance-ratio',
        'thrust-coefficient',
        'helical-tip-Mach', 'propeller-in-plane-force-lbs',
        'propeller-ground-factor')


class TestPropellerBidirectional(JSBSimTestCase):
    def load(self, bidirectional='<bidirectional>1</bidirectional>',
             u_fps=0.0, v_fps=0.0):
        with open('prop.xml', 'w') as f:
            f.write(f'''<?xml version="1.0"?>
<fdm_config name="prop" version="2.0" release="ALPHA">
  <fileheader/>
  <metrics/>
  <mass_balance>
    <ixx unit="SLUG*FT2">1.0</ixx>
    <iyy unit="SLUG*FT2">1.0</iyy>
    <izz unit="SLUG*FT2">1.0</izz>
    <emptywt unit="LBS">1.0E6</emptywt>
    <location name="CG" unit="IN"><x>0</x><y>0</y><z>0</z></location>
  </mass_balance>
  <propulsion>
    <engine>
      <brushless_dc_motor>
        <maxvolts>14.8</maxvolts>
        <velocityconstant>1160</velocityconstant>
        <coilresistance>0.25</coilresistance>
        <noloadcurrent>0.5</noloadcurrent>
      </brushless_dc_motor>
      <thruster>
        <propeller version="1.1">
          <ixx unit="SLUG*FT2">{IXX_SLUG_FT2}</ixx>
          <diameter unit="IN">8</diameter>
          <numblades>2</numblades>
          {bidirectional}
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
        </propeller>
        <location unit="IN"><x>0</x><y>0</y><z>0</z></location>
        <orient unit="DEG"><roll>0</roll><pitch>0</pitch><yaw>0</yaw></orient>
      </thruster>
    </engine>
  </propulsion>
  <ground_reactions/>
  <aerodynamics/>
</fdm_config>''')

        self.delete_fdm()
        fdm = self.create_fdm()
        fdm.set_aircraft_path('.')
        self.assertTrue(fdm.load_model('prop', False))
        fdm['ic/h-sl-ft'] = 1000.0
        fdm['ic/u-fps'] = u_fps
        fdm['ic/v-fps'] = v_fps
        fdm.run_ic()
        return fdm

    def run_steps(self, fdm, throttle, steps=SETTLE_STEPS):
        fdm['fcs/throttle-cmd-norm'] = throttle
        for _ in range(steps):
            fdm.run()

    def read(self, fdm):
        return {name: fdm[PROP + name] for name in MIRRORED + SAME}

    def settled(self, throttle, **flow):
        fdm = self.load(**flow)
        self.run_steps(fdm, throttle)
        return self.read(fdm)

    def check_mirrored(self, backwards, forwards):
        self.assertGreater(forwards['propeller-rpm'], 1000.0)
        for sign, names in ((-1.0, MIRRORED), (1.0, SAME)):
            for name in names:
                self.assertAlmostEqual(backwards[name], sign * forwards[name],
                                       delta=RTOL * abs(forwards[name]),
                                       msg=name)

    def test_backwards_mirrors_forwards(self):
        self.check_mirrored(self.settled(-THROTTLE), self.settled(THROTTLE))

    def test_axial_flow_is_mirrored(self):
        # Turning backwards while it advances, the propeller works as one that
        # turns forwards while it backs off. The crosswind loads its disk alike.
        for u_fps in (20.0, -20.0):
            with self.subTest(u_fps=u_fps):
                self.check_mirrored(
                    self.settled(-THROTTLE, u_fps=u_fps, v_fps=10.0),
                    self.settled(THROTTLE, u_fps=-u_fps, v_fps=10.0))

    def reversal(self, throttle):
        # The motor gives its whole torque through zero RPM: every step but the
        # one that stops the propeller obeys I dw/dt = Qmotor - Qpropeller.
        fdm = self.load()
        self.run_steps(fdm, throttle)
        fdm['fcs/throttle-cmd-norm'] = -throttle
        dt = fdm.get_delta_t()
        rad_s = 2.0 * math.pi / 60.0
        rpms = [fdm[PROP + 'propeller-rpm']]
        for _ in range(SETTLE_STEPS):
            omega = rpms[-1] * rad_s
            fdm.run()
            rpms.append(fdm[PROP + 'propeller-rpm'])
            if rpms[-1] == 0.0:
                continue
            motor = -fdm[PROP + 'propeller-torque-ftlb']
            drag = fdm[PROP + 'propeller-power-ftlbps'] / omega if omega else 0.0
            self.assertAlmostEqual((rpms[-1] * rad_s - omega) * IXX_SLUG_FT2,
                                   (motor - drag) * dt, delta=1E-12)

        rest = rpms.index(0.0)
        self.assertTrue(all(rpm * throttle > 0.0 for rpm in rpms[:rest]))
        self.assertTrue(all(rpm * throttle < 0.0 for rpm in rpms[rest + 1:]))
        return self.read(fdm)

    def test_reversal(self):
        self.check_mirrored(self.reversal(THROTTLE), self.reversal(-THROTTLE))

    def test_cut_throttle_stops_it_from_either_way(self):
        for throttle in (THROTTLE, -THROTTLE):
            with self.subTest(throttle=throttle):
                fdm = self.load()
                self.run_steps(fdm, throttle)
                self.run_steps(fdm, 0.0)
                for _ in range(10):
                    fdm.run()
                    self.assertEqual(fdm[PROP + 'propeller-rpm'], 0.0)

    def test_other_propellers_never_turn_backwards(self):
        for bidirectional in ('', '<bidirectional>0</bidirectional>'):
            with self.subTest(bidirectional=bidirectional):
                fdm = self.load(bidirectional)
                self.run_steps(fdm, THROTTLE)
                self.assertGreater(fdm[PROP + 'propeller-rpm'], 1000.0)
                self.run_steps(fdm, -THROTTLE)
                self.assertEqual(fdm[PROP + 'propeller-rpm'], 0.0)
                self.assertEqual(fdm[PROP + 'thrust-lbs'], 0.0)


RunTest(TestPropellerBidirectional)
