# TestRotorSense.py
#
# Check that a clockwise rotor flaps as the mirror image of a counter clockwise
# one, so that the two rotors of a coaxial pair cancel their cross coupling.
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

RPM = 324.0  # the ah1s rotor, whose blades the models below take
OMEGA_RAD_S = RPM * 2.0 * math.pi / 60.0
COLLECTIVE_RAD = 0.15
RATE_RAD_S = 0.2
SPEED_FPS = 50.0  # advance ratio 0.067
ALTITUDE_FT = 1000.0
SETTLE_S = 1.0  # the inflow lag of the rotor is 0.09 s
MODELS = {'ccw': (1,), 'cw': (-1,), 'coaxial': (1, -1)}
# The mirror image in the body x-z plane of every force and moment component:
# a side force, a roll and a yaw change sign.
MIRRORED = {'forces/fbx-prop-lbs': 1, 'forces/fby-prop-lbs': -1,
            'forces/fbz-prop-lbs': 1, 'moments/l-prop-lbsft': -1,
            'moments/m-prop-lbsft': 1, 'moments/n-prop-lbsft': -1}
RTOL = 1e-6


def rotor(i):
    return f'propulsion/engine[{i}]/'


class TestRotorSense(JSBSimTestCase):
    def setUp(self):
        JSBSimTestCase.setUp(self)
        for name, senses in MODELS.items():
            engines = ''.join(f'''
    <engine>
      <electric_engine><power unit="WATTS">0</power></electric_engine>
      <thruster>
        <rotor name="rotor{i}">
          <diameter unit="FT">44.0</diameter>
          <numblades>2</numblades>
          <nominalrpm>{RPM}</nominalrpm>
          <chord unit="FT">2.25</chord>
          <liftcurveslope>6.0</liftcurveslope>
          <flappingmoment unit="SLUG*FT2">1382.0</flappingmoment>
          <twist>-0.175</twist>
          <massmoment>85.0</massmoment>
          <tiplossfactor>1.0</tiplossfactor>
          <polarmoment unit="SLUG*FT2">2900.0</polarmoment>
          <inflowlag>0.09</inflowlag>
          <hingeoffset unit="FT">3.30</hingeoffset>
          <ExternalRPM>-1</ExternalRPM>
        </rotor>
        <location unit="IN"><x>0</x><y>0</y><z>0</z></location>
        <orient unit="DEG"><roll>0</roll><pitch>90</pitch><yaw>0</yaw></orient>
        <sense>{sense}</sense>
      </thruster>
    </engine>''' for i, sense in enumerate(senses))
            with open(name + '.xml', 'w') as f:
                f.write(f'''<?xml version="1.0"?>
<fdm_config name="{name}" version="2.0" release="ALPHA">
  <fileheader/>
  <metrics/>
  <mass_balance>
    <ixx unit="SLUG*FT2">1000</ixx>
    <iyy unit="SLUG*FT2">1000</iyy>
    <izz unit="SLUG*FT2">1000</izz>
    <emptywt unit="LBS">10000</emptywt>
    <location name="CG" unit="IN"><x>0</x><y>0</y><z>0</z></location>
  </mass_balance>
  <propulsion>{engines}
  </propulsion>
  <ground_reactions/>
  <aerodynamics/>
</fdm_config>''')

    def run_held(self, model, p, q, u):
        """The model held down from body rates p, q and forward speed u, its
        rotors at RPM, until their inflow settles. Held down, the rates stay
        and the speed keeps its direction in space while the body turns."""
        fdm = self.create_fdm()
        fdm.set_aircraft_path('.')
        self.assertTrue(fdm.load_model(model, False))
        fdm['ic/h-sl-ft'] = ALTITUDE_FT
        fdm['ic/u-fps'] = u
        fdm['ic/p-rad_sec'] = p
        fdm['ic/q-rad_sec'] = q
        fdm['forces/hold-down'] = 1.0
        for i in range(len(MODELS[model])):
            fdm[rotor(i) + 'x-rpm-dict'] = RPM
            fdm[rotor(i) + 'collective-ctrl-rad'] = COLLECTIVE_RAD
        fdm.run_ic()
        while fdm.get_sim_time() < SETTLE_S:
            fdm.run()
        return fdm

    def assertRelEqual(self, a, b):
        self.assertAlmostEqual(a, b, delta=RTOL*max(abs(a), abs(b)))

    def test_cw_mirrors_ccw(self):
        # The mirror image of a CW rotor rolling at p is a CCW rotor rolling at
        # -p; pitch rate and forward speed are their own mirror images.
        ccw = self.run_held('ccw', -RATE_RAD_S, RATE_RAD_S, SPEED_FPS)
        cw = self.run_held('cw', RATE_RAD_S, RATE_RAD_S, SPEED_FPS)
        self.assertRelEqual(cw[rotor(0) + 'a0-rad'], ccw[rotor(0) + 'a0-rad'])
        self.assertRelEqual(cw[rotor(0) + 'a1-rad'], ccw[rotor(0) + 'a1-rad'])
        self.assertRelEqual(cw[rotor(0) + 'b1-rad'],
                            -ccw[rotor(0) + 'b1-rad'])
        for prop, sign in MIRRORED.items():
            self.assertNotEqual(ccw[prop], 0.0, prop)
            self.assertRelEqual(cw[prop], sign*ccw[prop])

    def test_coaxial_roll_rate_gives_no_pitch(self):
        fdm = self.run_held('coaxial', RATE_RAD_S, 0.0, 0.0)
        # In hover the gyroscopic term p/Omega is all of the longitudinal
        # flapping, of either sign; the roll damping adds.
        a1 = fdm[rotor(0) + 'a1-rad']
        self.assertRelEqual(a1, RATE_RAD_S/OMEGA_RAD_S)
        self.assertRelEqual(fdm[rotor(1) + 'a1-rad'], -a1)
        self.assertRelEqual(fdm[rotor(1) + 'b1-rad'], fdm[rotor(0) + 'b1-rad'])
        self.assertLess(fdm['moments/l-prop-lbsft'], 0.0)
        self.assertAlmostEqual(fdm['moments/m-prop-lbsft'], 0.0,
                               delta=RTOL*abs(fdm['moments/l-prop-lbsft']))

    def test_coaxial_pitch_rate_gives_no_roll(self):
        fdm = self.run_held('coaxial', 0.0, RATE_RAD_S, 0.0)
        b1 = fdm[rotor(0) + 'b1-rad']
        self.assertRelEqual(b1, -RATE_RAD_S/OMEGA_RAD_S)
        self.assertRelEqual(fdm[rotor(1) + 'b1-rad'], -b1)
        self.assertLess(fdm['moments/m-prop-lbsft'], 0.0)
        self.assertAlmostEqual(fdm['moments/l-prop-lbsft'], 0.0,
                               delta=RTOL*abs(fdm['moments/m-prop-lbsft']))

    def test_hover_pitch_rate_acts_as_roll_rate_turned(self):
        # A hovering rotor is the same in every direction: its response to a
        # pitch rate is its response to a roll rate turned 90 deg about the
        # shaft, although a hub at rest picks no wind axis to turn them by.
        for model in ('ccw', 'cw'):
            roll = self.run_held(model, RATE_RAD_S, 0.0, 0.0)
            pitch = self.run_held(model, 0.0, RATE_RAD_S, 0.0)
            turned = {'forces/fbx-prop-lbs': ('forces/fby-prop-lbs', -1),
                      'forces/fby-prop-lbs': ('forces/fbx-prop-lbs', 1),
                      'moments/l-prop-lbsft': ('moments/m-prop-lbsft', -1),
                      'moments/m-prop-lbsft': ('moments/l-prop-lbsft', 1)}
            for prop, (from_roll, sign) in turned.items():
                self.assertNotEqual(roll[from_roll], 0.0, from_roll)
                self.assertRelEqual(pitch[prop], sign*roll[from_roll])

    def test_coaxial_forward_flight_gives_no_roll(self):
        # Coning tilts each disc toward its advancing side, and each rotor's
        # side force points its own way: the pair cancels both.
        fdm = self.run_held('coaxial', 0.0, 0.0, SPEED_FPS)
        b1 = fdm[rotor(0) + 'b1-rad']
        self.assertGreater(b1, 0.0)
        self.assertRelEqual(fdm[rotor(1) + 'b1-rad'], -b1)
        scale = abs(fdm['forces/fbz-prop-lbs'])
        self.assertAlmostEqual(fdm['forces/fby-prop-lbs'], 0.0,
                               delta=RTOL*scale)
        self.assertAlmostEqual(fdm['moments/l-prop-lbsft'], 0.0,
                               delta=RTOL*scale)


RunTest(TestRotorSense)
