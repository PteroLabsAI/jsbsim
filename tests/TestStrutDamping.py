# TestStrutDamping.py
#
# Check that the strut of a contact is stable whatever its damping and its
# stiffness: a light quadcopter standing on four contacts and kicked in roll
# comes back to rest at a time step where its damper used to flip its roll rate
# every step, or its spring, given by a coefficient or by a strut_force
# function that declares its stiffness, as a number or as a law, to rock it.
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
from jsbsim import BaseError

FT_TO_M = 0.3048
N_M_PER_LBS_FT = 14.5939  # JSBSim's own factor (FGXMLElement.cpp)
STANDARD_GRAVITY = 9.80665  # m/s2, for the rest height

# A 1.4 kg quadcopter (the mass and inertia of the stock F450) on 4 contacts
# at (+/-ARM, +/-ARM, -DROP) from its CG.
MASS_KG = 1.4
IXX_KG_M2 = 0.019
IZZ_KG_M2 = 0.0252
ARM_M = 0.158
DROP_M = 0.060
SPRING_N_M = 3000.0
SPRING_LBS_FT = SPRING_N_M / N_M_PER_LBS_FT
# Where each STRUCTURE contact rests
SAG_M = MASS_KG * STANDARD_GRAVITY / (4 * SPRING_N_M)
# Where the stiffness laws of the tests switch, in SAG_M: chosen between the
# 0.52 that the first loaded step of a contact reaches from unloaded contacts
# (measured, BOGEY) and the 0.87 a BOGEY contact rests at (cos SPLAY_DEG)
LAW_SWITCH_SAGS = 0.75
DT = 1/240
# Roll damping rate 4*c*ARM**2/IXX = 526/s, i.e. 2.2/DT: an explicit damper
# needs less than 2/DT.
STIFF_DAMPING_N_M_S = 100.0
# 0.013/FINE_DT, well under that limit
SOFT_DAMPING_N_M_S = 30.0
FINE_DT = 1/12000
# A damping ratio of 0.25 of the roll mode, sqrt(4*k*ARM**2/IXX) = 126 rad/s
# or 0.52/DT: with an explicit spring p still swings past 0.28 rad/s in the
# second half of SETTLE_S.
LIGHT_DAMPING_N_M_S = 12.0
SQUARE_DAMPING_LBS_FT2_S2 = 1.0  # chosen
# Chosen: a limit of twice the rest load, met from four times the rest depth
LIMIT_SAGS = 2
LIMITED_START_SAGS = 4
# The body force is off the vertical by the cosine of a tilt under 1 deg
LIMIT_TOLERANCE = 1E-3
KICK_P_RAD_S = 0.5
SETTLE_S = 1.0
SOFT_RUN_S = 0.25
# The explicit damper flips p by +/-0.24 rad/s every step, forever
REST_P_RAD_S = 1E-3
# Both struts are first order in time: here they differ by 0.3% (STRUCTURE)
# and 0.5% (BOGEY) of the kick, while a BOGEY damping 13% off, as from a
# wrong strut-to-normal projection, differs by 2.7%.
SOFT_TOLERANCE = 0.015
SPLAY_DEG = 30.0  # leg tilt of the BOGEY variant, so that strut != normal
# An explicit spring lifts a contact off the ground by 0.25 s, from where the
# motion goes its own way
EXPLICIT_RUN_S = 0.1
# How far a square law function and the same law given by coefficients part
# over EXPLICIT_RUN_S, measured: under 1E-15 of the kick
EXPLICIT_TOLERANCE = 1E-6


def coefficients(damping_n_m_s):
    return lambda unit: f'''
      <spring_coeff unit="LBS/FT">{SPRING_LBS_FT}</spring_coeff>
      <damping_coeff unit="LBS/FT/SEC">{damping_n_m_s/N_M_PER_LBS_FT}</damping_coeff>'''


def function(law, spring_lbs_ft=None, spring_law=None):
    def strut(unit):
        declared = ''
        if spring_lbs_ft:
            declared = f'''
      <spring_coeff unit="LBS/FT">{spring_lbs_ft}</spring_coeff>'''
        if spring_law:
            declared = f'''
      <spring_coeff><function>{spring_law(unit)}</function></spring_coeff>'''
        return f'''{declared}
      <strut_force><function>{law(unit)}</function></strut_force>'''
    return strut


def switching_law(below_lbs_ft, above_lbs_ft):
    return lambda unit: f'''<ifthen>
        <lt><property>{unit}/compression-ft</property>
          <value>{LAW_SWITCH_SAGS*SAG_M/FT_TO_M}</value></lt>
        <value>{below_lbs_ft}</value><value>{above_lbs_ft}</value>
      </ifthen>'''


def linear(damping_n_m_s):
    return lambda unit: f'''<sum>
        <product><value>{-SPRING_LBS_FT}</value>
          <property>{unit}/compression-ft</property></product>
        <product><value>{-damping_n_m_s/N_M_PER_LBS_FT}</value>
          <property>{unit}/compression-velocity-fps</property></product>
      </sum>'''


class TestStrutDamping(JSBSimTestCase):
    def quad(self, strut, contact_type='STRUCTURE', dt=DT, start_sag_m=SAG_M):
        contacts = ''
        for i, (x, y) in enumerate(((ARM_M, ARM_M), (ARM_M, -ARM_M),
                                    (-ARM_M, ARM_M), (-ARM_M, -ARM_M))):
            unit = f'contact/unit[{i}]' if contact_type == 'STRUCTURE' \
                else f'gear/unit[{i}]'
            splay = SPLAY_DEG if y > 0 else -SPLAY_DEG
            contacts += f'''
    <contact type="{contact_type}" name="C{i}">
      <location unit="M"><x>{x}</x><y>{y}</y><z>{-DROP_M}</z></location>
      <orientation unit="DEG"><roll>{splay}</roll><pitch>0</pitch><yaw>0</yaw></orientation>
      <static_friction>0.8</static_friction>
      <dynamic_friction>0.5</dynamic_friction>
      <rolling_friction>0.02</rolling_friction>{strut(unit)}
    </contact>'''

        with open('quad.xml', 'w') as f:
            f.write(f'''<?xml version="1.0"?>
<fdm_config name="quad" version="2.0" release="ALPHA">
  <fileheader/>
  <metrics/>
  <mass_balance>
    <ixx unit="KG*M2">{IXX_KG_M2}</ixx>
    <iyy unit="KG*M2">{IXX_KG_M2}</iyy>
    <izz unit="KG*M2">{IZZ_KG_M2}</izz>
    <emptywt unit="KG">{MASS_KG}</emptywt>
    <location name="CG" unit="M"><x>0</x><y>0</y><z>0</z></location>
  </mass_balance>
  <ground_reactions>{contacts}
  </ground_reactions>
  <aerodynamics/>
</fdm_config>''')

        fdm = self.create_fdm()
        fdm.set_aircraft_path('.')
        fdm.set_dt(dt)
        fdm.load_model('quad', False)
        # North pole: no centrifugal nor Coriolis acceleration
        fdm['ic/lat-gc-deg'] = 90.0
        fdm['ic/h-agl-ft'] = (DROP_M - start_sag_m) / FT_TO_M
        fdm['ic/p-rad_sec'] = KICK_P_RAD_S
        fdm.run_ic()
        return fdm

    def roll_rates(self, fdm, seconds=SETTLE_S):
        p = []
        for _ in range(round(seconds / fdm.get_delta_t())):
            fdm.run()
            p.append(fdm['velocities/p-rad_sec'])
        return p

    def assert_comes_to_rest(self, strut, start_sag_m=SAG_M):
        for contact_type in ('STRUCTURE', 'BOGEY'):
            with self.subTest(contact_type=contact_type):
                p = self.roll_rates(self.quad(strut, contact_type,
                                              start_sag_m=start_sag_m))
                self.assertLess(max(abs(x) for x in p[len(p)//2:]),
                                REST_P_RAD_S)

    def test_stiff_damper_comes_to_rest(self):
        self.assert_comes_to_rest(coefficients(STIFF_DAMPING_N_M_S))

    def test_lightly_damped_spring_comes_to_rest(self):
        self.assert_comes_to_rest(coefficients(LIGHT_DAMPING_N_M_S))

    def test_lightly_damped_function_comes_to_rest(self):
        self.assert_comes_to_rest(function(linear(LIGHT_DAMPING_N_M_S),
                                           SPRING_LBS_FT))

    def test_stiffness_law_is_read_at_each_step(self):
        # From unloaded contacts: they first touch below the switch and rest
        # above it, so a law read only at the first touch reads the wrong side.
        # Stiff where they rest: they come to rest
        self.assert_comes_to_rest(function(linear(LIGHT_DAMPING_N_M_S),
                                           spring_law=switching_law(0, SPRING_LBS_FT)),
                                  start_sag_m=0)
        # Stiff only where they first touch: the spring stays explicit and rocks
        p = self.roll_rates(self.quad(function(
            linear(LIGHT_DAMPING_N_M_S), spring_law=switching_law(SPRING_LBS_FT, 0)),
            start_sag_m=0))
        self.assertGreater(max(abs(x) for x in p[len(p)//2:]), REST_P_RAD_S)

    def test_stiffness_law_reading_no_stiffness_is_refused(self):
        for case, law in {'negative': f'<value>{-SPRING_LBS_FT}</value>',
                          'not a number': '<pow><value>-1</value><value>0.5</value></pow>'}.items():
            with self.subTest(case=case):
                fdm = self.quad(function(linear(LIGHT_DAMPING_N_M_S),
                                         spring_law=lambda unit: law))
                with self.assertRaises(BaseError):
                    self.roll_rates(fdm)

    def test_spring_is_untouched(self):
        fdm = self.quad(coefficients(STIFF_DAMPING_N_M_S))
        self.roll_rates(fdm)
        # At rest each contact carries a quarter of the weight
        weight = fdm['forces/fbz-weight-lbs']
        for i in range(4):
            compression = fdm[f'contact/unit[{i}]/compression-ft']
            self.assertAlmostEqual(4*SPRING_LBS_FT*compression/weight, 1.0,
                                   delta=1E-5)

    def test_maximum_force_holds_spring_and_damper_together(self):
        # Pushed out from LIMITED_START_SAGS deep, a contact gives the limit as
        # long as its spring, less what the damper takes off on the rebound, asks
        # for more.
        fdm = self.quad(coefficients(LIGHT_DAMPING_N_M_S),
                        start_sag_m=LIMITED_START_SAGS*SAG_M)
        limit = LIMIT_SAGS*SPRING_LBS_FT*SAG_M/FT_TO_M
        fdm['ground/maximum-force-lbs'] = limit
        rebounds = 0
        while True:
            fdm.run()
            units = [f'contact/unit[{i}]' for i in range(4)]
            speeds = [fdm[f'{u}/compression-velocity-fps'] for u in units]
            asked = [SPRING_LBS_FT*fdm[f'{u}/compression-ft']
                     + LIGHT_DAMPING_N_M_S/N_M_PER_LBS_FT*v
                     for u, v in zip(units, speeds)]
            if min(asked) <= limit:
                break
            rebounds += max(speeds) < 0
            self.assertAlmostEqual(-fdm['forces/fbz-gear-lbs']/(4*limit), 1.0,
                                   delta=LIMIT_TOLERANCE)
        self.assertGreater(rebounds, 0)

    def test_soft_damper_matches_explicit(self):
        # A strut_force function without a spring_coeff stays explicit
        for contact_type in ('STRUCTURE', 'BOGEY'):
            with self.subTest(contact_type=contact_type):
                implicit = self.roll_rates(self.quad(
                    coefficients(SOFT_DAMPING_N_M_S), contact_type, FINE_DT),
                    SOFT_RUN_S)
                explicit = self.roll_rates(self.quad(
                    function(linear(SOFT_DAMPING_N_M_S)), contact_type,
                    FINE_DT), SOFT_RUN_S)
                diff = max(abs(a - b) for a, b in zip(implicit, explicit))
                self.assertLess(diff, SOFT_TOLERANCE*KICK_P_RAD_S)

    def test_function_without_spring_coeff_stays_explicit(self):
        # As a square law damper does, spring included
        damping = SQUARE_DAMPING_LBS_FT2_S2
        square = lambda unit: f'''
      <spring_coeff unit="LBS/FT">{SPRING_LBS_FT}</spring_coeff>
      <damping_coeff type="SQUARE" unit="LBS/FT2/SEC2">{damping}</damping_coeff>'''
        undeclared = function(lambda unit: f'''<sum>
        <product><value>{-SPRING_LBS_FT}</value>
          <property>{unit}/compression-ft</property></product>
        <product><value>{-damping}</value>
          <property>{unit}/compression-velocity-fps</property>
          <abs><property>{unit}/compression-velocity-fps</property></abs>
        </product>
      </sum>''')
        explicit = self.roll_rates(self.quad(square), EXPLICIT_RUN_S)
        diff = max(abs(a - b) for a, b in zip(
            explicit, self.roll_rates(self.quad(undeclared), EXPLICIT_RUN_S)))
        self.assertLess(diff, EXPLICIT_TOLERANCE*KICK_P_RAD_S)

    def test_coefficient_it_cannot_solve_is_refused(self):
        refused = {
            'negative spring': lambda unit: f'''
      <spring_coeff unit="LBS/FT">{-SPRING_LBS_FT}</spring_coeff>''',
            'damping beside a function':
                lambda unit: function(linear(LIGHT_DAMPING_N_M_S))(unit) + '''
      <damping_coeff unit="LBS/FT/SEC">1</damping_coeff>''',
            'law beside no strut_force': lambda unit: f'''
      <spring_coeff><function><value>{SPRING_LBS_FT}</value></function></spring_coeff>''',
            'law in another unit':
                lambda unit: function(linear(LIGHT_DAMPING_N_M_S))(unit) + f'''
      <spring_coeff unit="N/M"><function><value>{SPRING_N_M}</value></function></spring_coeff>''',
            'law beside a number':
                lambda unit: function(linear(LIGHT_DAMPING_N_M_S))(unit) + f'''
      <spring_coeff unit="LBS/FT">{SPRING_LBS_FT}<function><value>{SPRING_LBS_FT}</value></function></spring_coeff>''',
            'two laws':
                lambda unit: function(linear(LIGHT_DAMPING_N_M_S))(unit) + f'''
      <spring_coeff><function><value>{SPRING_LBS_FT}</value></function><function><value>0</value></function></spring_coeff>''',
        }
        for case, strut in refused.items():
            with self.subTest(case=case), self.assertRaises(BaseError):
                self.quad(strut)


RunTest(TestStrutDamping)
