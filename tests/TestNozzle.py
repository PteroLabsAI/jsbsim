# TestNozzle.py
#
# Check that a rocket nozzle publishes its exit area.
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

import xml.etree.ElementTree as et

from JSBSim_utils import JSBSimTestCase, CreateFDM, RunTest


class TestNozzle(JSBSimTestCase):
    def test_exit_area(self):
        nozzle = et.parse(self.sandbox.path_to_jsbsim_file('engine',
                                                           'SRB_nozzle.xml'))
        area = nozzle.getroot().find('area')
        self.assertEqual(area.attrib['unit'], 'FT2')

        fdm = CreateFDM(self.sandbox)
        fdm.load_model('J246')
        fdm.load_ic('LC39', True)
        fdm.run_ic()
        self.assertAlmostEqual(fdm['propulsion/engine[0]/nozzle-area-sqft'],
                               float(area.text))

        # Read only
        fdm['propulsion/engine[0]/nozzle-area-sqft'] = 1.0
        self.assertAlmostEqual(fdm['propulsion/engine[0]/nozzle-area-sqft'],
                               float(area.text))


RunTest(TestNozzle)
