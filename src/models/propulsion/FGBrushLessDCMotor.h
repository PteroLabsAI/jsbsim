/*%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

 Header:       FGBrussLessDCMotor.h
 Author:       Paolo Becchi
 Date started: 1-1-2022

 ----- Copyright (C) 2022  Paolo Becchi (pbecchi@aerobusiness.it) --------------
  This program is free software; you can redistribute it and/or modify it under
  the terms of the GNU Lesser General Public License as published by the Free
  Software Foundation; either version 2 of the License, or (at your option) any
  later version.

  This program is distributed in the hope that it will be useful, but WITHOUT
  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
  FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more
  details.

  You should have received a copy of the GNU Lesser General Public License along
  with this program; if not, write to the Free Software Foundation, Inc., 59
  Temple Place - Suite 330, Boston, MA 02111-1307, USA.

  Further information about the GNU Lesser General Public License can also be
  found on the world wide web at http://www.gnu.org

HISTORY
--------------------------------------------------------------------------------
1/01/2022   Created

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
SENTRY
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%*/

#ifndef FGBrushLessDCMotor_H
#define FGBrushLessDCMotor_H

/*%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
INCLUDES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%*/

#include "FGEngine.h"

/*%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
FORWARD DECLARATIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%*/

namespace JSBSim {

/*%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
CLASS DOCUMENTATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%*/

/** Models an electric brushless DC motor or more appropriately permanent magnet
    synchronous motor. as alternative to basic electric motor.
BLDC motor code is based on basic "3 constant motor equations"
It require 3 basic physical motor properties (available from manufactures):
Kv speed motor constant      [RPM/Volt]
Rm internal coil resistance  [Ohms]
I0 no load current           [Amperes]
additional inputs :
maxvolts                     supply voltage when the model loads [Volts]

The voltage across the motor is supply-volts x throttle position, so an ESC
written as a system that outputs a duty in 0..1 as the throttle position keeps
the motor at or below the supply.

Input format :
  <brushless_dc_motor>
    <maxvolts units="VOLTS">         {number} </maxvolts>
    <velocityconstant units="RPM/V"> {number} </velocityconstant>
    <coilresistance units="OHMS">    {number} </coilresistance>
    <noloadcurrent units="AMPERES">  {number} </noloadcurrent>
    <maxcurrent units="AMPERES">     {number} </maxcurrent>
  </brushless_dc_motor>

maxcurrent, above noloadcurrent, is the most current its ESC passes either
way: the motor current is held within it, as a held rotor or a spin-up from
rest would draw supply / coil resistance otherwise.

Properties (n is the engine number):
  propulsion/engine[n]/supply-volts     supply voltage [Volts], read/write;
                                        starts at <maxvolts>, a battery model
                                        can change it while the sim runs
  propulsion/engine[n]/current-amperes  motor current [Amperes]
  propulsion/engine[n]/power-hp         shaft power [HP]
  propulsion/engine[n]/stall-torque-lbsft torque the motor turns with if its
                                        shaft is held at rest at its present
                                        voltage [lbf*ft]

  */

// conversion factors
constexpr double NMtoftpound = 1.3558;
constexpr double hptowatts = 745.7;
constexpr double WattperRPMtoftpound = 60 / (2 * M_PI * NMtoftpound);

/*%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
CLASS DECLARATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%*/

class FGBrushLessDCMotor : public FGEngine
{
public:
  /// Constructor
  FGBrushLessDCMotor(FGFDMExec* exec, Element *el, int engine_number, FGEngine::Inputs& input);
  /// Destructor
  ~FGBrushLessDCMotor();

  void Calculate(void);
  void Stop(void) { HP = Current = StallTorque = 0.0; FGEngine::Stop(); }
  double GetPowerAvailable(void) const {return (HP * hptoftlbssec);}
  double CalcFuelNeed(void) { return 0.; }
  std::string GetEngineLabels(const std::string& delimiter);
  std::string GetEngineValues(const std::string& delimiter);

private:
  double ZeroTorqueCurrent; // Zero torque current [A]
  double CoilResistance;    // Internal resistance [Ohm]
  double PowerWatts;        // Power at the <maxvolts> supply, debug print only
  double MaxVolts;          // Supply voltage [V], property supply-volts
  double Kv;                // Speed constant of brusless DC motors [RPM/V]
  double HP;                // Engine output, in horsepower
  double Current;           // Current [A]
  double MaxCurrent;        // ESC current limit [A]
  double StallTorque = 0.0; // Torque held at rest [lbf*ft], property stall-torque-lbsft
  void Debug(int from);
};
}
//%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
#endif
