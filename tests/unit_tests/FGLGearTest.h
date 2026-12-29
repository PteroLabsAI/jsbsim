#include <filesystem>
#include <fstream>
#include <cxxtest/TestSuite.h>

#include <FGFDMExec.h>
#include <initialization/FGInitialCondition.h>
#include <models/FGGroundReactions.h>
#include <models/FGLGear.h>

using namespace JSBSim;

class FGLGearTest : public CxxTest::TestSuite
{
public:
  // Two struts of one spring, the left given by its coefficient and the right
  // by a strut_force function that is preloaded and damps as well: at rest
  // they push by that spring at any compression, the right with its preload
  // too, neither off the ground, and reading that leaves them where they are.
  void testStaticStrutForce() {
    const double spring = 5400.0;   // lbs/ft, the c172x's main gear
    const double damping = 160.0;   // lbs/ft/sec, the same
    const double preload = 100.0;   // lbs, chosen: an air spring's charge
    const double legLength = 3.0;   // ft, from the CG down to a foot
    const double sunk = 0.1;        // ft, the feet start under the ground
    const int steps = 3;            // a few steps after its IC its struts move
    const double compressions[] = {0.05, 0.5, 2.0}; // ft
    const double tolerance = 1E-9;  // lbs, rounding alone
    // ft over the ground, nearer than preload / spring: the function still
    // pushes there
    const double offGround = 0.01;

    auto dir = std::filesystem::temp_directory_path() / "JSBSimFGLGearTest";
    std::filesystem::create_directories(dir / "struts");
    {
      std::ofstream xml(dir / "struts" / "struts.xml");
      xml << "<fdm_config name=\"struts\" version=\"2.0\" release=\"ALPHA\">"
             "<metrics><wingarea unit=\"FT2\">1</wingarea>"
             "<wingspan unit=\"FT\">1</wingspan><chord unit=\"FT\">1</chord>"
             "</metrics>"
             "<mass_balance><emptywt unit=\"LBS\">2000</emptywt>"
             "<ixx unit=\"SLUG*FT2\">1000</ixx><iyy unit=\"SLUG*FT2\">1000</iyy>"
             "<izz unit=\"SLUG*FT2\">1000</izz>"
             "<location name=\"CG\" unit=\"FT\"><x>0</x><y>0</y><z>0</z>"
             "</location></mass_balance><ground_reactions>";
      for (int side = -1; side <= 1; side += 2) {
        xml << "<contact type=\"BOGEY\" name=\"FOOT" << side << "\">"
            << "<location unit=\"FT\"><x>0</x><y>" << side << "</y>"
            << "<z>" << -legLength << "</z></location>"
            << "<static_friction>0.8</static_friction>"
            << "<dynamic_friction>0.5</dynamic_friction>"
            << "<rolling_friction>0.02</rolling_friction>";
        if (side < 0)
          xml << "<spring_coeff unit=\"LBS/FT\">" << spring << "</spring_coeff>"
              << "<damping_coeff unit=\"LBS/FT/SEC\">" << damping
              << "</damping_coeff>";
        else
          xml << "<strut_force><function><sum>"
              << "<value>" << -preload << "</value><product>"
              << "<value>" << -spring << "</value>"
              << "<property>gear/unit[1]/compression-ft</property></product>"
              << "<product><value>" << -damping << "</value>"
              << "<property>gear/unit[1]/compression-velocity-fps</property>"
              << "</product></sum></function></strut_force>";
        xml << "</contact>";
      }
      xml << "</ground_reactions><aerodynamics/></fdm_config>";
    }

    FGFDMExec fdmex;
    SGPath path(dir.string());
    TS_ASSERT(fdmex.LoadModel(path, path, path, "struts"));
    fdmex.GetIC()->SetAltitudeAGLFtIC(legLength - sunk);
    TS_ASSERT(fdmex.RunIC());
    for (int step = 0; step < steps; ++step)
      fdmex.Run();

    auto reactions = fdmex.GetGroundReactions();
    auto left = reactions->GetGearUnit(0);
    auto right = reactions->GetGearUnit(1);
    const double length = right->GetCompLen();
    const double speed = right->GetCompVel();
    TS_ASSERT(length > 0.0);
    TS_ASSERT(speed != 0.0);

    for (double compression : compressions) {
      TS_ASSERT_DELTA(left->GetStaticStrutForce(compression),
                      -spring * compression, tolerance);
      // The function's damping reads the velocity, zero at rest.
      TS_ASSERT_DELTA(right->GetStaticStrutForce(compression),
                      -preload - spring * compression, tolerance);
    }
    // Off the ground a strut pushes nothing, nor pulls.
    TS_ASSERT_EQUALS(left->GetStaticStrutForce(-offGround), 0.0);
    TS_ASSERT_EQUALS(right->GetStaticStrutForce(-offGround), 0.0);

    TS_ASSERT_EQUALS(right->GetCompLen(), length);
    TS_ASSERT_EQUALS(right->GetCompVel(), speed);

    // At rest too a strut pushes no more than the ground's maximum force.
    const double limit = 0.5 * spring * compressions[0];
    reactions->SetMaximumForce(limit);
    fdmex.Run();
    TS_ASSERT_DELTA(left->GetStaticStrutForce(compressions[0]), -limit, tolerance);

    std::filesystem::remove_all(dir);
  }
};
