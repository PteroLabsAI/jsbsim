#include <filesystem>
#include <limits>
#include <map>
#include <string>
#include <cxxtest/TestSuite.h>

#include <FGFDMExec.h>
#include <input_output/FGLog.h>
#include <input_output/FGXMLFileRead.h>

using namespace JSBSim;

static std::map<std::string, std::string> modTestFiles;

static bool ReadModTestFile(const char* path,
                            void (*sink)(void*, const char*, size_t),
                            void* context)
{
  auto it = modTestFiles.find(path);
  if (it == modTestFiles.end()) return false;
  if (sink) sink(context, it->second.data(), it->second.size());
  return true;
}

class FGFunctionTest : public CxxTest::TestSuite
{
public:
  ~FGFunctionTest() {
    // Avoid constructing `FGLogging` instances in a static instance of
    // FGFunctionTest. This is due to the destruction of thread local
    // storage *before* the destruction of static globals.
    JSBSim::FGJSBBase::debug_lvl = 0;
  }

  void tearDown() {
    FGXMLFileRead::SetFileReader(nullptr);
    modTestFiles.clear();
  }

  static bool TryLoadAeroXml(FGFDMExec& fdmex, const std::string& aeroBody) {
    const auto dir = std::filesystem::temp_directory_path()
                     / "JSBSimFGFunctionTest-not-on-disk";
    const SGPath root(dir.string());
    const std::string aircraft = (root/"modcraft"/"modcraft.xml").utf8Str();
    modTestFiles[aircraft] =
      "<fdm_config name=\"modcraft\" version=\"2.0\" release=\"ALPHA\">"
      "<metrics><wingarea unit=\"M2\">1</wingarea>"
      "<wingspan unit=\"M\">1</wingspan><chord unit=\"M\">1</chord></metrics>"
      "<mass_balance><emptywt unit=\"KG\">10</emptywt>"
      "<ixx unit=\"KG*M2\">1</ixx><iyy unit=\"KG*M2\">1</iyy>"
      "<izz unit=\"KG*M2\">1</izz>"
      "<location name=\"CG\" unit=\"M\"><x>0</x><y>0</y><z>0</z></location>"
      "</mass_balance><ground_reactions/><aerodynamics>"
      + aeroBody +
      "</aerodynamics></fdm_config>";
    FGXMLFileRead::SetFileReader(ReadModTestFile);
    return fdmex.LoadModel(root, root, root, "modcraft");
  }

  static void LoadAeroXml(FGFDMExec& fdmex, const std::string& aeroBody) {
    TS_ASSERT(TryLoadAeroXml(fdmex, aeroBody));
  }

  void testModValidValues() {
    FGFDMExec fdmex;
    LoadAeroXml(fdmex,
      "<property value=\"0\">test/a</property>"
      "<property value=\"1\">test/b</property>"
      "<function name=\"test/mod\"><mod><p>test/a</p><p>test/b</p></mod></function>");

    auto pm = fdmex.GetPropertyManager();
    auto a = pm->GetNode("test/a");
    auto b = pm->GetNode("test/b");
    auto mod = pm->GetNode("test/mod");

    const double intMax = static_cast<double>((std::numeric_limits<int>::max)());
    const double intMin = static_cast<double>((std::numeric_limits<int>::min)());
    const struct { double x; double y; double expected; } cases[] = {
      {5.0, 2.0, 1.0},
      {9.0, 3.0, 0.0},
      {-5.9, 2.9, -1.0},
      {5.9, -2.9, 1.0},
      // Truncated boundary values stay within int; INT_MIN % -1 is 0 without
      // triggering x86 idiv overflow (#DE).
      {intMax + 0.9, 2.0, 1.0},
      {intMin - 0.9, 2.0, 0.0},
      {intMin - 0.9, -1.0, 0.0},
    };
    for (const auto& c : cases) {
      a->setDoubleValue(c.x);
      b->setDoubleValue(c.y);
      TS_ASSERT_EQUALS(mod->getDoubleValue(), c.expected);
    }
  }

  void testModZeroDivisorThrows() {
    FGFDMExec fdmex;
    LoadAeroXml(fdmex,
      "<property value=\"5\">test/a</property>"
      "<property value=\"2\">test/b</property>"
      "<axis name=\"LIFT\">"
      "  <function name=\"test/lift_mod\"><mod><p>test/a</p><p>test/b</p></mod></function>"
      "</axis>");

    auto pm = fdmex.GetPropertyManager();
    auto b = pm->GetNode("test/b");
    auto mod = pm->GetNode("test/lift_mod");

    TS_ASSERT_EQUALS(mod->getDoubleValue(), 1.0);
    TS_ASSERT(fdmex.RunIC());

    for (double divisor : {0.0, -0.0, 0.5, -0.9}) {
      b->setDoubleValue(divisor);
      // RunIC invalidates the cached axis function before re-evaluating it.
      TS_ASSERT_THROWS(fdmex.RunIC(), LogException&);
      TS_ASSERT_THROWS(mod->getDoubleValue(), LogException&);
    }
  }

  void testModConstantZeroDivisorFailsLoad() {
    FGFDMExec fdmex;
    // Constant folding evaluates <mod> during LoadModel; the named inner node
    // must untie cleanly during stack unwinding instead of terminating.
    TS_ASSERT(!TryLoadAeroXml(fdmex,
      "<axis name=\"LIFT\">"
      "  <function name=\"test/const_mod\">"
      "    <mod name=\"test/const_mod_inner\"><v>5</v><v>0</v></mod>"
      "  </function>"
      "</axis>"));
    auto inner = fdmex.GetPropertyManager()->GetNode("test/const_mod_inner");
    TS_ASSERT(!inner || !inner->isTied());
  }

  void testModOutOfRangeAndNonFiniteThrow() {
    FGFDMExec fdmex;
    LoadAeroXml(fdmex,
      "<property value=\"5\">test/a</property>"
      "<property value=\"2\">test/b</property>"
      "<function name=\"test/mod\"><mod><p>test/a</p><p>test/b</p></mod></function>");

    auto pm = fdmex.GetPropertyManager();
    auto a = pm->GetNode("test/a");
    auto b = pm->GetNode("test/b");
    auto mod = pm->GetNode("test/mod");

    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    const double aboveMax = static_cast<double>((std::numeric_limits<int>::max)()) + 1.0;
    const double belowMin = static_cast<double>((std::numeric_limits<int>::min)()) - 1.0;

    const struct { double x; double y; } invalid[] = {
      {aboveMax, 2.0},
      {belowMin, 2.0},
      {5.0, aboveMax},
      {5.0, belowMin},
      {nan, 2.0},
      {5.0, nan},
      {inf, 2.0},
      {5.0, -inf},
    };
    for (const auto& pair : invalid) {
      a->setDoubleValue(pair.x);
      b->setDoubleValue(pair.y);
      TS_ASSERT_THROWS(mod->getDoubleValue(), LogException&);
    }
  }
};
