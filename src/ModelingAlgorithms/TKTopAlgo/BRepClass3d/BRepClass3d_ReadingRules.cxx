// EngineeringStudio 0039: see the header.
#include <BRepClass3d_ReadingRules.hxx>

#include <atomic>
#include <chrono>
#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <thread>

namespace
{
const char* const THE_NAMES[5] = {"",
                                  "inside or outside a solid",
                                  "crossing of two roundings at a corner",
                                  "free curve",
                                  "straight line on a face"};

thread_local BRepClass3d_ReadingRules::Value tValue     = {0., 0};
thread_local int                             tDoing[5]  = {0, 0, 0, 0, 0};
thread_local int                             tLooks     = 0;
thread_local char                            tNote[256] = "";

double now()
{
  return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
}

int tid()
{
  return (int)(std::hash<std::thread::id>{}(std::this_thread::get_id()) % 100000);
}

std::FILE* log()
{
  static std::FILE* f = [] {
    const char* p = std::getenv("ES_DBG_SOLID");
    return p != nullptr && *p != 0 ? std::fopen(p, "a") : (std::FILE*)nullptr;
  }();
  return f;
}

struct Total
{
  std::atomic<long long> Calls{0}, NewLooks{0}, OldLooks{0}, NewNs{0}, OldNs{0}, Different{0};
};

Total                  THE_TOTALS[5];
std::atomic<long long> THE_CALLS{0}, THE_SAID{0};

bool leftOut(int theRule)
{
  static const std::string aList = [] {
    const char* p = std::getenv("ES_SOLID_LEAVE_OUT");
    return std::string(",") + (p != nullptr ? p : "") + ",";
  }();
  return aList.find("," + std::to_string(theRule) + ",") != std::string::npos;
}

void sayTotals()
{
  std::FILE* const f      = log();
  const long long  aCalls = THE_CALLS.load();
  if (f == nullptr || aCalls == 0 || THE_SAID.exchange(aCalls) == aCalls)
  {
    return;
  }
  std::string aLine;
  char        aText[256];
  for (int i = 1; i <= 4; ++i)
  {
    const Total& t = THE_TOTALS[i];
    if (t.Calls.load() == 0)
    {
      continue;
    }
    std::snprintf(aText,
                  sizeof aText,
                  "; C%d %lld times, %lld looks %.3f s (before %lld, %.3f s), different %lld",
                  i,
                  t.Calls.load(),
                  t.NewLooks.load(),
                  (double)t.NewNs.load() * 1e-9,
                  t.OldLooks.load(),
                  (double)t.OldNs.load() * 1e-9,
                  t.Different.load());
    aLine += aText;
  }
  std::fprintf(f, "%.3f tid %d TOTALS so far%s\n", now(), tid(), aLine.c_str());
  std::fflush(f);
}
} // namespace

extern "C" void BRepClass3d_SetReadingRules(double thePrecisionMm, int theMode)
{
  const bool wasOn = tValue.Mode != 0;
  tValue.P         = thePrecisionMm > 0 ? thePrecisionMm : 0.;
  tValue.Mode      = tValue.P > 0 && theMode >= 1 && theMode <= 3 ? theMode : 0;
  if (wasOn && tValue.Mode == 0)
  {
    sayTotals();
  }
}

BRepClass3d_ReadingRules::Value BRepClass3d_ReadingRules::Current()
{
  return tValue;
}

void BRepClass3d_ReadingRules::Set(const Value& theValue)
{
  tValue = theValue;
}

int BRepClass3d_ReadingRules::Way(int theRule)
{
  return tValue.Mode == 0 || leftOut(theRule) ? (int)Off : tValue.Mode;
}

BRepClass3d_ReadingRules::Doing::Doing(int theRule, int theWay)
    : myRule(theRule),
      myBefore(tDoing[theRule]),
      myLooks(tLooks)
{
  tDoing[theRule] = theWay;
  tLooks          = 0;
  tNote[0]        = 0;
}

BRepClass3d_ReadingRules::Doing::~Doing()
{
  tDoing[myRule] = myBefore;
  tLooks         = myLooks;
}

int BRepClass3d_ReadingRules::Doing::Now(int theRule)
{
  return tDoing[theRule];
}

void BRepClass3d_ReadingRules::Doing::Look()
{
  ++tLooks;
}

int BRepClass3d_ReadingRules::Doing::Looks()
{
  return tLooks;
}

void BRepClass3d_ReadingRules::Doing::Note(const char* theFormat, ...)
{
  va_list anArgs;
  va_start(anArgs, theFormat);
  std::vsnprintf(tNote, sizeof tNote, theFormat, anArgs);
  va_end(anArgs);
}

const char* BRepClass3d_ReadingRules::Doing::Noted()
{
  return tNote;
}

BRepClass3d_ReadingRules::Record::Record(int theRule)
    : NewLooks(0),
      OldLooks(0),
      myRule(theRule),
      myStart(now()),
      myNew(0.),
      myOld(0.)
{
}

void BRepClass3d_ReadingRules::Record::NewDone()
{
  const double t = now();
  myNew += t - myStart;
  myStart = t;
}

void BRepClass3d_ReadingRules::Record::OldDone()
{
  const double t = now();
  myOld += t - myStart;
  myStart = t;
}

void BRepClass3d_ReadingRules::Record::Say(bool theSame, const char* theFormat, ...)
{
  Total& t = THE_TOTALS[myRule];
  ++t.Calls;
  t.NewLooks += NewLooks;
  t.OldLooks += OldLooks;
  t.NewNs += (long long)(myNew * 1e9);
  t.OldNs += (long long)(myOld * 1e9);
  if (!theSame)
  {
    ++t.Different;
  }
  ++THE_CALLS;
  std::FILE* const f = log();
  if (f == nullptr)
  {
    return;
  }
  char    aText[768];
  va_list anArgs;
  va_start(anArgs, theFormat);
  std::vsnprintf(aText, sizeof aText, theFormat, anArgs);
  va_end(anArgs);
  if (tValue.Mode == Condition)
  {
    std::fprintf(f,
                 "%.3f tid %d C%d %s: %s - %d look(s), %.3f ms\n",
                 now(),
                 tid(),
                 myRule,
                 THE_NAMES[myRule],
                 aText,
                 NewLooks,
                 myNew * 1e3);
  }
  else
  {
    std::fprintf(
      f,
      "%.3f tid %d C%d %s: %s - %s: %d look(s), %.3f ms; before %d, %.3f ms; the %s used\n",
      now(),
      tid(),
      myRule,
      THE_NAMES[myRule],
      aText,
      theSame ? "THE SAME" : "DIFFERENT",
      NewLooks,
      myNew * 1e3,
      OldLooks,
      myOld * 1e3,
      tValue.Mode == Beside ? "condition's" : "old one");
  }
  std::fflush(f);
}
